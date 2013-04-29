/**
 * Copyright (c) 2010, SIB. All rights reserved.
 *
 * SIB (Swiss Institute of Bioinformatics) - http://www.isb-sib.ch Host -
 * https://sourceforge.net/projects/javaprotlib/
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 * Redistributions of source code must retain the above copyright notice, this
 * list of conditions and the following disclaimer. Redistributions in binary
 * form must reproduce the above copyright notice, this list of conditions and
 * the following disclaimer in the documentation and/or other materials provided
 * with the distribution. Neither the name of the SIB/GENEBIO nor the names of
 * its contributors may be used to endorse or promote products derived from this
 * software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL SIB/GENEBIO BE LIABLE FOR ANY DIRECT,
 * INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
 * (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
 * ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 * (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
 * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */
package org.expasy.jpl.io.ms.reader;

import com.google.common.base.Function;
import org.expasy.jpl.commons.utils.RegexConstants;
import org.expasy.jpl.core.mol.AminoAcid;
import org.expasy.jpl.core.mol.Mass;
import org.expasy.jpl.core.mol.MassTable;
import org.expasy.jpl.core.mol.NumericMass;
import org.expasy.jpl.core.mol.modif.Modification;
import org.expasy.jpl.core.mol.polymer.modif.unimod.UnimodManager;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;
import org.expasy.jpl.core.ms.spectrum.*;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;
import org.expasy.jpl.core.ms.spectrum.annot.LibraryPeakAnnotation;
import org.expasy.jpl.io.ms.MassSpectrumInfos;

import java.io.IOException;
import java.io.Reader;
import java.net.URI;
import java.text.ParseException;
import java.util.*;
import java.util.regex.Matcher;
import java.util.regex.Pattern;


/**
 * A basic class to parses library files of peptide ion fragmentation annotated
 * spectra (abstract class).
 * <p/>
 * <h4>Warning</h4>
 * <p>
 * Mw or PrecursorMz won't be parsed as they will be calculated based on the
 * precursor peptide !!
 * </p>
 *
 * @author nikitin
 * @version 1.0
 */
public abstract class AbstractMsLibReader extends AbstractMsReader<LibrarySpectrum> {

    private static final Pattern PAT_LIB_ID =
            Pattern.compile("LibI[Dd]:\\s+(" + RegexConstants.INTEGER + ")");
                                                                       //index, aa, mod name
    private static final Pattern extractModsPattern = Pattern.compile("/(\\d+),[A-Z],(\\w+)");
    private static final Pattern extractSequence = Pattern.compile("[\\[\\(\\{][^\\[^\\(^\\{]+[\\]\\)\\}]");

    private static final Pattern MODS_ALL_PATTERN =
            Pattern.compile("(Mods=\\S+)");

    protected static final String PEAK_REAL_INT_REGEXP =
            "^(" + RegexConstants.REAL + ")\\s+(" + RegexConstants.INTEGER + ")";

    protected static final String PEAK_REAL_REAL_REGEXP =
            "^(" + RegexConstants.REAL + ")\\s+(" + RegexConstants.REAL + ")";

    protected static final Pattern PEAK_REAL_INT_PATTERN;
    protected static final Pattern PEAK_REAL_REAL_PATTERN;

	// TODO: fix that as problems will arise while reading mac files!!
	private static final String LINE_DELIMITOR = "(?:\r\n|\n)";
    /**
     * the block delimiter
     */
    private static final String ENTRY_DELIMITOR;

    private static final Pattern PREC_SEQ_N_CHARGE_PATTERN;
    private static final Pattern COMMENT_PATTERN;

    private Scanner scanner;
    private Peptide currentPrecursorPeptide;

    protected Pattern peakPattern;

    private int c13NumberInLastPeak;
    private double currentMz;
    private double lastMz;
    private List<LibraryPeakAnnotation> lastAnnots;

    private final Function<String, Modification> modConverterFunction = new DefaultStringToModificationFunction();

    static {
        ENTRY_DELIMITOR =
                "(" + LINE_DELIMITOR + "\\s*"
                        + LINE_DELIMITOR + ")+";

        PREC_SEQ_N_CHARGE_PATTERN = Pattern.compile("^Name:\\s+([^/]+)/(\\d+)");

        PEAK_REAL_INT_PATTERN = Pattern.compile(PEAK_REAL_INT_REGEXP);
        PEAK_REAL_REAL_PATTERN = Pattern.compile(PEAK_REAL_REAL_REGEXP);

        COMMENT_PATTERN = Pattern.compile("^Comment:\\s*(.+)");
    }

    public AbstractMsLibReader(Reader reader, URI spectraSource, PeakList.Precision precision, boolean fetchAnnotations) throws IOException {

        super(reader, spectraSource, precision);

        this.precision = precision;

        if (fetchAnnotations) {

            peakPattern = Pattern.compile(getPeakRegExp());
        }

        init();
    }

    private void init() {

        // TODO: the reader constructor's parameter is wrapped twice:
        // 1. wrapped in LineNumberReader of current context reader
        // 2. wrapped below in a Scanner
        // solution: rewrite the parsing with the LineNumberReader !!

        // parse all entry block
        scanner = new Scanner(context.getCurrentReader());
        scanner.useDelimiter(ENTRY_DELIMITOR);
    }

    protected MassSpectrumInfos parseExperimentInfos() throws IOException {

        return new MassSpectrumInfos.Builder().build();
    }

	@Override
	protected String parseHeader(ParseContext context) throws IOException {

		return "";
	}

    @Override
    protected LibrarySpectrum parseNextEntry(ParseContext context) throws IOException {

        if (!scanner.hasNext()) {
            return null;
        }

        // get the next block entry
        String content = scanner.next();

        // get lines
        String[] lines = content.split(RegexConstants.LINE_DELIMITOR);

        LibrarySpectrumMetaData metaData = new LibrarySpectrumMetaData();
        metaData.setSpectrumSource(context.getSource());
        LibrarySpectrum spectrum = new LibrarySpectrum(metaData, null, precision);
//        double[] peaksMzs = null;
//        double[] peaksIntensities = null;

        int offset = 0;
        int peakIndex = -1;
        boolean hasPeak = false;
        int peakNumber = 0;
        int charge = 0;

        String comment = null;

        Peak precursor = null;
        String currentPrecursorSequence = null;
        Integer libraryId = null;

	    int lastIndex = -1;
	    int numOfPeakParsed = 0;

        // extract annotated spectrum field and send them to builder.
        for (String line : lines) {

            /** peak (mz + normalized intensity + [annotations]) */
            Matcher matcher = peakPattern.matcher(line);

            // find() better than matches() as match subsequences
            if (matcher.find()) {
                try {
                    double mz = Double.parseDouble(matcher.group(1));

                    // needed to deduce number of C13s
                    lastMz = currentMz;
                    currentMz = mz;

                    double intensity =
                            Double.parseDouble(matcher.group(2));

                    List<LibraryPeakAnnotation> annots;

                    try {

	                    annots = parseAnnotations(matcher.group(3), currentMz, lastMz);
                    } catch (ParseException e) {
                        throw new IOException("offset=" + offset, e);
                    }

	                int index = addPeakToSpectrum(spectrum, mz, intensity, annots);
                    hasPeak = true;

	                //System.out.println(peakIndex+", index="+index+", last index="+lastIndex);

	                if (index > lastIndex) {
		                peakIndex++;
	                }

	                lastIndex = index;
	                numOfPeakParsed++;

                } catch (final ArrayIndexOutOfBoundsException e) {
                    throw new IOException("index " + peakIndex
                            + " out of bounds: bad peak number, max index: "
                            + (peakNumber - 1)+", offset="+offset);
                }
            } else {
                /** comments about lib spectrum */
                matcher = COMMENT_PATTERN.matcher(line);

                if (matcher.find()) {
                    comment = matcher.group(1);
                    continue;
                }

                // parse the scan number
                matcher = PAT_LIB_ID.matcher(line);

                if (matcher.find()) {

                    libraryId = Integer.parseInt(matcher.group(1));

                    continue;
                }

                final String[] fields = line.split(": ", 2);

                /** number of peak fragments */
                if (fields[0].equals(getPeakNumberToken())) {
                    peakNumber = Integer.parseInt(fields[1]);

                    spectrum.ensureCapacity(peakNumber);

                    peakIndex = 0;

                    // make precursor

                    // get mods from Comment
                    matcher = MODS_ALL_PATTERN.matcher(comment);

                    // create peaks based on the precursor sequence
                    if (matcher.find()) {

                        // .. with modifs (convert sequence to good format)
                        currentPrecursorSequence = parsePeptide(currentPrecursorSequence, matcher.group()).toString(); //todo fix hack
                    }

                    try {
                        currentPrecursorPeptide = Peptide.parsePeptide(currentPrecursorSequence);
                    } catch (IllegalStateException e) {
                        throw new IOException(e);
                    }

                    precursor = new Peak();
                    double chargeMass = charge > 0 ? MassTable.PROTON_MASS : MassTable.ELECTRON_MASS;
                    precursor.setMzAndCharge(currentPrecursorPeptide.calculateMz(IonType.p, charge, chargeMass), charge);   //Todo this should be red from file, calculating the precursor m/z hides the error in the m/z measurement

                } else if("Status".equals(fields[0])) {

                    LibrarySpectrumMetaData.Status status;
                    try {

                        status = LibrarySpectrumMetaData.Status.valueOf(fields[1].toUpperCase());
                    } catch (IllegalArgumentException e) {

                        status = LibrarySpectrumMetaData.Status.UNKNOWN;
                    }
                    spectrum.getMetaData().setStatus(status);
                } else {
                    /** precursor sequence + charge */
                    matcher = PREC_SEQ_N_CHARGE_PATTERN.matcher(line);

                    if (matcher.matches()) {
                        currentPrecursorSequence = matcher.group(1);
                        charge = Integer.parseInt(matcher.group(2));
                    }
                }
            }
            offset += line.length();
        }

        /** build mass spectrum */
        if (hasPeak) {
            if (currentPrecursorSequence == null) {
                throw new IOException("missing precursor sequence");
            } else if (numOfPeakParsed == peakNumber) {
                // peak list builder
                spectrum.setPrecursor(precursor);
                spectrum.setMsLevel(2);

                spectrum.setId(libraryId != null ? new UUID(libraryId, 0) : UUID.randomUUID());
                metaData.setComment(comment);

                spectrum.setPeptide(currentPrecursorPeptide);

                return spectrum;
            } else {
                throw new IOException(peakIndex
                        + " actual: bad peak number, expected " + peakNumber);
            }
        }
        return null;
    }

    /**
     * Parse annotations from given string (does not handle Internal, nor i nor
     * *).
     *
     * @param annots the string to parse annotations from.
     * @return a list of annotations.
     * @throws ParseException if bad format.
     */
    private List<LibraryPeakAnnotation> parseAnnotations(final String annots, final double mz, final double previousMz) throws ParseException {

        final List<LibraryPeakAnnotation> annotList =
                new ArrayList<LibraryPeakAnnotation>();
        final String[] annotations = annots.split("\\s+")[0].split(",");

        for (final String annotation : annotations) {
            LibraryPeakAnnotation annot;

            // do not parse unknown annots and internals
            if (annotation.charAt(0) != '?'
                    && !annotation.substring(0, 3).equals("Int")) {

                annot = parseAnnotation(annotation, mz, previousMz);

                if (annot != null) {
                    annotList.add(0, annot);
                }
            }
        }

        // point the last defined annotations
        if (annotList.size() > 0) {
            lastAnnots = annotList;
        }

        return annotList;
    }

    /**
     * Parse annotation from the given string.
     *
     * @param annot the annotation to parse.
     * @return an annotation.
     * @throws ParseException if bad format.
     */
    public LibraryPeakAnnotation parseAnnotation(final String annot, final double mz, final double previousMz) throws ParseException {

        AminoAcid aa = null;
        IonType ionType = null;
        int residueNumber = 0;
        double neutralLossMass = 0;
        int charge = 1;
        boolean hasC13 = false;
        int c13Number = 0;
        double mzDiff = 0;

        // 1: type, 2: res#, 3: nl, 4: charge,
        // 5: isotope, 6: isotope#, 7: mz diff
        final String regex =
                "([abcxyzp?]|I[A-Z]{1,2})((?!-)" + RegexConstants.INTEGER
                        + ")?((?=[-+])" + RegexConstants.INTEGER + ")?\\*?(?:\\^("
                        + RegexConstants.INTEGER + "))?(i)?(" + RegexConstants.INTEGER
                        + "|\\+)?\\/(" + RegexConstants.REAL + ")";

        final Pattern annotPattern = Pattern.compile(regex);
        final Matcher matcher = annotPattern.matcher(annot);

        if (matcher.find()) {
            /** 1. Get fragment type */
            final char typeChar = matcher.group(1).charAt(0);

            // Immonium
            if (typeChar == 'I') {
                final char residueChar = matcher.group(1).charAt(1);

                // ionType = JPLImmoniumPeakType.getInstance(residueChar);
                ionType = IonType.i;
                try {
                    aa = AminoAcid.valueOf(residueChar);
                    residueNumber = 1;
                } catch (IllegalArgumentException e) {
                    throw new ParseException("invalid immonium I" + residueChar
                            + "!", matcher.start(1));
                }
            } else {
                switch (typeChar) {
                    case 'a':
                        ionType = IonType.a;
                        break;
                    case 'b':
                        ionType = IonType.b;
                        break;
                    case 'c':
                        ionType = IonType.c;
                        break;
                    case 'x':
                        ionType = IonType.x;
                        break;
                    case 'y':
                        ionType = IonType.y;
                        break;
                    case 'z':
                        ionType = IonType.z;
                        break;
                    case 'p':
                        // parental
                        ionType = IonType.p;
                        residueNumber = currentPrecursorPeptide.size();
                        break;
                    case '?':
                        // no annotation for this peak
                        return null;
                    default:
                        throw new ParseException(typeChar + " : bad ion type ", 0);
                }

                /** 2. Get number of residues */
                if (matcher.group(2) != null) {
                    residueNumber = Integer.parseInt(matcher.group(2));
                }
            }

            /** 3. Get neutral loss (da) */
            if (matcher.group(3) != null) {
                neutralLossMass = Double.parseDouble(matcher.group(3));
            }

            /** 4. charge number */
            if (matcher.group(4) != null) {
                charge = Integer.parseInt(matcher.group(4));
            }

            /** 5. C13 inside */
            if (matcher.group(5) != null) {
                hasC13 = true;
            }

            /**
             * 6. number of C13 (with optional number of c13 (int) or '+' if
             * unknown)
             */
            if (matcher.group(6) != null) {
                if (matcher.group(6).length() != 0) {
                    // max value C13 at most
                    if (matcher.group(6).equals("+")) {
                        c13Number = Integer.MAX_VALUE;
                    } else {
                        c13Number = Integer.parseInt(matcher.group(6));
                    }
                }
            }

            /** 7. exp-theo peak mz */
            if (matcher.group(7) != null) {

                mzDiff = Double.parseDouble(matcher.group(7));
            }
        }
        if (ionType == null) {
            return null;
        }

        LibraryPeakAnnotation annotation =
                new LibraryPeakAnnotation(ionType, charge, residueNumber, 0, Mass.ZERO);

        if (neutralLossMass < 0) {

            annotation.setNeutralLoss(new NumericMass(neutralLossMass));
        }

        if (hasC13) {
            // if known C13 number
            if (c13Number > 0) {
                if (c13Number == Integer.MAX_VALUE) {

                    annotation.setIsotopeCount(0);
                } else {

                    annotation.setIsotopeCount(c13Number);
                }
            }
            // else deduce the number of carbon 13 in the current peak
            else {
                FragmentAnnotation prevAnnot = null;

                // get the good annotation from the previous annots
                for (FragmentAnnotation lastAnnot : lastAnnots) {
                    if (lastAnnot.getIonType() == ionType
                            && lastAnnot.getCharge() == charge
                            && lastAnnot.getResidueNumber() == residueNumber) {

                        prevAnnot = lastAnnot;
                        break;
                    }
                }

                if (prevAnnot == null) {

                    annotation.setIsotopeCount(0);
                } else {

                    // compute the isotopic difference between this peak and the
                    // previous one

                    double mzTheoDiff = (currentMz - mzDiff) - (lastMz - (prevAnnot.getTheoreticalMz() - previousMz));
                    double mwTheoDiff = mzTheoDiff * charge;

                    c13NumberInLastPeak = ((int) (mwTheoDiff + 0.5)) + c13NumberInLastPeak;

                    annotation.setIsotopeCount(c13NumberInLastPeak);
                }
            }
        } else {
            c13NumberInLastPeak = 0;
        }

        annotation.setTheoreticalMz(mz + mzDiff);

        return annotation;
    }

    /**
     * @return the regular expression defining an MS peak
     */
    public abstract String getPeakRegExp();

    /**
     * @return the token for peak numbers
     */
    public abstract String getPeakNumberToken();

    @SuppressWarnings("unused")
    private void buildAnnotations(final String annotations) {
        // "b1/0.05 8/15 0.3"
        // "y1-18/-0.02,a2/0.02 18/20 0.4"
        // "IRC/0.00,IPA/0.03 13/20 0.8"
        // "y4-64*^2/-0.54 8/8 2.4"
        // "a3i/0.98 7/8 0.8"
        // "Int-18/FAAGA/0.0 2/2 0.0"
        // "?i 9/11 1.4"
        // "?* 18/35 12.8"
        // "b16-45*^2/0.20,b16-44^2/-0.30 19/33 1.5"

        // {IT}{CP}[-NL][IP][SA][^MC]/{MZD}[\sCONS]
        //
        // IT (ION TYPES)
        // ybap? : ion types (aby), precursor (p),
        // : and ? indicating that this peak can't be assigned to a known
        // : cleavage type.
        // IXY : immonium
        // : X => parental AA
        // : Y => A,B,C ... for different immonium products.
        // Int[-NL]/seq/
        // : internal ion
        // : seq => sequence of the internal ion

        // CP (CLEAVAGE POSITION)
        // integer : the cleaved position in the parent peptide
        //
        // NL (NEUTRAL LOSS)
        // integer : neutral loss in daltons
        //
        // IP (ISOTOPIC PEAK)
        // ix : i stands for C[13] isotopic peak, x is used in place
        // of possible isotopic peaks that do not have preceding
        // non-isotopic peaks).
        //
        // SA (SUSPECT ANNOTATION)
        // * : the asterisk stands for peak annotation suspicion
        //
        // MC (MULTIPLY CHARGED)
        // integer : the charge
        //
        // MZD (M/Z DIFF)
        // real : difference between measured m/z and theoretical (exact) m/z
        //
        // CONS (CONSENSUS SPECTRA STATS)
        // integer 1/integer 2 : I1 => number of replicate spectra
        // : having that peak.
        // : I2 => min number of spectra required
        // : for that peak to have been reported.
        final String regex = "[ybapI\\?]\\d+(\\-\\d+)?";
        final Pattern annotPattern = Pattern.compile(regex);
        annotPattern.matcher(annotations);
    }

    @SuppressWarnings("unused")
    private void buildSEResults(final String resultString) {
        // Se=3^X19:
        // ex=1.5e-006/1.796e-006,
        // td=0/3.292e+006,
        // sd=0/0,
        // hs=48/1.942,
        // bs=3.9e-008,
        // b2=7e-008,
        // bd=3.08e+007^O20:ex=6.74e-013/9.778e-011,
        // td=415/3.73e+008,
        // pr=5.125e-016/7.496e-014,
        // bs=3.14e-014,
        // b2=4.39e-014,
        // bd=3740^P17:sc=32/1.147,
        // dc=21.7/1.076,
        // ps=3.59/0.1929,
        // bs=0

        // Se=#^xn:tag1=value,tag2=value,.../...

        // # => 3 search engines
        // ^X => X!Tandem
        // 19 spectra for the peptide ion found by the search engine
        //
    }

    public MassSpectrumInfos getExperimentInfos() throws IOException {

        return EMPTY_INFOS;
    }

    public Peptide parsePeptide(String sequence, String mods) {


        Matcher seqMatcher = extractSequence.matcher(sequence);
        Peptide peptide = Peptide.parsePeptide(seqMatcher.replaceAll(""));

        Matcher modMatcher = extractModsPattern.matcher(mods);

        while (modMatcher.find()) {

            int index = Integer.parseInt(modMatcher.group(1));
            String modName = modMatcher.group(2);

            Modification modification = modConverterFunction.apply(modName);
            if (modification != null) {

                peptide.addModification(index, modification);
            } else {

                throw new IllegalStateException("Do not have a modification for \"" + modName + "\"");
            }
        }

        return peptide;
    }

    private static class DefaultStringToModificationFunction implements Function<String, Modification> {

        private final Map<String, String> spTxtToPsiMsName = new HashMap<String, String>();

        private DefaultStringToModificationFunction() {

            spTxtToPsiMsName.put("ICAT_light", "ICAT-C");
            spTxtToPsiMsName.put("ICAT_heavy", "ICAT-C:13C(9)");
            spTxtToPsiMsName.put("AB_old_ICATd0", "ICAT-D");
            spTxtToPsiMsName.put("AB_old_ICATd8", "ICAT-D:2H(8)");
            spTxtToPsiMsName.put("Deamidation", "Deamidated");
            spTxtToPsiMsName.put("Pyro-cmC", "Pyro-carbamidomethyl");
            spTxtToPsiMsName.put("Pyro-glu", "Gln->pyro-Glu ");
            spTxtToPsiMsName.put("Pyro_glu", "Glu->pyro-Glu");
            spTxtToPsiMsName.put("Amide", "Amidated");
        }

        @Override
        public Modification apply(String input) {

            if(spTxtToPsiMsName.containsKey(input))
                input = spTxtToPsiMsName.get(input);

            return UnimodManager.getModification(input).orNull();
        }
    }
}
