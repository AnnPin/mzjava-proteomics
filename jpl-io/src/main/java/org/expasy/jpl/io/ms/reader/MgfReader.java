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

import gnu.trove.list.array.TIntArrayList;
import org.expasy.jpl.commons.utils.RegexConstants;
import org.expasy.jpl.core.ms.lc.RetentionTimeDiscrete;
import org.expasy.jpl.core.ms.lc.RetentionTimeInterval;
import org.expasy.jpl.core.ms.lc.RetentionTimeList;
import org.expasy.jpl.core.ms.lc.TimeUnit;
import org.expasy.jpl.core.ms.spectrum.*;
import org.expasy.jpl.io.ms.reader.mgf.TitleParser;
import org.openide.util.Lookup;

import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.io.Reader;
import java.net.URI;
import java.util.ArrayList;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;


/**
 * Default MGF reader.
 *
 * To extend how the TITLE line is handled add more TitleParser instances using addTitleParser
 *
 * @author nikitin
 * @author ohorlache
 * @version 1.0
 */
public final class MgfReader extends AbstractMgfReader<MsnSpectrum<SpectrumMetaData>> {

    private static final Pattern PAT_PEP_MASS = Pattern.compile("^(\\d+\\.?\\d*)\\s*(\\d+\\.?\\d*)?\\s*([\\d\\s*,?\\s*]*)?");

    private static final Pattern PAT_PEP_MASS_CHARGE = Pattern.compile("\\d+");

    private static final Pattern PAT_SCANS = Pattern.compile("\\s*(\\d+-?\\d*)[,\\s]*");

    private static final Pattern PAT_RT_TAG = Pattern.compile("(\\d+\\.?\\d+-?\\d*\\.?\\d*)");

    private static final Pattern PAT_PEAK =
            Pattern.compile("(" + RegexConstants.REAL + "|"
                    + RegexConstants.INTEGER + ")\\s+(" + RegexConstants.REAL + "|"
                    + RegexConstants.INTEGER + ").*");

    private final List<TitleParser<SpectrumMetaData>> titleParsers;
    private TitleParser<SpectrumMetaData> currentTitleParser;

    public MgfReader(File file, PeakList.Precision precision) throws IOException {

        this(new FileReader(file), file.toURI(), precision);
    }

    public MgfReader(Reader reader, URI spectraSource, PeakList.Precision precision) throws IOException {

        super(reader, spectraSource, precision);

        titleParsers = new ArrayList<TitleParser<SpectrumMetaData>>();

        Lookup lookup = Lookup.getDefault();

        for(TitleParser titleParser : lookup.lookupAll(TitleParser.class)) {

            if(SpectrumMetaData.class.equals(titleParser.getMetaDataClass())) {

                //noinspection unchecked
                addTitleParser(titleParser);
            }
        }

        if (titleParsers.size() == 0) {

	        throw new IllegalStateException("No TitleParser implementation class found: org.openide.util.Lookup has not" +
			        " properly worked (hint: check that Annotation Compiler Processing is enable)");

        } else {

            currentTitleParser = titleParsers.get(0);
        }
    }

    public void addTitleParser(TitleParser<SpectrumMetaData> parser) {

        titleParsers.add(parser);
    }

    @Override
    protected boolean handleUnknownLine(MsnSpectrum<SpectrumMetaData> spectrum, String line) {

        return false;
    }

    @Override
    protected boolean handlePeakLine(MsnSpectrum<SpectrumMetaData> spectrum, String line) {

        Matcher peakMatcher = PAT_PEAK.matcher(line);
        if (peakMatcher.matches()) {

            double mz = Double.parseDouble(peakMatcher.group(1));
            double intensity = Double.parseDouble(peakMatcher.group(2));

	        addPeakToSpectrum(spectrum, mz, intensity);
            return true;
        } else {

            return false;
        }
    }

    @Override
    protected boolean handleEndIonLine(MsnSpectrum<SpectrumMetaData> spectrum, String line) {

        return false;
    }

    @Override
    protected boolean handleBeginIonLine(MsnSpectrum<SpectrumMetaData> spectrum, String line) {

        spectrum.setMsLevel(2);
        return true;
    }

    @Override
    protected boolean handleComment(MsnSpectrum<SpectrumMetaData> spectrum, String line) {

        return false;
    }


    @Override
    protected boolean handleTagLine(String tag, String value, MsnSpectrum<SpectrumMetaData> spectrum) {

        if (tag.startsWith("TITLE")) {

            if (currentTitleParser != null)
                parseTitleTag(value, spectrum);

            return true;
        } else if (tag.startsWith("PEPMASS")) {

            parsePepMassTag(value, spectrum);
            return true;
        } else if (tag.startsWith("CHARGE")) {

            parseChargeTag(value, spectrum);
            return true;
        } else if (tag.startsWith("SCANS")) {

            parseScanTag(value, spectrum);
            return true;
        } else if (tag.startsWith("RTINSECONDS")) {

            parseRetentionTimeTag(value, spectrum);
            return true;
        } else {

            return parseUnknownTag(tag, value, spectrum);
        }
    }

    /**
     * Called if there are any tags that are not handled by MgfReader
     *
     *
     * @param tag the characters in the line before the first =
     * @param value the characters in the line after the first =
     * @param spectrum the spectrum that is being read
     * @return true of this handled the tag, false otherwise
     */
    @SuppressWarnings("UnusedParameters")
    protected boolean parseUnknownTag(String tag, String value, MsnSpectrum<SpectrumMetaData> spectrum) {

        return false;
    }

    /**
     * Parse the line that starts with a TITLE tag.  This uses the list of title parsers
     * to find a parser that can parse the title
     *
     *
     * @param value the value
     * @param spectrum the spectrum being parsed
     * @return true if any of the registered title parses extracted information from the title
     */
    protected boolean parseTitleTag(String value, MsnSpectrum<SpectrumMetaData> spectrum) {

        boolean parsed = currentTitleParser.parseTitle(value, spectrum);

        if (!parsed) {

            for (TitleParser<SpectrumMetaData> titleParser : titleParsers) {

                if (titleParser.parseTitle(value, spectrum)) {

                    currentTitleParser = titleParser;
                    break;
                }
            }
        }

        spectrum.getMetaData().setComment(value);
        return parsed;
    }

    /**
     * Parse the line that starts with RTINSECONDS
     *
     * @param value the value
     * @param spectrum the spectrum being parsed
     * @return true if the tag was handled, false otherwise
     */
    protected boolean parseRetentionTimeTag(String value, MsnSpectrum<SpectrumMetaData> spectrum) {

        RetentionTimeList retentionTimeList = new RetentionTimeList();
        Matcher matcher = PAT_RT_TAG.matcher(value);

        while (matcher.find()) {

            String rt = matcher.group(1);

            final int index = rt.indexOf("-");
            if(index != -1) {

                retentionTimeList.add(new RetentionTimeInterval(
                        Double.parseDouble(rt.substring(0, index)),
                        Double.parseDouble(rt.substring(index + 1)),
                        TimeUnit.SECOND
                ));
            } else {

                retentionTimeList.add(new RetentionTimeDiscrete(Double.parseDouble(rt), TimeUnit.SECOND));
            }
        }

        if (!retentionTimeList.isEmpty()) {

            spectrum.getMetaData().setRetentionTimes(retentionTimeList);
            return true;
        } else {

            return false;
        }
    }

    /**
     * Parse the line that starts with CHARGE
     *
     * @param value the value
     * @param spectrum the spectrum being parsed
     * @return true if the tag was handled, false otherwise
     */
    protected boolean parseScanTag(String value, MsnSpectrum<SpectrumMetaData> spectrum) {

        ScanNumberList scanNumbers = new ScanNumberList();
        Matcher matcher = PAT_SCANS.matcher(value);

        while (matcher.find()) {

            String scanNumber = matcher.group(1);

            final int index = scanNumber.indexOf("-");
            if(index != -1) {

                scanNumbers.add(
                        Integer.parseInt(scanNumber.substring(0, index)), Integer.parseInt(scanNumber.substring(index + 1))
                );
            } else {

                scanNumbers.add(Integer.parseInt(scanNumber));
            }
        }

        if (!scanNumbers.isEmpty()) {

            spectrum.getMetaData().setScanNumbers(scanNumbers);
            return true;
        } else {

            return false;
        }
    }

    /**
     * Parse the line that starts with CHARGE
     *
     * @param value the value
     * @param spectrum the spectrum being parsed
     * @return true if the tag was handled, false otherwise
     */
    protected boolean parseChargeTag(String value, MsnSpectrum<SpectrumMetaData> spectrum) {

        final Peak precursor = spectrum.getPrecursor();

        TIntArrayList charges = extractCharge(value);

        precursor.setMzAndCharge(precursor.getMz(), charges.toArray());

        return true;
    }

    /**
     * Parse the line that starts with PEPMASS
     *
     * @param value the value
     * @param spectrum the spectrum being parsed
     * @return true if the tag was handled, false otherwise
     */
    protected boolean parsePepMassTag(String value, MsnSpectrum<SpectrumMetaData> spectrum) {

        Matcher matcher = PAT_PEP_MASS.matcher(value);
        if (matcher.find()) {

            String mzGroup = matcher.group(1);
            String intensityGroup = matcher.group(2);
            String chargeGroup = matcher.group(3);

            Peak precursor = spectrum.getPrecursor();
            double mz = Double.parseDouble(mzGroup);
            int[] charge = precursor.getChargeList();
            if (intensityGroup != null) precursor.setIntensity(Double.parseDouble(intensityGroup));
            if (chargeGroup != null && chargeGroup.length() > 0) {

                TIntArrayList charges = new TIntArrayList();

                matcher = PAT_PEP_MASS_CHARGE.matcher(chargeGroup);
                while (matcher.find()) {

                    charges.add(Integer.parseInt(matcher.group(0)));
                }

                charge = charges.toArray();
            }
            precursor.setMzAndCharge(mz, charge);
            return true;
        } else {

            return false;
        }
    }

    protected MsnSpectrum<SpectrumMetaData> newSpectrum(ParseContext context, PeakList.Precision precision) {

        SpectrumMetaData metaData = new SpectrumMetaData();
        metaData.setSpectrumIndex(context.getNumberOfEntryParsed());
        metaData.setSpectrumSource(context.getSource());

        return new MsnSpectrum<SpectrumMetaData>(metaData, precision);
    }
}
