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
package org.expasy.jpl.io.ms.ident.mzidentml;

import com.google.common.base.Optional;
import org.expasy.jpl.core.mol.MassTable;
import org.expasy.jpl.core.mol.modification.ModAttachment;
import org.expasy.jpl.core.mol.modification.Modification;
import org.expasy.jpl.core.mol.modification.ModificationResolver;
import org.expasy.jpl.core.mol.modification.unimod.UnimodModificationResolver;
import org.expasy.jpl.core.ms.ident.ModificationMatch;
import org.expasy.jpl.core.ms.ident.PeptideMatch;
import org.expasy.jpl.core.ms.ident.SpectrumIdentifier;
import org.expasy.jpl.core.ms.lc.RetentionTimeList;
import org.expasy.jpl.core.ms.lc.TimeUnit;
import org.expasy.jpl.core.ms.spectrum.ScanNumberList;
import org.expasy.jpl.io.ms.ident.IdentParserCallback;
import org.expasy.jpl.io.ms.ident.NamespaceFilterXMLReader;
import org.expasy.jpl.io.ms.ident.PsmReader;
import org.expasy.jpl.io.ms.ident.mzidentml.v110.*;
import org.xml.sax.*;
import org.xml.sax.helpers.XMLReaderFactory;

import javax.xml.bind.JAXBContext;
import javax.xml.bind.JAXBElement;
import javax.xml.bind.JAXBException;
import javax.xml.bind.Unmarshaller;
import javax.xml.transform.sax.SAXSource;
import java.io.*;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * @author ohorlach
 * @version sqrt -1
 */
public class MzIdentMlReader implements PsmReader {

    public static final String SCAN_NUMBER_CV = "MS:1000797";
    public static final String RETENTION_TIME_CV = "MS:1001114";
    public static final String TITLE_CV = "MS:1000796";

    private final Map<String, String> cvScoreMap = new HashMap<String, String>();

    private Pattern patternInteger = Pattern.compile("(\\d+)");
    private HashMap<String, PeptideType> peptideRefMap = null;
    private HashMap<String, List<String>> peptideIDProteinMap = null;
    private HashMap<String, PeptideEvidenceType> peptideIDPositionMap = null;

    private final ModificationResolver modResolver;

    public MzIdentMlReader() {

        this(new UnimodModificationResolver());
    }

    public MzIdentMlReader(ModificationResolver modResolver) {

        this.modResolver = modResolver;

        addScoreCv("MS:1001330", "X\\!Tandem:expect");
        addScoreCv("MS:1001331", "X\\!Tandem:hyperscore");
        addScoreCv("MS:1001328", "OMSSA:evalue");
        addScoreCv("MS:1001329", "OMSSA:pvalue");
        addScoreCv("MS:1002049", "MS-GF:RawScore");
        addScoreCv("MS:1002050", "MS-GF:DeNovoScore");
        addScoreCv("MS:1002052", "MS-GF:SpecEValue");
        addScoreCv("MS:1002053", "MS-GF:EValue");
        addScoreCv("MS:1002054", "MS-GF:QValue");
        addScoreCv("MS:1002055", "MS-GF:PepQValue");
        addScoreCv("MS:1001171", "Mascot:score");
        addScoreCv("MS:1001172", "Mascot:expectation value");
        addScoreCv("MS:1002012", "Mascot:delta score");
    }

    public void addScoreCv(String cv, String scoreName) {

        cvScoreMap.put(cv, scoreName);
    }

    @Override
    public void parse(File file, IdentParserCallback callback) {

        try {

            parse(new BufferedInputStream(new FileInputStream(file)), callback);
        } catch (FileNotFoundException e) {

            throw new IllegalStateException(e);
        }
    }

    public void parse(InputStream inputStream, IdentParserCallback callback) {

        peptideRefMap = null;

        try {

            Class<MzIdentMLType> docClass = MzIdentMLType.class;

            XMLReader reader = XMLReaderFactory.createXMLReader();
            reader.setFeature("http://apache.org/xml/features/allow-java-encodings", true);

            NamespaceFilterXMLReader filter = new NamespaceFilterXMLReader("http://psidev.info/psi/pi/mzIdentML/1.1");
            filter.setParent(reader);

            InputSource is = new InputSource(inputStream);
            SAXSource ss = new SAXSource(filter, is);

            String packageName = docClass.getPackage().getName();
            JAXBContext jc = JAXBContext.newInstance(packageName);
            Unmarshaller u = jc.createUnmarshaller();
            MzIdentMLType doc = (MzIdentMLType)((JAXBElement)u.unmarshal(ss)).getValue();

            readPeptideIDProteinMap(doc);
            readPeptideIDProteinPositionMap(doc);

            SpectraDataType spectraDataType = doc.getDataCollection().getInputs().getSpectraData().get(0);

            String msFileLocation = spectraDataType.getLocation();

            String fileName = null;
            if (msFileLocation!=null) {
                File tmp = new File(msFileLocation);
                fileName = tmp.getName();
            }

            for(SpectrumIdentificationListType identList : doc.getDataCollection().getAnalysisData().getSpectrumIdentificationList()) {

                for(SpectrumIdentificationResultType idResult : identList.getSpectrumIdentificationResult()) {

                    CVParamMap idResultCVParamMap = convertToCVMap(idResult.getParamGroup());

                    ScanNumberList scanNumbers = idResultCVParamMap.getScanNumberList(SCAN_NUMBER_CV);
                    RetentionTimeList retentionTimes = idResultCVParamMap.getRetentionTimeList(RETENTION_TIME_CV);
                    int index = extractInteger(idResult.getSpectrumID());
                    String title = idResultCVParamMap.getString(TITLE_CV, "");

                    for(SpectrumIdentificationItemType idItem : idResult.getSpectrumIdentificationItem()){

                        CVParamMap idItemCVParamMap = convertToCVMap(idItem.getParamGroup());

                        SpectrumIdentifier identifier = new SpectrumIdentifier();

                        identifier.setSpectrum(title);
                        identifier.setSpectrumFile(fileName);
                        identifier.addRetentionTime(retentionTimes);
                        identifier.addScanNumber(scanNumbers);
                        identifier.setIndex(index);
                        identifier.setAssumedCharge(idItem.getChargeState());
                        identifier.setPrecursorNeutralMass(MassTable.calculateMw(idItem.getExperimentalMassToCharge(), idItem.getChargeState()));

                        PeptideMatch peptideMatch = readPeptide(idItem.getPeptideRef(), doc.getSequenceCollection());

                        for (String cv : cvScoreMap.keySet()) {
                            if(idItemCVParamMap.containsKey(cv)) {
                                peptideMatch.addScore(cvScoreMap.get(cv), idItemCVParamMap.getDouble(cv, Double.NaN));
                            }
                        }
                        peptideMatch.setRank(idItem.getRank());
//                        peptideMatch.setNumMatchedIons();
                        peptideMatch.setMassDiff(idItem.getExperimentalMassToCharge() - idItem.getCalculatedMassToCharge());
//                        peptideMatch.setNumMissedCleavages();
                        peptideMatch.setRejected(false);
//                        peptideMatch.setTotalNumIons();

                        callback.resultRead(identifier, peptideMatch);
                    }
                }
            }
        } catch (JAXBException e) {

            throw new IllegalStateException(e);
        } catch (SAXNotSupportedException e) {

            throw new IllegalStateException(e);
        } catch (SAXNotRecognizedException e) {

            throw new IllegalStateException(e);
        } catch (SAXException e) {

            throw new IllegalStateException(e);
        }
    }

    protected void readPeptideIDProteinMap(MzIdentMLType doc) {

        SequenceCollectionType seqCollection = doc.getSequenceCollection();
        if (seqCollection==null) return;

        List<DBSequenceType> proteins = seqCollection.getDBSequence();
        if (proteins==null || proteins.size()==0) return;

        HashMap<String,String> protIDACMap = new HashMap<String,String>();
        for (DBSequenceType protein : proteins) {
            protIDACMap.put(protein.getId(),protein.getAccession());
        }

        List<PeptideEvidenceType> peptideProteinMap = seqCollection.getPeptideEvidence();
        if (peptideProteinMap==null || peptideProteinMap.size()==0) return;

        peptideIDProteinMap = new HashMap<String,List<String>>();
        for (PeptideEvidenceType entry : peptideProteinMap) {
            if (peptideIDProteinMap.containsKey(entry.getPeptideRef())) {
                List<String> acs = peptideIDProteinMap.get(entry.getPeptideRef());
                if (!acs.contains(entry.getDBSequenceRef()))  {
                    acs.add(protIDACMap.get(entry.getDBSequenceRef()));
                }
            } else {
                List<String> acs = new ArrayList<String>();
                acs.add(protIDACMap.get(entry.getDBSequenceRef()));
                peptideIDProteinMap.put(entry.getPeptideRef(),acs);
            }
        }
    }

    protected void readPeptideIDProteinPositionMap(MzIdentMLType doc) {

        SequenceCollectionType seqCollection = doc.getSequenceCollection();
        if (seqCollection==null) return;

        List<PeptideEvidenceType> peptideEvidences = seqCollection.getPeptideEvidence();
        if (peptideEvidences==null || peptideEvidences.size()==0) return;

        peptideIDPositionMap = new HashMap<String,PeptideEvidenceType>();
        for (PeptideEvidenceType entry : peptideEvidences) {
            peptideIDPositionMap.put(entry.getPeptideRef(),entry);
        }
    }

    protected PeptideMatch readPeptide(String peptideRef, SequenceCollectionType sequenceCollection) {

        if (peptideRefMap == null) {
            peptideRefMap = new HashMap<String, PeptideType>();

            for(PeptideType peptideType : sequenceCollection.getPeptide()) {

                peptideRefMap.put(peptideType.getId(), peptideType);
            }
        }

        if (peptideRefMap.containsKey(peptideRef)) {

            PeptideType peptideType = peptideRefMap.get(peptideRef);
            PeptideMatch peptideMatch = new PeptideMatch(peptideType.getPeptideSequence());

            for(ModificationType modType : peptideType.getModification()) {

                Double deltaMass = modType.getMonoisotopicMassDelta();
                List<CVParamType> modTypes = modType.getCvParam();

                int index = modType.getLocation() - 1;
                ModificationMatch modificationMatch = new ModificationMatch(deltaMass);

                if (!modTypes.isEmpty()) {

                    Optional<Modification> modOpt = modResolver.resolve(modTypes.get(0).getName());
                    if(modOpt.isPresent()) modificationMatch.addModification(modOpt.get());
                    else throw new IllegalStateException("Cannot find a modification for " + modTypes.get(0).getName());
                }

                if (index < 0) {

                    peptideMatch.addModificationMatch(ModAttachment.N_TERM, modificationMatch);
                } else if(index == peptideType.getPeptideSequence().length()) {

                    peptideMatch.addModificationMatch(ModAttachment.C_TERM, modificationMatch);
                } else {

                    peptideMatch.addModificationMatch(index, modificationMatch);
                }
            }

            if (peptideIDPositionMap!=null && peptideIDPositionMap.containsKey(peptideRef)){
                if (peptideIDPositionMap.get(peptideRef).getPre().equals("-")) {
                    peptideMatch.setProteinNterm(true);
                } else {
                    peptideMatch.setProteinNterm(false);
                }
            }

            if (peptideIDProteinMap!=null && peptideIDProteinMap.containsKey(peptideRef)) {
                peptideMatch.addProteinACs(peptideIDProteinMap.get(peptideRef));
            }

            return peptideMatch;
        } else {

            throw new IllegalStateException("Do not have peptide " + peptideRef);
        }
    }

    private int extractInteger(String value) {

        Matcher matcher = patternInteger.matcher(value);

        if(matcher.find()) {

            return Integer.parseInt(matcher.group(0));
        } else {

            throw new IllegalStateException("Cannot extract integer from " + value);
        }
    }

    private CVParamMap convertToCVMap(List<AbstractParamType> paramGroup) {

        if(paramGroup == null || paramGroup.isEmpty()) return new CVParamMap();

        CVParamMap paramMap = new CVParamMap();
        for(AbstractParamType paramType : paramGroup) {

            if (paramType instanceof CVParamType) {

                CVParamType cvParamType = (CVParamType)paramType;
                paramMap.put(cvParamType.getAccession(), cvParamType);
            }
        }

        return paramMap;
    }

    /**
     * Provides convenient methods to parse values and provide default values if a key is missing
     */
    private static class CVParamMap extends HashMap<String, CVParamType> {

        public String getString(String accession, String defaultValue) {

            CVParamType paramType = get(accession);
            if(paramType == null) return defaultValue;
            else return paramType.getValue();
        }

        public ScanNumberList getScanNumberList(String accession) {

            CVParamType cvParamType = get(accession);
            if(cvParamType == null) return new ScanNumberList();

            try {
                int scanNumber = Integer.parseInt(cvParamType.getValue());

                return new ScanNumberList(scanNumber);
            } catch (NumberFormatException e) {

                throw new UnsupportedOperationException("Cannot yet parse scan number like " + cvParamType.getValue());
            }
        }

        public RetentionTimeList getRetentionTimeList(String accession) {

            CVParamType cvParamType = get(accession);
            if(cvParamType == null) return new RetentionTimeList();

            String unit = cvParamType.getUnitName();

            TimeUnit timeUnit;
            if("second".equals(unit)) {

                timeUnit = TimeUnit.SECOND;
            } else {

                throw new UnsupportedOperationException("Cannot parse units = " + unit);
            }

            double time;
            try {
                time = Double.parseDouble(cvParamType.getValue());
            } catch (NumberFormatException e) {

                throw new UnsupportedOperationException("Time values of " + cvParamType.getValue() + " are not yet suported");
            }

            RetentionTimeList retentionTimes = new RetentionTimeList();
            retentionTimes.add(time, timeUnit);

            return retentionTimes;
        }

        public double getDouble(String accession, double defaultValue) {

            CVParamType cvParamType = get(accession);
            if(cvParamType == null) return defaultValue;

            try {

                return Double.parseDouble(cvParamType.getValue());
            } catch (NumberFormatException e) {

                throw new NumberFormatException("Could not format the mascot score " + cvParamType.getValue() + " as a double");
            }
        }
    }
}
