/**
 * Copyright (c) 2010, SIB. All rights reserved.
 *
 * SIB (Swiss Institute of Bioinformatics) - http://www.isb-sib.ch Host -
 * http://mzjava.expasy.org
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
package org.expasy.mzjava.proteomics.io.ms.ident;

import com.google.common.base.Function;
import com.google.common.base.Optional;
import com.google.common.base.Preconditions;
import org.expasy.mzjava.core.mol.MassCalculator;
import org.expasy.mzjava.core.mol.PeriodicTable;
import org.expasy.mzjava.core.ms.AbsoluteTolerance;
import org.expasy.mzjava.core.ms.Tolerance;
import org.expasy.mzjava.core.ms.spectrum.ScanNumberDiscrete;
import org.expasy.mzjava.core.ms.spectrum.ScanNumberInterval;
import org.expasy.mzjava.proteomics.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis;
import org.expasy.mzjava.proteomics.io.ms.ident.pepxml.v117.NameValueType;
import org.expasy.mzjava.proteomics.io.ms.ident.pepxml.v117.PeptideprophetResult;
import org.expasy.mzjava.proteomics.mol.AminoAcid;
import org.expasy.mzjava.proteomics.mol.modification.ModAttachment;
import org.expasy.mzjava.proteomics.mol.modification.Modification;
import org.expasy.mzjava.proteomics.ms.ident.*;
import org.xml.sax.InputSource;
import org.xml.sax.SAXException;
import org.xml.sax.XMLReader;
import org.xml.sax.helpers.XMLReaderFactory;

import javax.xml.bind.JAXBContext;
import javax.xml.bind.JAXBException;
import javax.xml.bind.Unmarshaller;
import javax.xml.transform.sax.SAXSource;
import java.io.*;
import java.math.BigInteger;
import java.util.*;

import static org.expasy.mzjava.proteomics.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis.MsmsRunSummary;
import static org.expasy.mzjava.proteomics.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery;

/**
 * @author Markus Muller
 * @version 1.0
 */
public class PepXmlReader implements PsmReader {

    protected Function<ModificationMatch,ModificationMatch> modifMatchMapper;
    protected Function<PeptideMatch, PeptideMatch> peptideMatchMapper;
    protected Function<SpectrumIdentifier, SpectrumIdentifier> spectrumMapper;
    protected Function<File,String> projectNameMapper;

    protected Map<AminoAcid,Set<Modification>> aaModifMap;
    protected Map<ModAttachment,Set<Modification>> termModifMap;

    protected Tolerance modifMassNumericTol;

    String projectName;

    public PepXmlReader() {
        aaModifMap = new HashMap<>();
        termModifMap = new HashMap<>();

        modifMassNumericTol = new AbsoluteTolerance(0.001);

        modifMatchMapper = new Function<ModificationMatch, ModificationMatch>() {
            @Override
            public ModificationMatch apply(ModificationMatch modificationMatch) {
                return modificationMatch;
            }
        };

        peptideMatchMapper = new Function<PeptideMatch, PeptideMatch>() {
            @Override
            public PeptideMatch apply(PeptideMatch peptideMatch) {
                return peptideMatch;
            }
        };

        spectrumMapper = new Function<SpectrumIdentifier, SpectrumIdentifier>() {
            @Override
            public SpectrumIdentifier apply(SpectrumIdentifier spectrumIdentifier) {
                return spectrumIdentifier;
            }
        };

        projectNameMapper = new Function<File, String>() {
            @Override
            public String apply(File pepXMLFile) {

                return pepXMLFile.getName();
            }
        };
    }

    public void setProjectName(String projectName) {
        this.projectName = projectName;
    }

    public void setModifMatchMapper(Function<ModificationMatch, ModificationMatch> modifMatchMapper) {
        this.modifMatchMapper = modifMatchMapper;
    }

    public void setPeptideMatchMapper(Function<PeptideMatch, PeptideMatch> peptideMatchMapper) {
        this.peptideMatchMapper = peptideMatchMapper;
    }

    public void setAaModifMap(Map<AminoAcid, Set<Modification>> aaModifMap) {
        this.aaModifMap = aaModifMap;
    }

    public void setTermModifMap(Map<ModAttachment, Set<Modification>> termModifMap) {
        this.termModifMap = termModifMap;
    }

    public void addSideChainModification(AminoAcid aa, Modification modification) {

        if (!aaModifMap.containsKey(aa)) {
            aaModifMap.put(aa,new HashSet<Modification>());
        }
        aaModifMap.get(aa).add(modification);
    }

    public void addTermModification(ModAttachment attachment, Modification modification) {

        if (!termModifMap.containsKey(attachment)) {
            termModifMap.put(attachment,new HashSet<Modification>());
        }
        termModifMap.get(attachment).add(modification);
    }

    public void setModifMassNumericTol(Tolerance modifMassNumericTol) {
        this.modifMassNumericTol = modifMassNumericTol;
    }

    public void parse(InputStream inputStream, final SearchResultMap searchResultMap) {

        parse(inputStream, new PSMReaderCallback() {
            @Override
            public void resultRead(SpectrumIdentifier identifier, PeptideMatch searchResult) {

            searchResultMap.put(identifier, searchResult);
            }
        });
    }

    @Override
    public void parse(File file, PSMReaderCallback callback) {

        projectName = projectNameMapper.apply(file);
        try {
            parse(new InputSource(new BufferedInputStream(new FileInputStream(file))), callback);
        } catch (FileNotFoundException | JAXBException | SAXException e) {

            throw new IllegalStateException(e);
        }
    }

    @Override
    public void parse(Reader reader, PSMReaderCallback callback) {

        try {

            parse(new InputSource(reader), callback);
        } catch (JAXBException | SAXException e) {

            throw new IllegalStateException(e);
        }
    }

    public void parse(InputStream inputStream, PSMReaderCallback callback) {

        try {

            parse(new InputSource(inputStream), callback);
        } catch (JAXBException | SAXException e) {

            throw new IllegalStateException(e);
        }
    }

    private void parse(InputSource inputSource, PSMReaderCallback callback) throws SAXException, JAXBException {

        Class<MsmsPipelineAnalysis> docClass = MsmsPipelineAnalysis.class;

        String packageName = docClass.getPackage().getName();
        XMLReader reader = XMLReaderFactory.createXMLReader();
        reader.setFeature("http://apache.org/xml/features/allow-java-encodings", true);
        NamespaceFilterXMLReader filter = new NamespaceFilterXMLReader("http://regis-web.systemsbiology.net/pepXML");
        filter.setParent(reader);

        SAXSource ss = new SAXSource(filter, inputSource);

        JAXBContext jc = JAXBContext.newInstance(packageName);
        Unmarshaller u = jc.createUnmarshaller();
        MsmsPipelineAnalysis doc = (MsmsPipelineAnalysis) u.unmarshal(ss);

        List<MsmsRunSummary.SearchSummary.AminoacidModification> internalModifs = new ArrayList<>();
        List<MsmsRunSummary.SearchSummary.TerminalModification> terminalModifs = new ArrayList<>();

        for (MsmsRunSummary msmsRunSummary : doc.getMsmsRunSummary()) {

            List<MsmsRunSummary.SearchSummary> searchSummaryList = msmsRunSummary.getSearchSummary();
            if (searchSummaryList != null) {
                for (MsmsRunSummary.SearchSummary searchSummary : searchSummaryList) {
                    if (searchSummary.getAminoacidModification().size() > 0) {
                        internalModifs.addAll(searchSummary.getAminoacidModification());
                    }

                    if (searchSummary.getTerminalModification().size() > 0) {
                        terminalModifs.addAll(searchSummary.getTerminalModification());
                    }
                }
            }


            for (SpectrumQuery query : msmsRunSummary.getSpectrumQuery()) {

                SpectrumIdentifier identifier = new SpectrumIdentifier(query.getSpectrum());
                int startScan = (int) query.getStartScan();
                int endScan = (int) query.getEndScan();
                if (startScan >= endScan) identifier.addScanNumber(new ScanNumberDiscrete(startScan));
                else identifier.addScanNumber(new ScanNumberInterval(startScan, endScan));

                identifier.setAssumedCharge(intValue(query.getAssumedCharge()));
                identifier.setPrecursorNeutralMass(query.getPrecursorNeutralMass());
                if (identifier.getAssumedCharge().isPresent() && identifier.getPrecursorNeutralMass().isPresent()) {
                    identifier.setPrecursorMz(identifier.getPrecursorNeutralMass().get()/identifier.getAssumedCharge().get()+ MassCalculator.PROTON_MASS);
                }
                identifier.setIndex((int) query.getIndex());
                if (query.getPrecursorIntensity() != null)
                    identifier.setPrecursorIntensity(query.getPrecursorIntensity());
                identifier.setName(projectName);

                for (SpectrumQuery.SearchResult result : query.getSearchResult()) {

                    for (SpectrumQuery.SearchResult.SearchHit searchHit : result.getSearchHit()) {

                        String peptideSequence = searchHit.getPeptide().toUpperCase();
                        boolean discardSeq = peptideSequence.contains("B") || peptideSequence.contains("J")
                                || peptideSequence.contains("O") || peptideSequence.contains("U")
                                || peptideSequence.contains("X") || peptideSequence.contains("Z");

                        if (!discardSeq) {
                            processSearchHit(callback, identifier, searchHit, internalModifs, terminalModifs);
                        }
                    }
                }
            }
        }
    }

    private void processSearchHit(
            PSMReaderCallback callback,
            SpectrumIdentifier identifier,
            SpectrumQuery.SearchResult.SearchHit searchHit,
            List<MsmsRunSummary.SearchSummary.AminoacidModification> internalModifs,
            List<MsmsRunSummary.SearchSummary.TerminalModification> terminalModifs) {

        String peptideSequence = searchHit.getPeptide();

        PeptideMatch peptideMatch = new PeptideMatch(peptideSequence);
        peptideMatch.setRank((int) searchHit.getHitRank());
        peptideMatch.setNumMatchedIons(intValue(searchHit.getNumMatchedIons()));
        peptideMatch.setTotalNumIons(intValue(searchHit.getTotNumIons()));
        peptideMatch.setMassDiff(parseDouble(searchHit.getMassdiff()));
        peptideMatch.setNumMissedCleavages(intValue(searchHit.getNumMissedCleavages()));
        peptideMatch.setRejected(parseBoolean(searchHit.getIsRejected()));
        peptideMatch.addProteinMatch(newProteinMatch(searchHit));
        for (SpectrumQuery.SearchResult.SearchHit.AlternativeProtein protein : searchHit.getAlternativeProtein()) {
            protein.setPeptideNextAa("?");
            protein.setPeptidePrevAa("?");
            peptideMatch.addProteinMatch(newProteinMatch(protein));
        }

        peptideMatch.setNeutralPeptideMass(searchHit.getCalcNeutralPepMass());

        SpectrumQuery.SearchResult.SearchHit.ModificationInfo modInfo = searchHit.getModificationInfo();
        if (modInfo != null) copyModInfo(peptideMatch, modInfo);

        for (NameValueType searchScore : searchHit.getSearchScore()) {

            final String name = searchScore.getName();
            final double value = parseDouble(searchScore.getValueAttribute());
            peptideMatch.addScore(name, value);
        }

        readAnalysisResult(searchHit, peptideMatch);
        callback.resultRead(spectrumMapper.apply(identifier), peptideMatchMapper.apply(peptideMatch));
    }

    private PeptideProteinMatch newProteinMatch(SpectrumQuery.SearchResult.SearchHit.AlternativeProtein protein) {

        return new PeptideProteinMatch(protein.getProtein(), Optional.<String>absent(), Optional.fromNullable(protein.getPeptidePrevAa()), Optional.fromNullable(protein.getPeptideNextAa()), PeptideProteinMatch.HitType.UNKNOWN);
    }

    private PeptideProteinMatch newProteinMatch(SpectrumQuery.SearchResult.SearchHit searchHit) {

        return new PeptideProteinMatch(searchHit.getProtein(), Optional.<String>absent(), Optional.fromNullable(searchHit.getPeptidePrevAa()), Optional.fromNullable(searchHit.getPeptideNextAa()), PeptideProteinMatch.HitType.UNKNOWN);
    }

    private void copyModInfo(
            PeptideMatch peptideMatch,
            SpectrumQuery.SearchResult.SearchHit.ModificationInfo modInfo) {

        if (modInfo.getModAminoacidMass() != null) {
            for (SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass modAaMass : modInfo.getModAminoacidMass()) {

                int modPos = modAaMass.getPosition().intValue() - 1;
                String peptide = peptideMatch.toSymbolString();
                AminoAcid aa = AminoAcid.valueOf(peptide.charAt(modPos));
                double massDiff = modAaMass.getMass()-aa.getMassOfMonomer();

                boolean matched = false;
                if (aaModifMap.containsKey(aa)) {
                    for (Modification modif : aaModifMap.get(aa)) {
                        if (modifMassNumericTol.withinTolerance(modif.getMolecularMass(),massDiff)) {
                            peptideMatch.addModificationMatch(modPos, modifMatchMapper.apply(new ModificationMatch(modif,aa,modPos,ModAttachment.SIDE_CHAIN)));
                            matched = true;
                        }
                    }
                }
                if (!matched)
                    peptideMatch.addModificationMatch(modPos, modifMatchMapper.apply(new ModificationMatch(massDiff,aa,modPos,ModAttachment.SIDE_CHAIN)));
            }
        }
        if (modInfo.getModNtermMass() != null) {

            double massDiff = modInfo.getModNtermMass() - PeriodicTable.H_MASS;
            boolean matched = false;
            if (termModifMap.containsKey(ModAttachment.N_TERM)) {
                for (Modification modif : termModifMap.get(ModAttachment.N_TERM)) {
                    if (modifMassNumericTol.withinTolerance(modif.getMolecularMass(),massDiff)) {
                        peptideMatch.addModificationMatch(ModAttachment.N_TERM, modifMatchMapper.apply(new ModificationMatch(modif,peptideMatch.getSymbol(0),0,ModAttachment.N_TERM)));
                        matched = true;
                    }
                }
            }
            if (!matched)
                peptideMatch.addModificationMatch(ModAttachment.N_TERM, modifMatchMapper.apply(new ModificationMatch(massDiff,peptideMatch.getSymbol(0),0,ModAttachment.N_TERM)));
        }
        if (modInfo.getModCtermMass() != null) {

            double massDiff = modInfo.getModCtermMass() - PeriodicTable.H_MASS * 2 + PeriodicTable.O_MASS;
            boolean matched = false;
            int modPos = peptideMatch.size() - 1;
            if (termModifMap.containsKey(ModAttachment.C_TERM)) {
                for (Modification modif : termModifMap.get(ModAttachment.C_TERM)) {
                    if (modifMassNumericTol.withinTolerance(modif.getMolecularMass(), massDiff)) {
                        peptideMatch.addModificationMatch(ModAttachment.C_TERM, modifMatchMapper.apply(new ModificationMatch(modif,peptideMatch.getSymbol(modPos),modPos,ModAttachment.C_TERM)));
                        matched = true;
                    }
                }
            }
            if (!matched)
                peptideMatch.addModificationMatch(ModAttachment.C_TERM, modifMatchMapper.apply(new ModificationMatch(massDiff,peptideMatch.getSymbol(modPos),modPos,ModAttachment.C_TERM)));
        }
    }

    private int intValue(BigInteger integer) {

        return integer == null ? 0 : integer.intValue();
    }

    private void readAnalysisResult(SpectrumQuery.SearchResult.SearchHit searchHit, PeptideMatch searchResult) {

        for (SpectrumQuery.SearchResult.SearchHit.AnalysisResult analysisResult : searchHit.getAnalysisResult()) {

            Object any = analysisResult.getAny();
            if (any instanceof PeptideprophetResult) {

                PeptideprophetResult peptideprophetResult = (PeptideprophetResult) any;
                searchResult.addScore("peptideprophet", peptideprophetResult.getProbability());
            }
        }
    }

    private double parseDouble(String number) {

        if (number.startsWith("+-")) number = number.substring(2);

        return Double.parseDouble(number);
    }

    private boolean parseBoolean(BigInteger value) {

        return value != null && value.intValue() == 1;
    }


    public static class Builder {
        protected Function<ModificationMatch,ModificationMatch> modifMatchMapper;
        protected Function<PeptideMatch, PeptideMatch> peptideMatchMapper;
        protected Function<SpectrumIdentifier, SpectrumIdentifier> spectrumMapper;
        protected Function<File,String> projectNameMapper;

        protected Map<AminoAcid,Set<Modification>> aaModifMap;
        protected Map<ModAttachment,Set<Modification>> termModifMap;

        protected Tolerance modifMassNumericTol;

        protected String projectName;

        protected Builder() {
            aaModifMap = new HashMap<>();

            modifMassNumericTol = new AbsoluteTolerance(0.001);

            modifMatchMapper = new Function<ModificationMatch, ModificationMatch>() {
                @Override
                public ModificationMatch apply(ModificationMatch modificationMatch) {
                    return modificationMatch;
                }
            };

            peptideMatchMapper = new Function<PeptideMatch, PeptideMatch>() {
                @Override
                public PeptideMatch apply(PeptideMatch peptideMatch) {
                    return peptideMatch;
                }

            };

            spectrumMapper = new Function<SpectrumIdentifier, SpectrumIdentifier>() {
                @Override
                public SpectrumIdentifier apply(SpectrumIdentifier spectrumIdentifier) {
                    return spectrumIdentifier;
                }
            };

            projectNameMapper = new Function<File, String>() {
                @Override
                public String apply(File pepXMLFile) {
                    String name = pepXMLFile.getName();
                    int index = name.indexOf('.');
                    return name.substring(0,index);
                }
            };
        }

        public static Builder getBuilder() {
            return new Builder();
        }

        public Builder addSideChainModification(AminoAcid aa, Modification modification) {

            if (!aaModifMap.containsKey(aa)) {
                aaModifMap.put(aa,new HashSet<Modification>());
            }
            aaModifMap.get(aa).add(modification);

            return this;
        }

        public Builder addTermModification(ModAttachment attachment, Modification modification) {

            if (!termModifMap.containsKey(attachment)) {
                termModifMap.put(attachment,new HashSet<Modification>());
            }
            termModifMap.get(attachment).add(modification);

            return this;
        }

        public Builder peptideMatchMapper(Function<PeptideMatch, PeptideMatch> peptideMatchMapper) {
            this.peptideMatchMapper = peptideMatchMapper;

            return this;
        }

        public Builder spectrumMapper(Function<SpectrumIdentifier, SpectrumIdentifier> spectrumMapper) {
            this.spectrumMapper = spectrumMapper;

            return this;
        }

        public Builder modifMatchMapper(Function<ModificationMatch, ModificationMatch> modifMatchMapper) {
            this.modifMatchMapper = modifMatchMapper;

            return this;
        }

        public Builder projectNameMapper(Function<File, String> projectNameMapper) {
            this.projectNameMapper = projectNameMapper;

            return this;
        }

        public Builder modifMassNumericPrec(Tolerance modifMassNumericTol){
            this.modifMassNumericTol = modifMassNumericTol;

            return this;
        }

        public void useDefaultModifications() {
            setDefaultModifs();
        }


        public PepXmlReader build() {
            Preconditions.checkNotNull(modifMatchMapper);
            Preconditions.checkNotNull(peptideMatchMapper);

            PepXmlReader pepXmlReader = new PepXmlReader();
            pepXmlReader.setModifMatchMapper(modifMatchMapper);
            pepXmlReader.setPeptideMatchMapper(peptideMatchMapper);
            pepXmlReader.setAaModifMap(aaModifMap);
            pepXmlReader.setTermModifMap(termModifMap);
            pepXmlReader.setModifMassNumericTol(modifMassNumericTol);

            return pepXmlReader;
        }

        private void setDefaultModifs(){

            addSideChainModification(AminoAcid.M,Modification.parseModification("O"));
            addSideChainModification(AminoAcid.C,Modification.parseModification("C2H3NO"));
            addSideChainModification(AminoAcid.S,Modification.parseModification("HO3P"));
            addSideChainModification(AminoAcid.T,Modification.parseModification("HO3P"));
            addSideChainModification(AminoAcid.Y,Modification.parseModification("HO3P"));
            addSideChainModification(AminoAcid.N,Modification.parseModification("H-1N-1O"));
            addSideChainModification(AminoAcid.Q,Modification.parseModification("H-1N-1O"));
            addSideChainModification(AminoAcid.T,Modification.parseModification("H-3N-1"));
            addSideChainModification(AminoAcid.S,Modification.parseModification("H-3N-1"));
            addSideChainModification(AminoAcid.K,Modification.parseModification("C2H2O"));
            addTermModification(ModAttachment.N_TERM,Modification.parseModification("C2H2O"));
            addSideChainModification(AminoAcid.K,Modification.parseModification("CH2"));

        }

    }
}
