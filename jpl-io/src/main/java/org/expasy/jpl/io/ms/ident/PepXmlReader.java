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
package org.expasy.jpl.io.ms.ident;

import com.google.common.base.Optional;
import org.expasy.jpl.core.mol.AAMassTable;
import org.expasy.jpl.core.mol.AminoAcid;
import org.expasy.jpl.core.mol.MassTable;
import org.expasy.jpl.core.mol.modification.ModAttachment;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;
import org.expasy.jpl.core.ms.ident.ModificationMatch;
import org.expasy.jpl.core.ms.ident.PeptideMatch;
import org.expasy.jpl.core.ms.ident.SearchResultMap;
import org.expasy.jpl.core.ms.ident.SpectrumIdentifier;
import org.expasy.jpl.core.ms.spectrum.ScanNumberDiscrete;
import org.expasy.jpl.core.ms.spectrum.ScanNumberInterval;
import org.expasy.jpl.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis;
import org.expasy.jpl.io.ms.ident.pepxml.v117.NameValueType;
import org.expasy.jpl.io.ms.ident.pepxml.v117.PeptideprophetResult;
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
import java.util.ArrayList;
import java.util.List;

import static org.expasy.jpl.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis.MsmsRunSummary;
import static org.expasy.jpl.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery;

/**
 * @author ohorlach
 * @version 1.0
 */
public class PepXmlReader implements PsmReader {

    private MassTable<AminoAcid> aaMassTable = AAMassTable.getInstance();

    public PepXmlReader() {

    }

    public void parse(InputStream inputStream, final SearchResultMap searchResultMap) {

        parse(inputStream, new IdentParserCallback() {
            @Override
            public void resultRead(SpectrumIdentifier identifier, PeptideMatch searchResult) {
                searchResultMap.put(identifier, searchResult);
            }

            @Override
            public void peptideProteinRead(Peptide peptide, String proteinAccession) {}
        });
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

        try {

            Class<MsmsPipelineAnalysis> docClass = MsmsPipelineAnalysis.class;

            String packageName = docClass.getPackage().getName();
            XMLReader reader = XMLReaderFactory.createXMLReader();
            reader.setFeature("http://apache.org/xml/features/allow-java-encodings", true);
            NamespaceFilterXMLReader filter = new NamespaceFilterXMLReader("http://regis-web.systemsbiology.net/pepXML");
            filter.setParent(reader);

            InputSource is = new InputSource(inputStream);
            SAXSource ss = new SAXSource(filter, is);

            JAXBContext jc = JAXBContext.newInstance(packageName);
            Unmarshaller u = jc.createUnmarshaller();
            MsmsPipelineAnalysis doc = (MsmsPipelineAnalysis) u.unmarshal(ss);

            List<MsmsRunSummary.SearchSummary.AminoacidModification> internalModifs = new ArrayList<MsmsRunSummary.SearchSummary.AminoacidModification>();
            List<MsmsRunSummary.SearchSummary.TerminalModification> terminalModifs = new ArrayList<MsmsRunSummary.SearchSummary.TerminalModification>();

            for (MsmsRunSummary msmsRunSummary : doc.getMsmsRunSummary()) {

                List<MsmsRunSummary.SearchSummary> searchSummaryList = msmsRunSummary.getSearchSummary();
                if (searchSummaryList!=null) {
                    for (MsmsRunSummary.SearchSummary searchSummary : searchSummaryList) {
                        internalModifs.addAll(searchSummary.getAminoacidModification());
                        terminalModifs.addAll(searchSummary.getTerminalModification());
                    }
                }


                for (SpectrumQuery query : msmsRunSummary.getSpectrumQuery()) {

                    SpectrumIdentifier identifier = new SpectrumIdentifier();
                    identifier.setSpectrum(query.getSpectrum());
                    int startScan = (int) query.getStartScan();
                    int endScan = (int) query.getEndScan();
                    if (startScan >= endScan) identifier.addScanNumber(new ScanNumberDiscrete(startScan));
                    else identifier.addScanNumber(new ScanNumberInterval(startScan, endScan));

                    identifier.setPrecursorNeutralMass(query.getPrecursorNeutralMass());
                    identifier.setAssumedCharge(intValue(query.getAssumedCharge()));
                    identifier.setIndex((int) query.getIndex());

                    for (SpectrumQuery.SearchResult result : query.getSearchResult()) {

                        for (SpectrumQuery.SearchResult.SearchHit searchHit : result.getSearchHit()) {

                            String  peptideSequence = searchHit.getPeptide();
                            boolean discardSeq = peptideSequence.contains("B") || peptideSequence.contains("J")
                                    || peptideSequence.contains("O") || peptideSequence.contains("U")
                                    || peptideSequence.contains("X") || peptideSequence.contains("Z");

                            if (!discardSeq) {
                                processSearchHit(callback, identifier, searchHit,internalModifs,terminalModifs);
                            }
                        }
                    }
                }
        }
        } catch (JAXBException e) {

            throw new IllegalStateException(e);
        } catch (SAXException e) {

            throw new IllegalStateException(e);
        }
    }

    private void processSearchHit(
            IdentParserCallback callback,
            SpectrumIdentifier identifier,
            SpectrumQuery.SearchResult.SearchHit searchHit,
            List<MsmsRunSummary.SearchSummary.AminoacidModification> internalModifs,
            List<MsmsRunSummary.SearchSummary.TerminalModification> terminalModifs) {

        String  peptideSequence = searchHit.getPeptide();

        PeptideMatch peptideMatch = new PeptideMatch(peptideSequence);
        peptideMatch.setRank((int) searchHit.getHitRank());
        peptideMatch.setNumMatchedIons(intValue(searchHit.getNumMatchedIons()));
        peptideMatch.setTotalNumIons(intValue(searchHit.getTotNumIons()));
        peptideMatch.setMassDiff(parseDouble(searchHit.getMassdiff()));
        peptideMatch.setNumMissedCleavages(intValue(searchHit.getNumMissedCleavages()));
        peptideMatch.setRejected(parseBoolean(searchHit.getIsRejected()));
        peptideMatch.addProteinAC(searchHit.getProtein());
        for (SpectrumQuery.SearchResult.SearchHit.AlternativeProtein protein : searchHit.getAlternativeProtein()) {
            peptideMatch.addProteinAC(protein.getProtein());
        }

        peptideMatch.setProteinNterm(searchHit.getPeptidePrevAa().equals("-"));
        peptideMatch.setProteinCterm(searchHit.getPeptideNextAa().equals("-"));

        SpectrumQuery.SearchResult.SearchHit.ModificationInfo modInfo = searchHit.getModificationInfo();
        if(modInfo != null) copyModInfo(peptideMatch, modInfo,internalModifs,terminalModifs);

        for(NameValueType searchScore : searchHit.getSearchScore()) {

            final String name = searchScore.getName();
            final double value = parseDouble(searchScore.getValueAttribute());
            peptideMatch.addScore(name, value);
        }

        readAnalysisResult(searchHit, peptideMatch);

//        callback.peptideProteinRead(peptideSequence, searchHit.getProtein()); todo
//        for(SpectrumQuery.SearchResult.SearchHit.AlternativeProtein altProtein : searchHit.getAlternativeProtein()) {
//
//            callback.peptideProteinRead(peptideSequence, altProtein.getProtein());
//        }
        callback.resultRead(identifier, peptideMatch);
    }

    private void copyModInfo (
            PeptideMatch peptideMatch,
            SpectrumQuery.SearchResult.SearchHit.ModificationInfo modInfo,
            List<MsmsRunSummary.SearchSummary.AminoacidModification> internalModifs,
            List<MsmsRunSummary.SearchSummary.TerminalModification> terminalModifs)  throws IllegalStateException
    {

        if(modInfo.getModAminoacidMass() != null) {
            for (SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass modAaMass : modInfo.getModAminoacidMass()) {

                Optional<MsmsRunSummary.SearchSummary.AminoacidModification> modif = fetchInternalModif(peptideMatch,modAaMass,internalModifs);
                int modPosition = modAaMass.getPosition().intValue() - 1;

                if (modif.isPresent()) {
                    peptideMatch.addModificationMatch(modPosition, new ModificationMatch(Double.parseDouble(modif.get().getMassdiff())));
                } else {
                    throw new IllegalStateException("Unknown modification "+modInfo.toString()+" while parsing pepXML file. Please add aminoacid_modification entry.");
                }
            }
        }
        if(modInfo.getModNtermMass() != null) {

            Optional<MsmsRunSummary.SearchSummary.TerminalModification>  modif = fetchTerminalModif(modInfo,terminalModifs);
            if (modif.isPresent()) {
                peptideMatch.addModificationMatch(ModAttachment.N_TERM, new ModificationMatch(Double.parseDouble(modif.get().getMassdiff())));
            } else {
                throw new IllegalStateException("Unknown modification "+modInfo.toString()+" while parsing pepXML file. Please add terminal_modification entry.");
            }
        }
        if(modInfo.getModCtermMass() != null) {

            Optional<MsmsRunSummary.SearchSummary.TerminalModification>  modif = fetchTerminalModif(modInfo,terminalModifs);
            if (modif.isPresent()) {
                peptideMatch.addModificationMatch(ModAttachment.C_TERM, new ModificationMatch(Double.parseDouble(modif.get().getMassdiff())));
            } else {
                throw new IllegalStateException("Unknown modification "+modInfo.toString()+" while parsing pepXML file. Please add terminal_modification entry.");
            }
        }
    }

    private int intValue(BigInteger integer) {

        return integer == null ? 0 : integer.intValue();
    }

    private void readAnalysisResult(SpectrumQuery.SearchResult.SearchHit searchHit, PeptideMatch searchResult) {

        for(SpectrumQuery.SearchResult.SearchHit.AnalysisResult analysisResult : searchHit.getAnalysisResult()) {

            Object any = analysisResult.getAny();
            if(any instanceof PeptideprophetResult) {

                PeptideprophetResult peptideprophetResult = (PeptideprophetResult)any;
                searchResult.addScore("peptideprophet", peptideprophetResult.getProbability());
            }
        }
    }

    private double parseDouble(String number) {

        if(number.startsWith("+-")) number = number.substring(2);

        return Double.parseDouble(number);
    }

    private boolean parseBoolean(BigInteger value) {

        return value != null && value.intValue() == 1;
    }

    private Optional<MsmsRunSummary.SearchSummary.AminoacidModification> fetchInternalModif(
            PeptideMatch peptideMatch,
            SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass modAaMass,
            List<MsmsRunSummary.SearchSummary.AminoacidModification> internalModifs)
    {
        Optional<MsmsRunSummary.SearchSummary.AminoacidModification> modifMatch = Optional.absent();

        String peptide = peptideMatch.toSymbolString();
        int modPos = modAaMass.getPosition().intValue();
        String aa =String.valueOf(peptide.charAt(modPos-1));
        double totalMass = modAaMass.getMass();

        for (MsmsRunSummary.SearchSummary.AminoacidModification listedModif : internalModifs) {
            if (aa.equals(listedModif.getAminoacid()) && Math.abs(totalMass-listedModif.getMass())<0.001) {
                modifMatch = Optional.of(listedModif);
                break;
            }
        }

        return modifMatch;
    }


    private Optional<MsmsRunSummary.SearchSummary.TerminalModification> fetchTerminalModif(
        SpectrumQuery.SearchResult.SearchHit.ModificationInfo modInfo,
        List<MsmsRunSummary.SearchSummary.TerminalModification> terminalModifs)
    {
        Optional<MsmsRunSummary.SearchSummary.TerminalModification> modifMatch = Optional.absent();

        for (MsmsRunSummary.SearchSummary.TerminalModification listedModif : terminalModifs) {

            if (listedModif.getTerminus().equals("n")  && modInfo.getModNtermMass() != null) {
                double totalMass = modInfo.getModNtermMass();
                if (Math.abs(totalMass-listedModif.getMass())<0.001) {
                    modifMatch = Optional.of(listedModif);
                    break;
                }
            }

            if (listedModif.getTerminus().equals("c")  && modInfo.getModNtermMass() != null) {
                double totalMass = modInfo.getModCtermMass();
                if (Math.abs(totalMass-listedModif.getMass())<0.001) {
                    modifMatch = Optional.of(listedModif);
                    break;
                }

            }

        }

        return modifMatch;
    }

}
