package org.expasy.mzjava.proteomics.io.ms.ident;

import com.google.common.base.Optional;
import org.expasy.mzjava.core.mol.PeriodicTable;
import org.expasy.mzjava.core.ms.spectrum.ScanNumberDiscrete;
import org.expasy.mzjava.core.ms.spectrum.ScanNumberInterval;
import org.expasy.mzjava.proteomics.io.ms.ident.pepxml.v117.NameValueType;
import org.expasy.mzjava.proteomics.io.ms.ident.pepxml.v117.PeptideprophetResult;
import org.expasy.mzjava.proteomics.mol.AminoAcid;
import org.expasy.mzjava.proteomics.mol.modification.ModAttachment;
import org.expasy.mzjava.proteomics.ms.ident.ModificationMatch;
import org.expasy.mzjava.proteomics.ms.ident.PeptideMatch;
import org.expasy.mzjava.proteomics.ms.ident.PeptideProteinMatch;
import org.expasy.mzjava.proteomics.ms.ident.SpectrumIdentifier;

import javax.xml.bind.JAXBContext;
import javax.xml.bind.JAXBElement;
import javax.xml.bind.JAXBException;
import javax.xml.bind.Unmarshaller;
import javax.xml.stream.XMLInputFactory;
import javax.xml.stream.XMLStreamException;
import javax.xml.stream.XMLStreamReader;
import javax.xml.stream.util.StreamReaderDelegate;
import java.io.*;
import java.math.BigInteger;

import static org.expasy.mzjava.proteomics.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery;
import static org.expasy.mzjava.proteomics.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit;
import static org.expasy.mzjava.proteomics.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.*;
import static org.expasy.mzjava.proteomics.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass;

/**
 * @author Oliver Horlacher
 * @version sqrt -1
 */
public class PepXmlReader2 implements PsmReader {

    @Override
    public void parse(File file, PSMReaderCallback callback) {

        try {

            parse(new NamespaceRewriteDelegate(XMLInputFactory.newFactory().createXMLStreamReader(new FileInputStream(file), "UTF-8")), Optional.of(file.getName()), callback);
        } catch (XMLStreamException | JAXBException | FileNotFoundException e) {
            throw new IllegalStateException(e);
        }
    }

    @Override
    public void parse(InputStream inputStream, PSMReaderCallback callback) {

        try {

            parse(new NamespaceRewriteDelegate(XMLInputFactory.newFactory().createXMLStreamReader(inputStream, "UTF-8")), Optional.<String>absent(), callback);
        } catch (XMLStreamException | JAXBException e) {
            throw new IllegalStateException(e);
        }
    }

    @Override
    public void parse(Reader reader, PSMReaderCallback callback) {

        try {

            parse(new NamespaceRewriteDelegate(XMLInputFactory.newFactory().createXMLStreamReader(reader)), Optional.<String>absent(), callback);
        } catch (XMLStreamException | JAXBException e) {
            throw new IllegalStateException(e);
        }
    }

    private void parse(XMLStreamReader xsr, Optional<String> xmlFileName, PSMReaderCallback callback) throws XMLStreamException, JAXBException {

        JAXBContext jc = JAXBContext.newInstance(SpectrumQuery.class);
        Unmarshaller unmarshaller = jc.createUnmarshaller();

        do {

            xsr.next();
            if (xsr.isStartElement() && "spectrum_query".equals(xsr.getLocalName())) {

                JAXBElement<SpectrumQuery> jb = unmarshaller.unmarshal(xsr, SpectrumQuery.class);

                SpectrumQuery query = jb.getValue();

                SpectrumIdentifier identifier = new SpectrumIdentifier();
                identifier.setSpectrum(query.getSpectrum());
                int startScan = (int) query.getStartScan();
                int endScan = (int) query.getEndScan();
                if (startScan >= endScan) identifier.addScanNumber(new ScanNumberDiscrete(startScan));
                else identifier.addScanNumber(new ScanNumberInterval(startScan, endScan));

                identifier.setPrecursorNeutralMass(query.getPrecursorNeutralMass());
                identifier.setAssumedCharge(intValue(query.getAssumedCharge()));
                identifier.setIndex((int) query.getIndex());
                if (query.getPrecursorIntensity() != null)
                    identifier.setPrecursorIntensity(query.getPrecursorIntensity());
                if (xmlFileName.isPresent()) identifier.setName(xmlFileName.get()); //review why was this changed to : identifier.setName(projectName);

                for (SpectrumQuery.SearchResult result : query.getSearchResult()) {

                    for (SearchHit searchHit : result.getSearchHit()) {

                        processSearchHit(callback, identifier, searchHit);
                    }
                }
            }

            if(xsr.isEndElement() && "msms_pipeline_analysis".equals(xsr.getLocalName()))
                break;
        } while (xsr.hasNext());
        xsr.close();
    }

    private void processSearchHit(PSMReaderCallback callback, SpectrumIdentifier identifier, SearchHit searchHit) {

        String peptideSequence = searchHit.getPeptide();

        PeptideMatch peptideMatch = new PeptideMatch(peptideSequence);
        peptideMatch.setRank((int) searchHit.getHitRank());
        peptideMatch.setNumMatchedIons(intValue(searchHit.getNumMatchedIons()));
        peptideMatch.setTotalNumIons(intValue(searchHit.getTotNumIons()));
        peptideMatch.setMassDiff(parseDouble(searchHit.getMassdiff()));
        peptideMatch.setNumMissedCleavages(intValue(searchHit.getNumMissedCleavages()));
        peptideMatch.setRejected(parseBoolean(searchHit.getIsRejected()));
        peptideMatch.addProteinMatch(newProteinMatch(searchHit));
        for (AlternativeProtein protein : searchHit.getAlternativeProtein()) {

            peptideMatch.addProteinMatch(newProteinMatch(protein));
        }

        ModificationInfo modInfo = searchHit.getModificationInfo();
        if (modInfo != null) copyModInfo(peptideMatch, modInfo);

        for (NameValueType searchScore : searchHit.getSearchScore()) {

            final String name = searchScore.getName();
            final double value = parseDouble(searchScore.getValueAttribute());
            peptideMatch.addScore(name, value);
        }

        readAnalysisResult(searchHit, peptideMatch);
        callback.resultRead(identifier, peptideMatch);
    }

    private void readAnalysisResult(SearchHit searchHit, PeptideMatch searchResult) {

        for (AnalysisResult analysisResult : searchHit.getAnalysisResult()) {

            Object any = analysisResult.getAny();
            if (any instanceof PeptideprophetResult) {

                PeptideprophetResult peptideprophetResult = (PeptideprophetResult) any;
                searchResult.addScore("peptideprophet", peptideprophetResult.getProbability());
            }
        }
    }

    private PeptideProteinMatch newProteinMatch(AlternativeProtein protein) {

        return new PeptideProteinMatch(protein.getProtein(), Optional.<String>absent(), Optional.fromNullable(protein.getPeptidePrevAa()), Optional.fromNullable(protein.getPeptideNextAa()));
    }

    private PeptideProteinMatch newProteinMatch(SearchHit searchHit) {

        return new PeptideProteinMatch(searchHit.getProtein(), Optional.<String>absent(), Optional.fromNullable(searchHit.getPeptidePrevAa()), Optional.fromNullable(searchHit.getPeptideNextAa()));
    }

    private void copyModInfo(PeptideMatch peptideMatch, ModificationInfo modInfo) {

        if (modInfo.getModAminoacidMass() != null) {
            for (ModAminoacidMass modAaMass : modInfo.getModAminoacidMass()) {

                int modPos = modAaMass.getPosition().intValue() - 1;
                String peptide = peptideMatch.toSymbolString();
                double aaMass = AminoAcid.valueOf(peptide.charAt(modPos)).getMassOfMonomer();

                peptideMatch.addModificationMatch(modPos, new ModificationMatch(modAaMass.getMass() - aaMass));
            }
        }
        if (modInfo.getModNtermMass() != null) {

            double nTermMass = PeriodicTable.H_MASS;
            peptideMatch.addModificationMatch(ModAttachment.N_TERM, new ModificationMatch(modInfo.getModNtermMass() - nTermMass));
        }
        if (modInfo.getModCtermMass() != null) {

            double cTermMass = PeriodicTable.H_MASS * 2 + PeriodicTable.O_MASS;
            peptideMatch.addModificationMatch(ModAttachment.C_TERM, new ModificationMatch(modInfo.getModCtermMass() - cTermMass));
        }
    }

    private int intValue(BigInteger integer) {

        return integer == null ? 0 : integer.intValue();
    }

    private double parseDouble(String number) {

        if (number.startsWith("+-")) number = number.substring(2);

        return Double.parseDouble(number);
    }

    private boolean parseBoolean(BigInteger value) {

        return value != null && value.intValue() == 1;
    }

    private static class NamespaceRewriteDelegate extends StreamReaderDelegate {

        public NamespaceRewriteDelegate(XMLStreamReader reader) {
            super(reader);
        }

        @Override
        public String getNamespaceURI() {

            return "http://regis-web.systemsbiology.net/pepXML";
        }
    }
}
