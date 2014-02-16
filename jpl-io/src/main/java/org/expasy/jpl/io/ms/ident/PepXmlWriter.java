package org.expasy.jpl.io.ms.ident;

import com.google.common.base.Preconditions;
import com.google.common.collect.ArrayListMultimap;
import com.google.common.collect.Lists;
import com.google.common.collect.Multimap;
import com.google.common.io.Files;
import gnu.trove.map.TObjectDoubleMap;
import org.expasy.jpl.core.mol.AminoAcid;
import org.expasy.jpl.core.mol.modification.ModAttachment;
import org.expasy.jpl.core.mol.modification.Modification;
import org.expasy.jpl.core.ms.ident.ModificationMatch;
import org.expasy.jpl.core.ms.ident.PeptideMatch;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.ScanNumber;
import org.expasy.jpl.core.ms.spectrum.ScanNumberDiscrete;
import org.expasy.jpl.core.ms.spectrum.ScanNumberInterval;
import org.expasy.jpl.io.ms.ident.pepxml.PepXmlMetadata;
import org.expasy.jpl.io.ms.ident.pepxml.v117.EngineType;
import org.expasy.jpl.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis;
import org.expasy.jpl.io.ms.ident.pepxml.v117.NameValueType;

import javax.xml.bind.JAXBContext;
import javax.xml.bind.JAXBException;
import javax.xml.bind.Marshaller;
import java.io.File;
import java.io.FileOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.math.BigInteger;
import java.net.URI;
import java.util.List;
import java.util.Map;

/**
 * @author fnikitin
 * Date: 1/8/14
 */
public class PepXmlWriter {

    private Marshaller marshaller;
    private Map<URI, MsmsPipelineAnalysis.MsmsRunSummary> msmsRunSummaryMap;

    private OutputStream os;
    private MsmsPipelineAnalysis mpa;

    private Multimap<AminoAcid, MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.AminoacidModification> internalModifs;
    private List<MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.TerminalModification> terminalModifs;

    public PepXmlWriter(File pepxmlFile, File msFile) throws IOException {

        PepXmlMetadata metadata = new PepXmlMetadata.Builder().pepXmlFile(pepxmlFile)
                .msmsRunSummary(msFile)
                .sampleEnzyme("trypsin").searchSummary(EngineType.X_TANDEM)
                .build();

        init(new FileOutputStream(pepxmlFile), metadata);
    }

    public PepXmlWriter(OutputStream os, PepXmlMetadata metadata) throws IOException {

        init(os, metadata);
    }

    // Writing one element <msms_run_summary> into MsmsPipelineAnalysis
    private void init(OutputStream os, PepXmlMetadata metadata) throws IOException {

        Preconditions.checkNotNull(os);
        Preconditions.checkNotNull(metadata);

        this.os = os;

        internalModifs = ArrayListMultimap.create();

        try {
            JAXBContext jc = JAXBContext.newInstance(MsmsPipelineAnalysis.class.getPackage().getName());

            marshaller = jc.createMarshaller();
            marshaller.setProperty(Marshaller.JAXB_FORMATTED_OUTPUT, true);
            marshaller.setProperty(Marshaller.JAXB_ENCODING, "UTF-8");

            mpa = metadata.getPipelineAnalysis();
            msmsRunSummaryMap = metadata.getMsmsRunSummaryMap();

            mpa.getMsmsRunSummary().addAll(msmsRunSummaryMap.values());
        } catch (JAXBException e) {

            throw new IOException(e);
        }
    }

    private static String buildSpectrumQuerySpectrumAttribute(MsnSpectrum spectrum) {

        StringBuilder sb = new StringBuilder();

        File source = new File(spectrum.getSpectrumSource());

        sb.append(Files.getNameWithoutExtension(source.getName()));
        sb.append(".");
        sb.append(spectrum.getScanNumbers().getFirst().getValue());
        sb.append(".");
        sb.append(spectrum.getScanNumbers().getLast().getValue());
        sb.append(".");
        sb.append(spectrum.getPrecursor().getCharge());

        return sb.toString();
    }

    static MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery toSpectrumQuery(MsnSpectrum spectrum) {

        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery sq = new MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery();

        // fetch scan number
        if (spectrum.getScanNumbers().size()>0) {
            ScanNumber scanNumber = spectrum.getScanNumbers().getFirst();

            if (scanNumber instanceof ScanNumberDiscrete) {

                sq.setStartScan(scanNumber.getValue());
                sq.setEndScan(scanNumber.getValue());
            } else {

                ScanNumberInterval sni = (ScanNumberInterval) scanNumber;

                sq.setStartScan(sni.getMinScanNumber());
                sq.setEndScan(sni.getMaxScanNumber());
            }
        }
        // no scan number
        else {
            // review: throw an exception or set index as scan number ??
            //sq.setStartScan(spectrum.getSpectrumIndex());
            //sq.setEndScan(spectrum.getSpectrumIndex());

            throw new IllegalStateException("spectrum "+spectrum.getSpectrumIndex()+" misses scan number");
        }

        sq.setSpectrum(buildSpectrumQuerySpectrumAttribute(spectrum));
        sq.setPrecursorNeutralMass((float) spectrum.getPrecursor().getM());
        sq.setAssumedCharge(BigInteger.valueOf(spectrum.getPrecursor().getCharge()));
        sq.setIndex(spectrum.getSpectrumIndex());

        return sq;
    }

    static MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit toSearchHit(PeptideMatch peptideMatch) {

        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit searchHit =
                new MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit();

        searchHit.setPeptide(toPeptide(peptideMatch.getSequence()));
        searchHit.setHitRank(peptideMatch.getRank());
        searchHit.setNumMatchedIons(BigInteger.valueOf(peptideMatch.getNumMatchedIons()));
        searchHit.setTotNumIons(BigInteger.valueOf(peptideMatch.getTotalNumIons()));
        searchHit.setMassdiff(String.valueOf(peptideMatch.getMassDiff()));
        searchHit.setNumMissedCleavages(BigInteger.valueOf(peptideMatch.getNumMissedCleavages()));
        searchHit.setIsRejected( (peptideMatch.isRejected()) ? BigInteger.ONE : BigInteger.ZERO);

        List<String> proteins = peptideMatch.getProteinACs();
        if (proteins.size()==0)
            throw new IllegalStateException("no protein matched");

        searchHit.setProtein(proteins.get(0));

        if (proteins.size()>1) {

            for (int i=1 ; i<proteins.size() ; i++) {

               MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.AlternativeProtein alternativeProtein =
                       new MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.AlternativeProtein();
               alternativeProtein.setProtein(proteins.get(i));

               searchHit.getAlternativeProtein().add(alternativeProtein);
            }
        }
        searchHit.setNumTotProteins(proteins.size());

        if (peptideMatch.isProteinNterm())
            searchHit.setPeptidePrevAa("-");

        if (peptideMatch.isProteinCterm())
            searchHit.setPeptideNextAa("-");

        // handle modifications
        if (peptideMatch.getModificationCount()>0) {

            MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo modificationInfo =
                    new MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo();


            modificationInfo.getModAminoacidMass().addAll(fetchModAminoacidMassList(peptideMatch));

            if (peptideMatch.getModifications(ModAttachment.nTermSet).size()>0)
                modificationInfo.setModNtermMass(fetchModNtermMass(peptideMatch));

            if (peptideMatch.getModifications(ModAttachment.cTermSet).size()>0)
                modificationInfo.setModCtermMass(fetchModCtermMass(peptideMatch));

            searchHit.setModificationInfo(modificationInfo);
        }

        TObjectDoubleMap<String> scoreMap = peptideMatch.getScoreMap();

        for (String name : scoreMap.keySet()) {

            NameValueType score = new NameValueType();

            score.setName(name);
            score.setValueAttribute(String.valueOf(scoreMap.get(name)));

            searchHit.getSearchScore().add(score);
        }

        return searchHit;
    }

    static List<MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass> fetchModAminoacidMassList(PeptideMatch peptideMatch) {

        List<MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass> aminoacidModifications =
                Lists.newArrayList();

        for (int i=0 ; i<peptideMatch.getSequence().size() ; i++) {

            List<ModificationMatch> internalModMatchs = peptideMatch.getModifications(i, ModAttachment.sideChainSet);

            AminoAcid aa = peptideMatch.getSymbolAt(i);

            for (ModificationMatch internalModMatch : internalModMatchs) {

                // add this modification into searchSummary if not existing
                MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.AminoacidModification aminoacidModification =
                        toAminoacidModification(aa, internalModMatch);

                aminoacidModifications.add(toModAaMass(aminoacidModification.getMass(), i));

                //internalModifs.put(aa, aminoacidModification);
            }
        }

        return aminoacidModifications;
    }

    static double fetchModNtermMass(PeptideMatch peptideMatch) {

        double mass = 0;

        for (ModificationMatch ntermMod : peptideMatch.getModifications(ModAttachment.nTermSet)) {

            mass += ntermMod.getMassShift();
        }

        return mass;
    }

    static double fetchModCtermMass(PeptideMatch peptideMatch) {

        double mass = 0;

        for (ModificationMatch ctermMod : peptideMatch.getModifications(ModAttachment.cTermSet)) {

            mass += ctermMod.getMassShift();
        }

        return mass;
    }

    static MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass toModAaMass(float totalMass, int index) {

        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass modAminoacidMass =
                 new MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass();

        // total mass
        modAminoacidMass.setMass(totalMass);
        modAminoacidMass.setPosition(BigInteger.valueOf(index + 1));

        return modAminoacidMass;
    }

    static MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.AminoacidModification toAminoacidModification(AminoAcid aa, ModificationMatch modificationMatch) {

        MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.AminoacidModification aminoacidModification =
                new MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.AminoacidModification();

        float totalMass = (float) (aa.getMassOfMonomer() + modificationMatch.getMassShift());

        aminoacidModification.setAminoacid(aa.getSymbol());
        aminoacidModification.setMassdiff(String.valueOf(modificationMatch.getMassShift()));
        aminoacidModification.setMass(totalMass);
        // set a default value to this required attribute
        aminoacidModification.setVariable("N");

        return aminoacidModification;
    }

    private void updateTerminalModifs(PeptideMatch peptideMatch) {


        List<ModificationMatch> nTermModMatchs = peptideMatch.getModifications(ModAttachment.nTermSet);

        for (ModificationMatch modMatch : nTermModMatchs) {

            MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo modInfo =
                    new MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo();

            double shift = modMatch.getMassShift();
            List<Modification> mods = modMatch.getModifications();



            //modInfo.setModNtermMass(totalMass);
        }
    }

    /*private List<MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.TerminalModification> fetchTerminalModifs(int searchId) {

        searchId--;

        Preconditions.checkElementIndex(searchId, msmsRunSummary.getSearchSummary().size());

        return msmsRunSummary.getSearchSummary().get(searchId).getTerminalModification();
    }

    private List<MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.AminoacidModification> fetchInternalModifs(int searchId) {

        searchId--;

        Preconditions.checkElementIndex(searchId, msmsRunSummary.getSearchSummary().size());

        return msmsRunSummary.getSearchSummary().get(searchId).getAminoacidModification();
    } */

    private static String toPeptide(List<AminoAcid> aas) {

        StringBuilder sb = new StringBuilder();

        for (AminoAcid aa : aas) {

            sb.append(aa.getSymbol());
        }

        return sb.toString();
    }

    private MsmsPipelineAnalysis.MsmsRunSummary getMsmsRunSummary(URI source) {

        if (!msmsRunSummaryMap.containsKey(source)) {

            // create a new one from the existing one
            // duplicate
            // sample_enzyme
            //msmsRunSummaryMap.put(source, );
            throw new IllegalStateException(source +" msmsRunSummary not found");
        }

        return msmsRunSummaryMap.get(source);
    }

    public void add(MsnSpectrum spectrum, List<PeptideMatch> peptideMatchList) {

        Preconditions.checkNotNull(spectrum);
        Preconditions.checkNotNull(peptideMatchList);
        Preconditions.checkArgument(peptideMatchList.size()>0);

        // get the correct msms_run_summary
        MsmsPipelineAnalysis.MsmsRunSummary msmsRunSummary =
                getMsmsRunSummary(spectrum.getSpectrumSource());

        // new spectrum_query
        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery spectrumQuery = toSpectrumQuery(spectrum);

        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult searchResult =
                new MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult();

        spectrumQuery.getSearchResult().add(searchResult);

        for (PeptideMatch match : peptideMatchList) {

            MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit searchHit =
                    toSearchHit(match);

            searchResult.getSearchHit().add(searchHit);
        }

        msmsRunSummary.getSpectrumQuery().add(spectrumQuery);
    }

    public void add(MsnSpectrum spectrum, PeptideMatch... peptideMatch) {

        Preconditions.checkNotNull(peptideMatch);

        add(spectrum, Lists.newArrayList(peptideMatch));
    }

    public void write() throws IOException {

        try {
            marshaller.marshal(mpa, os);
        } catch (JAXBException e) {

            throw new IOException(e);
        }
    }
}
