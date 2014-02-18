package org.expasy.jpl.io.ms.ident;

import com.google.common.base.Optional;
import com.google.common.base.Preconditions;
import com.google.common.collect.Lists;
import com.google.common.collect.Maps;
import com.google.common.io.Files;
import gnu.trove.map.TObjectDoubleMap;
import org.apache.commons.logging.Log;
import org.apache.commons.logging.LogFactory;
import org.expasy.jpl.commons.collection.symbol.seq.SymbolSequence;
import org.expasy.jpl.commons.utils.NumberFormatFactory;
import org.expasy.jpl.core.mol.AminoAcid;
import org.expasy.jpl.core.mol.modification.ModAttachment;
import org.expasy.jpl.core.ms.ident.ModificationMatch;
import org.expasy.jpl.core.ms.ident.PeptideMatch;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.ScanNumber;
import org.expasy.jpl.core.ms.spectrum.ScanNumberDiscrete;
import org.expasy.jpl.core.ms.spectrum.ScanNumberInterval;
import org.expasy.jpl.io.ms.ident.pepxml.AminoacidModificationHashable;
import org.expasy.jpl.io.ms.ident.pepxml.ModificationMap;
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
import java.util.*;

import static com.google.common.base.Preconditions.checkNotNull;

/**
 * @author fnikitin
 * Date: 1/8/14
 */
public class PepXmlWriter {

    private static final Log LOG = LogFactory.getLog(PepXmlWriter.class);

    private Marshaller marshaller;
    private Map<URI, MsmsPipelineAnalysis.MsmsRunSummary> msmsRunSummaryMap;
    private MsmsPipelineAnalysis.MsmsRunSummary referenceMsmsRunSummary;
    private MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme defaultEnzyme;
    private final EngineType engineType;

    private final Map<URI, ModificationMap> modificationMapMap = Maps.newHashMap();

    public enum ConsistencyCheck {

        MSN_SPECTRUM_SCAN
    }

    private final Set<ConsistencyCheck> consistencyChecks = EnumSet.allOf(ConsistencyCheck.class);

    public PepXmlWriter(EngineType engineType) {

        noMetadataInit();

        Preconditions.checkNotNull(engineType);
        this.engineType = engineType;
    }

    public PepXmlWriter(PepXmlMetadata metadata) {

        metadataInit(metadata);

        this.engineType = metadata.getEngineType();
    }

    /**
     * Create an instance of PepXmlWriter that strictly checks for inconsistencies
     *
     * @param engineType  the engine type was used for MS identification
     * @return PepXmlWriter object
     */
    public static PepXmlWriter newStrictWriter(EngineType engineType) {

        return new PepXmlWriter(engineType);
    }

    /**
     * Create an instance of PepXmlWriter that strictly checks for inconsistencies
     *
     * @param metadata the pepxml metadata
     * @return PepXmlWriter object
     */
    public static PepXmlWriter newStrictWriter(PepXmlMetadata metadata) {

        return new PepXmlWriter(metadata);
    }

    /**
     * Create an instance of PepXmlWriter that does not check for inconsistencies
     *
     * @param engineType  the engine type was used for MS identification
     * @return PepXmlWriter object
     */
    public static PepXmlWriter newTolerantWriter(EngineType engineType) {

        PepXmlWriter writer = new PepXmlWriter(engineType);

        writer.removeConsistencyChecks(EnumSet.allOf(ConsistencyCheck.class));

        return writer;
    }

    /**
     * Create an instance of PepXmlWriter that does not check for inconsistencies
     *
     * @param metadata the pepxml metadata
     * @return PepXmlWriter object
     */
    public static PepXmlWriter newTolerantWriter(PepXmlMetadata metadata) {

        PepXmlWriter writer = new PepXmlWriter(metadata);

        writer.removeConsistencyChecks(EnumSet.allOf(ConsistencyCheck.class));

        return writer;
    }

    public void removeConsistencyChecks(Set<ConsistencyCheck> ccs) {

        checkNotNull(ccs);
        consistencyChecks.removeAll(ccs);
    }

    public void addConsistencyChecks(Set<ConsistencyCheck> ccs) {

        checkNotNull(ccs);
        consistencyChecks.addAll(ccs);
    }

    private void initMarshaller(OutputStream os) throws JAXBException {

        Preconditions.checkNotNull(os);

        JAXBContext jc = JAXBContext.newInstance(MsmsPipelineAnalysis.class.getPackage().getName());

        marshaller = jc.createMarshaller();
        marshaller.setProperty(Marshaller.JAXB_FORMATTED_OUTPUT, true);
        marshaller.setProperty(Marshaller.JAXB_ENCODING, "UTF-8");
    }

    private void metadataInit(PepXmlMetadata metadata) {

        Preconditions.checkNotNull(metadata);

        msmsRunSummaryMap = metadata.getMsmsRunSummaryMap();

        ModificationMap.loadModifs(msmsRunSummaryMap.values(), modificationMapMap);

        Iterator<MsmsPipelineAnalysis.MsmsRunSummary> iter = msmsRunSummaryMap.values().iterator();

        if (!iter.hasNext())
            throw new IllegalStateException("missing msms_run_summary");

        referenceMsmsRunSummary = iter.next();
    }

    private void noMetadataInit() {

        msmsRunSummaryMap = Maps.newHashMap();

        defaultEnzyme = new PepXmlMetadata.Builder.MsMsRunSummaryBuilder.SampleEnzymeBuilder("trypsin", null)
                .specificity("C", "KR").noCut("P").buildEnzymeCopy();
    }

    protected MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery toSpectrumQuery(MsnSpectrum spectrum) {

        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery sq = new MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery();

        if (spectrum.getScanNumbers().isEmpty()) {

            String message = "spectrum "+spectrum.getSpectrumSource().getRawPath()+"."+spectrum.getSpectrumIndex()+" has no scan number";

            if (!consistencyChecks.contains(ConsistencyCheck.MSN_SPECTRUM_SCAN)) {

                sq.setStartScan(spectrum.getSpectrumIndex());
                sq.setEndScan(spectrum.getSpectrumIndex());

                LOG.info("Warning: "+message+" - start_scan and end_scan assigned with spectrum index");
            } else {

                throw new IllegalStateException(message);
            }
        }
        else {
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

        sq.setSpectrum(buildSpectrumQuerySpectrumAttribute(spectrum));
        sq.setPrecursorNeutralMass((float) spectrum.getPrecursor().getM());
        sq.setAssumedCharge(BigInteger.valueOf(spectrum.getPrecursor().getCharge()));
        sq.setIndex(spectrum.getSpectrumIndex());

        return sq;
    }

    protected String buildSpectrumQuerySpectrumAttribute(MsnSpectrum spectrum) {

        StringBuilder sb = new StringBuilder();

        File source = new File(spectrum.getSpectrumSource());

        sb.append(Files.getNameWithoutExtension(source.getName()));
        sb.append(".");
        if (spectrum.getScanNumbers().isEmpty()) {

            sb.append(spectrum.getSpectrumIndex());
            sb.append(".");
            sb.append(spectrum.getSpectrumIndex());

        } else {

            sb.append(spectrum.getScanNumbers().getFirst().getValue());
            sb.append(".");
            sb.append(spectrum.getScanNumbers().getLast().getValue());
        }
        sb.append(".");
        sb.append(spectrum.getPrecursor().getCharge());

        return sb.toString();
    }

    protected MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit toSearchHit(PeptideMatch peptideMatch) {

        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit searchHit =
                new MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit();

        searchHit.setPeptide(toPeptide(peptideMatch));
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

    protected List<MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass> fetchModAminoacidMassList(PeptideMatch peptideMatch) {

        List<MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass> aminoacidModifications =
                Lists.newArrayList();

        for (int i=0 ; i<peptideMatch.size() ; i++) {

            List<ModificationMatch> internalModMatchs = peptideMatch.getModifications(i, ModAttachment.sideChainSet);

            AminoAcid aa = peptideMatch.getSymbolAt(i);

            for (ModificationMatch internalModMatch : internalModMatchs) {

                float totalMass = (float) (aa.getMassOfMonomer() + internalModMatch.getMassShift());

                aminoacidModifications.add(toModAaMass(totalMass, i));
            }
        }

        return aminoacidModifications;
    }

    protected double fetchModNtermMass(PeptideMatch peptideMatch) {

        double mass = 0;

        for (ModificationMatch ntermMod : peptideMatch.getModifications(ModAttachment.nTermSet)) {

            mass += ntermMod.getMassShift();
        }

        return mass;
    }

    protected double fetchModCtermMass(PeptideMatch peptideMatch) {

        double mass = 0;

        for (ModificationMatch ctermMod : peptideMatch.getModifications(ModAttachment.cTermSet)) {

            mass += ctermMod.getMassShift();
        }

        return mass;
    }

    protected MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass toModAaMass(float totalMass, int index) {

        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass modAminoacidMass =
                 new MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass();

        // total mass
        modAminoacidMass.setMass(totalMass);
        modAminoacidMass.setPosition(BigInteger.valueOf(index + 1));

        return modAminoacidMass;
    }

    protected MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.AminoacidModification toAminoacidModification(AminoAcid aa, MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass modAminoacidMass) {

        MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.AminoacidModification aminoacidModification =
                new MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.AminoacidModification();

        float massShift = (float) (modAminoacidMass.getMass() - aa.getMassOfMonomer());

        aminoacidModification.setAminoacid(aa.getSymbol());
        aminoacidModification.setMassdiff(NumberFormatFactory.valueOf(4).format(massShift));
        aminoacidModification.setMass((float) modAminoacidMass.getMass());
        // set a default value to this required attribute
        aminoacidModification.setVariable("N");

        return aminoacidModification;
    }

    protected MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.TerminalModification toTerminalModification(float terminalMass, AminoAcid aa, boolean isNTerm) {

        MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.TerminalModification terminalModification =
                new MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.TerminalModification();

        float massShift = (float) (terminalMass - aa.getMassOfMonomer());

        if (isNTerm)
            terminalModification.setTerminus("n");
        else
            terminalModification.setTerminus("c");
        terminalModification.setMassdiff(NumberFormatFactory.valueOf(4).format(massShift));
        terminalModification.setMass(terminalMass);
        // set a default value to this required attribute
        terminalModification.setVariable("N");

        return terminalModification;
    }

    private static String toPeptide(SymbolSequence<AminoAcid> aas) {

        StringBuilder sb = new StringBuilder();

        for (int i=0 ; i<aas.size() ; i++) {

            sb.append(aas.getSymbolAt(i).getSymbol());
        }

        return sb.toString();
    }

    private MsmsPipelineAnalysis.MsmsRunSummary getMsmsRunSummary(URI source) {

        if (!msmsRunSummaryMap.containsKey(source)) {

            // create a new msms_run_summary
            MsmsPipelineAnalysis.MsmsRunSummary msmsRunSummary = PepXmlMetadata.Builder.MsMsRunSummaryBuilder.newMsmsRunSummary(new File(source));

            // set the sample_enzyme
            if (referenceMsmsRunSummary != null)
                msmsRunSummary.setSampleEnzyme(PepXmlMetadata.Builder.MsMsRunSummaryBuilder.SampleEnzymeBuilder.copy(referenceMsmsRunSummary.getSampleEnzyme()));
            else
                msmsRunSummary.setSampleEnzyme(defaultEnzyme);

            MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary searchSummary;

            if (referenceMsmsRunSummary != null) {
                searchSummary = PepXmlMetadata.Builder.MsMsRunSummaryBuilder.SampleEnzymeBuilder.SearchSummaryBuilder.copy(referenceMsmsRunSummary.getSearchSummary().get(0));
                searchSummary.setBaseName(msmsRunSummary.getBaseName());
            }else {
                searchSummary = PepXmlMetadata.Builder.MsMsRunSummaryBuilder.SampleEnzymeBuilder.SearchSummaryBuilder.newMsmsRunSummary(engineType, msmsRunSummary.getBaseName());
            }

            msmsRunSummary.getSearchSummary().add(searchSummary);

            msmsRunSummaryMap.put(source, msmsRunSummary);
        }

        return msmsRunSummaryMap.get(source);
    }

    public void add(MsnSpectrum spectrum, List<PeptideMatch> peptideMatchList) {

        Preconditions.checkNotNull(spectrum);
        Preconditions.checkNotNull(peptideMatchList);
        Preconditions.checkArgument(peptideMatchList.size() > 0);

        // get the correct msms_run_summary
        MsmsPipelineAnalysis.MsmsRunSummary msmsRunSummary = getMsmsRunSummary(spectrum.getSpectrumSource());

        // new spectrum_query
        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery spectrumQuery = toSpectrumQuery(spectrum);

        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult searchResult =
                new MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult();

        spectrumQuery.getSearchResult().add(searchResult);

        for (PeptideMatch match : peptideMatchList) {

            MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit searchHit =
                    toSearchHit(match);

            searchResult.getSearchHit().add(searchHit);

            // update modif map
            updateAminoacidModificationMap(spectrum.getSpectrumSource(), searchHit);
        }

        msmsRunSummary.getSpectrumQuery().add(spectrumQuery);
    }

    private void updateAminoacidModificationMap(URI source, MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit searchHit) {

        if (!modificationMapMap.containsKey(source))
            modificationMapMap.put(source, new ModificationMap());

        ModificationMap modificationMap = modificationMapMap.get(source);

        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo modInfo =
                searchHit.getModificationInfo();

        String peptide = searchHit.getPeptide();

        if (modInfo != null) {

            for (MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass maam : modInfo.getModAminoacidMass()) {

                modificationMap.add(toAminoacidModification(AminoAcid.valueOf(peptide.charAt(maam.getPosition().intValue()-1)), maam));
            }

            if (modInfo.getModNtermMass() != null)
                modificationMap.setTerminal(toTerminalModification(modInfo.getModNtermMass().floatValue(), AminoAcid.valueOf(peptide.charAt(0)), true));

            if (modInfo.getModCtermMass() != null)
                modificationMap.setTerminal(toTerminalModification(modInfo.getModCtermMass().floatValue(), AminoAcid.valueOf(peptide.charAt(peptide.length()-1)), false));
        }
    }

    public void add(MsnSpectrum spectrum, PeptideMatch... peptideMatch) {

        Preconditions.checkNotNull(peptideMatch);

        add(spectrum, Lists.newArrayList(peptideMatch));
    }

    public void write(OutputStream os, URI pepXmlURI) throws IOException {

        try {
            initMarshaller(os);
        } catch (JAXBException e) {

            throw new IOException(e);
        }

        MsmsPipelineAnalysis mpa = PepXmlMetadata.Builder.newMsmsPipelineAnalysis(pepXmlURI);

        update(mpa);

        try {

            marshaller.marshal(mpa, os);
        } catch (JAXBException e) {

            throw new IOException(e);
        }
    }

    public void write(File pepXmlFile) throws IOException {

        write(new FileOutputStream(pepXmlFile), pepXmlFile.toURI());
    }

    private void update(MsmsPipelineAnalysis mpa) {

        for (URI source : msmsRunSummaryMap.keySet()) {

            MsmsPipelineAnalysis.MsmsRunSummary msmsRunSummary = msmsRunSummaryMap.get(source);

            MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary searchSummary = msmsRunSummary.getSearchSummary().get(0);

            searchSummary.getAminoacidModification().clear();
            searchSummary.getTerminalModification().clear();

            ModificationMap modificationMap = modificationMapMap.get(source);

            Map<AminoAcid, Set<AminoacidModificationHashable>> map = modificationMap.getAminoacidModificationMap();

            for (Set<AminoacidModificationHashable> set : map.values()) {

                for (AminoacidModificationHashable aamh : set) {

                    searchSummary.getAminoacidModification().add(aamh);
                }
            }

            Optional<MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.TerminalModification> ntermMod = modificationMap.getNterminalModification();

            if (ntermMod.isPresent())
                searchSummary.getTerminalModification().add(ntermMod.get());

            Optional<MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.TerminalModification> ctermMod = modificationMap.getCterminalModification();

            if (ctermMod.isPresent())
                searchSummary.getTerminalModification().add(ctermMod.get());
        }

        mpa.getMsmsRunSummary().addAll(msmsRunSummaryMap.values());
    }
}
