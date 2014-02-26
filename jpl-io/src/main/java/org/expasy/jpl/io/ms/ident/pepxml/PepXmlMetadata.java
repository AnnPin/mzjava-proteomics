package org.expasy.jpl.io.ms.ident.pepxml;

import com.google.common.base.Preconditions;
import com.google.common.collect.Lists;
import com.google.common.io.Files;
import org.expasy.jpl.core.ms.ident.PeptideMatch;
import org.expasy.jpl.io.ms.ident.pepxml.v117.EngineType;
import org.expasy.jpl.io.ms.ident.pepxml.v117.MassType;
import org.expasy.jpl.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis;
import org.expasy.jpl.io.ms.ident.pepxml.v117.NameValueType;

import javax.xml.datatype.DatatypeConfigurationException;
import javax.xml.datatype.DatatypeFactory;
import javax.xml.datatype.XMLGregorianCalendar;
import java.io.File;
import java.math.BigInteger;
import java.net.URI;
import java.util.Comparator;
import java.util.Date;
import java.util.GregorianCalendar;
import java.util.List;

/**
 * This FluentInterface guides the user as wizard menu to build PepXmlMetadata
 * that PepXMLWriter needs.
 *
 * @author fnikitin
 * Date: 1/14/14
 */
public class PepXmlMetadata {

    private final EngineType engineType;
    private final MsmsPipelineAnalysis.MsmsRunSummary msmsRunSummary;
    private final List<NameValueType> params;
    private final MassType fragMassType;
    private final MassType precMassType;
    private final File sequenceDbFile;
    private final MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.EnzymaticSearchConstraint enzymaticSearchConstraint;
    private final Comparator<PeptideMatch> comparator;
    private final int searchHitRank;

    private PepXmlMetadata(Builder builder) {

        msmsRunSummary = builder.msmsRunSummary;
        msmsRunSummary.setSampleEnzyme(builder.enzyme);
        enzymaticSearchConstraint = builder.constraint;
        engineType = builder.engineType;
        fragMassType = builder.fragmentMassType;
        precMassType = builder.precMassType;
        sequenceDbFile = builder.protDbFile;
        params = builder.params;
        comparator = builder.comparator;
        searchHitRank = builder.searchHitRank;
    }

    public interface Build {

        PepXmlMetadata build();
    }

    public static RunSummaryStart create(EngineType engineType) {

        Preconditions.checkNotNull(engineType);

        return new RunBuilder(engineType);
    }

    public interface RunSummaryStart {

        Builder enzyme(MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme enzyme);
    }

    public static class RunBuilder implements RunSummaryStart {

        private final EngineType engineType;

        public RunBuilder(EngineType engineType) {

            Preconditions.checkNotNull(engineType);

            this.engineType = engineType;
        }

        @Override
        public Builder enzyme(MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme enzyme) {

            Preconditions.checkNotNull(enzyme);

            return new Builder(engineType, enzyme);
        }
    }

    public static class Builder implements Build {

        private final MsmsPipelineAnalysis.MsmsRunSummary msmsRunSummary;
        private final EngineType engineType;
        private final MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme enzyme;
        private final List<NameValueType> params;
        private MassType precMassType = MassType.MONOISOTOPIC;
        private MassType fragmentMassType = MassType.MONOISOTOPIC;
        private File protDbFile;
        private MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.EnzymaticSearchConstraint constraint;
        private Comparator<PeptideMatch> comparator = new PeptideMatchComparator();
        private int searchHitRank = 1;

        public Builder(EngineType engineType, MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme enzyme) {

            this.engineType = engineType;
            this.enzyme = enzyme;
            this.msmsRunSummary = new MsmsPipelineAnalysis.MsmsRunSummary();
            this.params = Lists.newArrayList();
        }

        public Builder enzymaticSearchConstraint(int maxNumInternalCleavages, int minNumberTermini) {

            Preconditions.checkArgument(maxNumInternalCleavages>=0);
            Preconditions.checkArgument(minNumberTermini>=0);

            constraint = new MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.EnzymaticSearchConstraint();
            constraint.setEnzyme(enzyme.getName());
            constraint.setMaxNumInternalCleavages(BigInteger.valueOf(maxNumInternalCleavages));
            constraint.setMinNumberTermini(BigInteger.valueOf(minNumberTermini));

            return this;
        }

        public Builder comparator(Comparator<PeptideMatch> comparator) {

            Preconditions.checkNotNull(comparator);

            this.comparator = comparator;

            return this;
        }

        public Builder searchHitRank(int rankCount) {

            Preconditions.checkArgument(rankCount > 0);

            this.searchHitRank = rankCount;

            return this;
        }

        public Builder msManufacturer(String msManufacturer) {

            Preconditions.checkNotNull(msManufacturer);

            msmsRunSummary.setMsManufacturer(msManufacturer);

            return this;
        }

        public Builder msModel(String msModel) {

            Preconditions.checkNotNull(msModel);

            msmsRunSummary.setMsModel(msModel);

            return this;
        }

        public Builder msIonization(String msIonization) {

            Preconditions.checkNotNull(msIonization);

            msmsRunSummary.setMsIonization(msIonization);

            return this;
        }

        public Builder msMassAnalyzer(String msMassAnalyzer) {

            Preconditions.checkNotNull(msMassAnalyzer);

            msmsRunSummary.setMsMassAnalyzer(msMassAnalyzer);

            return this;
        }

        public Builder msDetector(String msDetector) {

            Preconditions.checkNotNull(msDetector);

            msmsRunSummary.setMsDetector(msDetector);

            return this;
        }

        public Builder precMassType(MassType massType) {

            Preconditions.checkNotNull(massType);

            precMassType = massType;

            return this;
        }

        public Builder searchDatabase(File dbFile) {

            Preconditions.checkNotNull(dbFile);

            protDbFile = dbFile;

            return this;
        }

        public Builder fragMassType(MassType massType) {

            Preconditions.checkNotNull(massType);

            fragmentMassType = massType;

            return this;
        }

        public Builder parameter(String key, String value) {

            Preconditions.checkNotNull(key);
            Preconditions.checkArgument(key.length()>0);
            Preconditions.checkNotNull(value);
            Preconditions.checkArgument(value.length()>0);

            NameValueType nvt = new NameValueType();

            nvt.setName(key);
            nvt.setValueAttribute(value);

            params.add(nvt);

            return this;
        }

        public PepXmlMetadata build() {

            return new PepXmlMetadata(this);
        }
    }

    public static SampleEnzymeBuilder createEnzyme(String name) {

        return new SampleEnzymeBuilder(name);
    }

    public static MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme createTrypsin() {

        return new SampleEnzymeBuilder("trypsin").specificity("C", "KR").noCut("P").endEnzyme();
    }

    public interface EnzymeEnd {

        MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme endEnzyme();
    }

    public static class SampleEnzymeBuilder implements EnzymeEnd {

        private MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme enzyme;

        public SampleEnzymeBuilder(String name) {

            Preconditions.checkNotNull(name);
            Preconditions.checkArgument(name.length() > 0);

            enzyme = new MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme();

            enzyme.setName(name);
        }

        public SpecificityBuilder specificity(String sense, String cut) {

            return new SpecificityBuilder(sense, cut, this);
        }

        public MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme endEnzyme() {

            return enzyme;
        }
    }

    public static class SpecificityBuilder implements EnzymeEnd {

        private SampleEnzymeBuilder enclosingBuilder;
        private MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme.Specificity currentSpecificity;

        public SpecificityBuilder(String sense, String cut, SampleEnzymeBuilder enclosingBuilder) {

            Preconditions.checkNotNull(enclosingBuilder);

            this.enclosingBuilder = enclosingBuilder;
            specificity(sense, cut);
        }

        public SpecificityBuilder specificity(String sense, String cut) {

            Preconditions.checkNotNull(sense);
            Preconditions.checkArgument(sense.length() > 0);
            Preconditions.checkNotNull(cut);
            Preconditions.checkArgument(cut.length() > 0);

            currentSpecificity = new MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme.Specificity();
            currentSpecificity.setSense(sense);
            currentSpecificity.setCut(cut);

            enclosingBuilder.enzyme.getSpecificity().add(currentSpecificity);

            return this;
        }

        public SpecificityBuilder noCut(String noCut) {

            Preconditions.checkNotNull(noCut);
            Preconditions.checkArgument(noCut.length() > 0);

            currentSpecificity.setNoCut(noCut);

            return this;
        }

        public MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme endEnzyme() {

            return enclosingBuilder.endEnzyme();
        }
    }

    public MsmsPipelineAnalysis.MsmsRunSummary getMsmsRunSummary() {

        return msmsRunSummary;
    }

    public List<NameValueType> getParams() {

        return params;
    }

    public EngineType getEngineType() {

        return engineType;
    }

    public Comparator<PeptideMatch> getPeptideMatchComparator() {

        return comparator;
    }

    public int getSearchHitRank() {

        return searchHitRank;
    }

    public MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary newSearchSummary(String basename) {

        Preconditions.checkNotNull(basename);

        MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary searchSummary = new MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary();

        searchSummary.setSearchEngine(engineType);
        // set default values
        searchSummary.setPrecursorMassType(precMassType);
        searchSummary.setFragmentMassType(fragMassType);

        if (sequenceDbFile != null) {

            MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.SearchDatabase db = new MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.SearchDatabase();

            db.setLocalPath(sequenceDbFile.getAbsolutePath());
            db.setType("AA");

            searchSummary.setSearchDatabase(db);
        }

        if (enzymaticSearchConstraint != null)
            searchSummary.setEnzymaticSearchConstraint(enzymaticSearchConstraint);

        searchSummary.setBaseName(basename);

        searchSummary.getParameter().addAll(params);

        searchSummary.setSearchId(1);

        return searchSummary;
    }

    public static MsmsPipelineAnalysis.MsmsRunSummary newMsmsRunSummary(File msFile) {

        Preconditions.checkNotNull(msFile);

        MsmsPipelineAnalysis.MsmsRunSummary msmsRunSummary = new MsmsPipelineAnalysis.MsmsRunSummary();
        msmsRunSummary.setBaseName(Files.getNameWithoutExtension(msFile.getAbsolutePath()));
        msmsRunSummary.setRawDataType("raw");
        msmsRunSummary.setRawData(Files.getFileExtension(msFile.getName()));

        return msmsRunSummary;
    }

    public static MsmsPipelineAnalysis.MsmsRunSummary newMsmsRunSummary(File msFile, MsmsPipelineAnalysis.MsmsRunSummary other) {

        Preconditions.checkNotNull(msFile);

        MsmsPipelineAnalysis.MsmsRunSummary msmsRunSummary = newMsmsRunSummary(msFile);

        msmsRunSummary.setMsDetector(other.getMsDetector());
        msmsRunSummary.setMsIonization(other.getMsIonization());
        msmsRunSummary.setMsManufacturer(other.getMsManufacturer());
        msmsRunSummary.setMsMassAnalyzer(other.getMsMassAnalyzer());
        msmsRunSummary.setMsModel(other.getMsModel());

        return msmsRunSummary;
    }

    public static MsmsPipelineAnalysis newMsmsPipelineAnalysis(URI pepXmlFile) {

        Preconditions.checkNotNull(pepXmlFile);

        MsmsPipelineAnalysis pipelineAnalysis = new MsmsPipelineAnalysis();

        pipelineAnalysis.setSummaryXml(pepXmlFile.getPath());

        try {

            GregorianCalendar calendar = new GregorianCalendar();
            calendar.setTime(new Date());

            XMLGregorianCalendar date = DatatypeFactory.newInstance().newXMLGregorianCalendar(calendar);
            pipelineAnalysis.setDate(date);
        } catch (DatatypeConfigurationException e) {

            throw new IllegalStateException("invalid date cannot build MsmsPipelineAnalysis", e);
        }

        return pipelineAnalysis;
    }

    private static class PeptideMatchComparator implements Comparator<PeptideMatch> {

        @Override
        public int compare(PeptideMatch m1, PeptideMatch m2) {

            Preconditions.checkNotNull(m1);
            Preconditions.checkNotNull(m2);

            float totalM2Ions = m2.getTotalNumIons();
            float totalM1Ions = m1.getTotalNumIons();

            if (totalM1Ions <= 0 || totalM2Ions <= 0)
                return Integer.compare(m2.getNumMatchedIons(), m1.getNumMatchedIons());

            return Double.compare(m2.getNumMatchedIons()/totalM2Ions, m1.getNumMatchedIons()/totalM1Ions);
        }
    };
}
