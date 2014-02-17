package org.expasy.jpl.io.ms.ident.pepxml;

import com.google.common.base.Preconditions;
import com.google.common.collect.Maps;
import com.google.common.io.Files;
import org.expasy.jpl.core.mol.AminoAcid;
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
import java.util.Date;
import java.util.GregorianCalendar;
import java.util.Map;

/**
 * This FluentInterface guides the user as wizard menu to build PepXmlMetadata
 * that PepXMLWriter needs.
 *
 * @author fnikitin
 * Date: 1/14/14
 */
public class PepXmlMetadata {

    private MsmsPipelineAnalysis pipelineAnalysis;
    private Map<URI, MsmsPipelineAnalysis.MsmsRunSummary> msmsRunSummaryMap;

    private PepXmlMetadata(Builder builder) {

        pipelineAnalysis = builder.pipelineAnalysis;
        msmsRunSummaryMap = builder.msmsRunSummaryMap;
    }

    public static class Builder {

        private MsmsPipelineAnalysis pipelineAnalysis;
        private Map<URI, MsmsPipelineAnalysis.MsmsRunSummary> msmsRunSummaryMap;

        public Builder() {

            msmsRunSummaryMap = Maps.newHashMap();
        }

        public static MsmsPipelineAnalysis newMsmsPipelineAnalysis(File pepXmlFile) {

            Preconditions.checkNotNull(pepXmlFile);

            MsmsPipelineAnalysis pipelineAnalysis = new MsmsPipelineAnalysis();

            pipelineAnalysis.setSummaryXml(pepXmlFile.getAbsolutePath());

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

        public Builder pepXmlFile(File pepXmlFile) {

            pipelineAnalysis = newMsmsPipelineAnalysis(pepXmlFile);

            return this;
        }

        public MsMsRunSummaryBuilder msmsRunSummary(File msFile) {

            return new MsMsRunSummaryBuilder(msFile, this);
        }

        public static class MsMsRunSummaryBuilder {

            private Builder enclosingBuilder;
            private MsmsPipelineAnalysis.MsmsRunSummary currentMsmsRunSummary;

            public MsMsRunSummaryBuilder(File msFile, Builder enclosingBuilder) {

                Preconditions.checkNotNull(msFile);
                Preconditions.checkNotNull(enclosingBuilder);

                this.enclosingBuilder = enclosingBuilder;

                msmsRunSummary(msFile);
            }

            public static MsmsPipelineAnalysis.MsmsRunSummary newMsmsRunSummary(File msFile) {

                Preconditions.checkNotNull(msFile);

                MsmsPipelineAnalysis.MsmsRunSummary msmsRunSummary = new MsmsPipelineAnalysis.MsmsRunSummary();
                msmsRunSummary.setBaseName(Files.getNameWithoutExtension(msFile.getAbsolutePath()));
                msmsRunSummary.setRawDataType("raw");
                msmsRunSummary.setRawData(Files.getFileExtension(msFile.getName()));

                return msmsRunSummary;
            }

            // add new msmsRunSummary to the pipelineAnalysis
            private MsMsRunSummaryBuilder msmsRunSummary(File msFile) {

                currentMsmsRunSummary = newMsmsRunSummary(msFile);

                enclosingBuilder.msmsRunSummaryMap.put(msFile.toURI(), currentMsmsRunSummary);

                return this;
            }

            public MsMsRunSummaryBuilder rawDataType(String rawDataType) {

                Preconditions.checkNotNull(rawDataType);
                Preconditions.checkArgument(rawDataType.length()>0);

                currentMsmsRunSummary.setRawDataType(rawDataType);

                return this;
            }

            public MsMsRunSummaryBuilder msManufacturer(String msManufacturer) {

                Preconditions.checkNotNull(msManufacturer);

                currentMsmsRunSummary.setMsManufacturer(msManufacturer);

                return this;
            }

            public MsMsRunSummaryBuilder msModel(String msModel) {

                Preconditions.checkNotNull(msModel);

                currentMsmsRunSummary.setMsModel(msModel);

                return this;
            }

            public MsMsRunSummaryBuilder msIonization(String msIonization) {

                Preconditions.checkNotNull(msIonization);

                currentMsmsRunSummary.setMsIonization(msIonization);

                return this;
            }

            public MsMsRunSummaryBuilder msMassAnalyzer(String msMassAnalyzer) {

                Preconditions.checkNotNull(msMassAnalyzer);

                currentMsmsRunSummary.setMsMassAnalyzer(msMassAnalyzer);

                return this;
            }

            public MsMsRunSummaryBuilder msDetector(String msDetector) {

                Preconditions.checkNotNull(msDetector);

                currentMsmsRunSummary.setMsDetector(msDetector);

                return this;
            }

            // next step
            public SampleEnzymeBuilder sampleEnzyme(String name) {

                return new SampleEnzymeBuilder(name, this);
            }

            public static class SampleEnzymeBuilder {

                private MsMsRunSummaryBuilder enclosingBuilder;
                private MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme enzyme;

                public SampleEnzymeBuilder(String name, MsMsRunSummaryBuilder enclosingBuilder) {

                    Preconditions.checkNotNull(name);
                    Preconditions.checkArgument(name.length() > 0);

                    this.enclosingBuilder = enclosingBuilder;

                    enzyme = new MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme();
                    enzyme.setName(name);

                    if (enclosingBuilder != null)
                        enclosingBuilder.currentMsmsRunSummary.setSampleEnzyme(enzyme);
                }

                public static MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme copy(MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme other) {

                    Preconditions.checkNotNull(other);

                    MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme enzyme = new MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme();

                    enzyme.setName(other.getName());
                    enzyme.getSpecificity().addAll(other.getSpecificity());

                    return enzyme;
                }

                public SpecificityBuilder specificity(String sense, String cut) {

                    return new SpecificityBuilder(sense, cut, this);
                }

                // next step
                public SearchSummaryBuilder searchSummary(EngineType engine) {

                    return new SearchSummaryBuilder(engine, enclosingBuilder);
                }

                public static class SpecificityBuilder {

                    private SampleEnzymeBuilder enclosingEnzymeBuilder;
                    private MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme.Specificity currentSpecificity;

                    public SpecificityBuilder(String sense, String cut, SampleEnzymeBuilder enclosingEnzymeBuilder) {

                        Preconditions.checkNotNull(enclosingEnzymeBuilder);

                        this.enclosingEnzymeBuilder = enclosingEnzymeBuilder;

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

                        enclosingEnzymeBuilder.enzyme.getSpecificity().add(currentSpecificity);

                        return this;
                    }

                    public SpecificityBuilder noCut(String noCut) {

                        Preconditions.checkNotNull(noCut);
                        Preconditions.checkArgument(noCut.length() > 0);

                        currentSpecificity.setNoCut(noCut);

                        return this;
                    }

                    public MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme buildEnzymeCopy() {

                        return copy(enclosingEnzymeBuilder.enzyme);
                    }

                    // next step
                    public SearchSummaryBuilder searchSummary(EngineType engine) {

                        return new SearchSummaryBuilder(engine, enclosingEnzymeBuilder.enclosingBuilder);
                    }
                }

                public static class SearchSummaryBuilder {

                    private MsMsRunSummaryBuilder enclosingBuilder;
                    private MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary currentSearchSummary;

                    public SearchSummaryBuilder(EngineType engine, MsMsRunSummaryBuilder enclosingBuilder) {

                        Preconditions.checkNotNull(enclosingBuilder);

                        this.enclosingBuilder = enclosingBuilder;

                        searchSummary(engine);
                    }

                    public SearchSummaryBuilder searchSummary(EngineType engine) {

                        Preconditions.checkNotNull(engine);

                        currentSearchSummary = newMsmsRunSummary(engine, enclosingBuilder.currentMsmsRunSummary.getBaseName());

                        enclosingBuilder.currentMsmsRunSummary.getSearchSummary().add(currentSearchSummary);

                        return this;
                    }

                    public static MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary newMsmsRunSummary(EngineType engine, String basename) {

                        Preconditions.checkNotNull(engine);
                        Preconditions.checkNotNull(basename);

                        MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary searchSummary = new MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary();

                        searchSummary.setSearchEngine(engine);
                        // set default values
                        searchSummary.setPrecursorMassType(MassType.MONOISOTOPIC);
                        searchSummary.setFragmentMassType(MassType.MONOISOTOPIC);

                        searchSummary.setBaseName(basename);
                        searchSummary.setSearchId(1);

                        return searchSummary;
                    }

                    public static MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary copy(MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary other) {

                        Preconditions.checkNotNull(other);

                        MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary summary = new MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary();

                        summary.setBaseName(other.getBaseName());
                        if (other.getEnzymaticSearchConstraint() != null)
                            summary.setEnzymaticSearchConstraint(other.getEnzymaticSearchConstraint());
                        summary.setFragmentMassType(other.getFragmentMassType());
                        summary.setPrecursorMassType(other.getPrecursorMassType());
                        if (other.getSearchDatabase() != null)
                            summary.setSearchDatabase(other.getSearchDatabase());
                        summary.setSearchEngine(other.getSearchEngine());
                        summary.setSearchId(other.getSearchId());

                        return summary;
                    }

                    public SearchSummaryBuilder precMassType(MassType massType) {

                        Preconditions.checkNotNull(massType);

                        currentSearchSummary.setPrecursorMassType(massType);

                        return this;
                    }

                    public SearchSummaryBuilder searchDatabase(File dbFile) {

                        Preconditions.checkNotNull(dbFile);

                        currentSearchSummary.getSearchDatabase().setLocalPath(dbFile.getAbsolutePath());
                        currentSearchSummary.getSearchDatabase().setType("AA");

                        return this;
                    }

                    public SearchSummaryBuilder fragMassType(MassType massType) {

                        Preconditions.checkNotNull(massType);

                        currentSearchSummary.setFragmentMassType(massType);

                        return this;
                    }

                    public SearchSummaryBuilder enzymaticSearchConstraint(String enzyme, int maxNumInternalCleavages, int minNumberTermini) {

                        Preconditions.checkNotNull(enzyme);
                        Preconditions.checkArgument(maxNumInternalCleavages>=0);
                        Preconditions.checkArgument(minNumberTermini>=0);

                        MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.EnzymaticSearchConstraint constraint = new MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.EnzymaticSearchConstraint();
                        constraint.setEnzyme(enzyme);
                        constraint.setMaxNumInternalCleavages(BigInteger.valueOf(maxNumInternalCleavages));
                        constraint.setMinNumberTermini(BigInteger.valueOf(minNumberTermini));

                        currentSearchSummary.setEnzymaticSearchConstraint(constraint);

                        return this;
                    }

                    public AminoAcidModificationBuilder aminoAcidModification(AminoAcid aa, String massDiff, float mass) {

                        return new AminoAcidModificationBuilder(aa, massDiff, mass, this);
                    }

                    public TerminalModificationBuilder terminalModification(String terminus, String proteinTerminus, String massDiff, float mass) {

                        return new TerminalModificationBuilder(terminus, proteinTerminus, massDiff, mass, this);
                    }

                    public ParameterBuilder parameter(String key, String value) {

                        return new ParameterBuilder(key, value, this);
                    }

                    public MsMsRunSummaryBuilder msmsRunSummary(File msFile) {

                        return new MsMsRunSummaryBuilder(msFile, enclosingBuilder.enclosingBuilder);
                    }

                    public PepXmlMetadata build() {

                        return new PepXmlMetadata(enclosingBuilder.enclosingBuilder);
                    }

                    public static class AminoAcidModificationBuilder {

                        private SearchSummaryBuilder enclosingBuilder;
                        private MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.AminoacidModification currentAminoAcidModification;

                        private AminoAcidModificationBuilder(AminoAcid aa, String massDiff, float mass, SearchSummaryBuilder enclosingBuilder) {

                            Preconditions.checkNotNull(enclosingBuilder);

                            this.enclosingBuilder = enclosingBuilder;

                            aminoAcidModification(aa, massDiff, mass);
                        }

                        public AminoAcidModificationBuilder aminoAcidModification(AminoAcid aa, String massDiff, float mass) {

                            Preconditions.checkNotNull(aa);
                            Preconditions.checkArgument(massDiff.length()>0);
                            Preconditions.checkArgument(mass > 0);

                            currentAminoAcidModification = new MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.AminoacidModification();

                            currentAminoAcidModification.setAminoacid(aa.getSymbol());
                            currentAminoAcidModification.setMassdiff(massDiff);
                            currentAminoAcidModification.setMass(mass);
                            currentAminoAcidModification.setVariable("N");

                            enclosingBuilder.currentSearchSummary.getAminoacidModification().add(currentAminoAcidModification);

                            return this;
                        }

                        public AminoAcidModificationBuilder variable() {

                            currentAminoAcidModification.setVariable("Y");

                            return this;
                        }

                        public AminoAcidModificationBuilder peptideTerminus(String value) {

                            Preconditions.checkNotNull(value);
                            Preconditions.checkArgument(value.equals("nc") || value.equals("n") || value.equals("c"));

                            currentAminoAcidModification.setPeptideTerminus(value);

                            return this;
                        }

                        public AminoAcidModificationBuilder symbol(String value) {

                            Preconditions.checkNotNull(value);
                            Preconditions.checkArgument(value.length()>0);

                            currentAminoAcidModification.setSymbol(value);

                            return this;
                        }

                        public AminoAcidModificationBuilder binary(String value) {

                            Preconditions.checkNotNull(value);
                            Preconditions.checkArgument(value.length()>0);

                            currentAminoAcidModification.setBinary(value);

                            return this;
                        }

                        public ParameterBuilder parameter(String key, String value) {

                            return new ParameterBuilder(key, value, enclosingBuilder);
                        }
                    }

                    public static class TerminalModificationBuilder {

                        private SearchSummaryBuilder enclosingBuilder;
                        private MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.TerminalModification currentTerminalModification;

                        private TerminalModificationBuilder(String terminus, String proteinTerminus, String massDiff, float mass, SearchSummaryBuilder enclosingBuilder) {

                            Preconditions.checkNotNull(enclosingBuilder);

                            this.enclosingBuilder = enclosingBuilder;

                            terminalModification(terminus, proteinTerminus, massDiff, mass);
                        }

                        public TerminalModificationBuilder terminalModification(String terminus, String proteinTerminus, String massDiff, float mass) {

                            Preconditions.checkNotNull(terminus);
                            Preconditions.checkArgument(terminus.equals("n") | terminus.equals("c"));
                            Preconditions.checkNotNull(proteinTerminus);
                            Preconditions.checkArgument(proteinTerminus.equals("n") | proteinTerminus.equals("c"));
                            Preconditions.checkArgument(massDiff.length()>0);
                            Preconditions.checkArgument(mass > 0);

                            currentTerminalModification = new MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.TerminalModification();

                            currentTerminalModification.setTerminus(terminus);
                            currentTerminalModification.setMassdiff(massDiff);
                            currentTerminalModification.setMass(mass);
                            currentTerminalModification.setVariable("N");
                            currentTerminalModification.setProteinTerminus(proteinTerminus);

                            enclosingBuilder.currentSearchSummary.getTerminalModification().add(currentTerminalModification);

                            return this;
                        }

                        public TerminalModificationBuilder variable() {

                            currentTerminalModification.setVariable("Y");

                            return this;
                        }

                        public TerminalModificationBuilder symbol(String value) {

                            Preconditions.checkNotNull(value);
                            Preconditions.checkArgument(value.length()>0);

                            currentTerminalModification.setSymbol(value);

                            return this;
                        }

                        public ParameterBuilder parameter(String key, String value) {

                            return new ParameterBuilder(key, value, enclosingBuilder);
                        }
                    }

                    public static class ParameterBuilder {

                        private SearchSummaryBuilder enclosingBuilder;

                        private ParameterBuilder(String key, String value, SearchSummaryBuilder enclosingBuilder) {

                            Preconditions.checkNotNull(enclosingBuilder);

                            this.enclosingBuilder = enclosingBuilder;

                            parameter(key, value);
                        }

                        public ParameterBuilder parameter(String key, String value) {

                            Preconditions.checkNotNull(key);
                            Preconditions.checkArgument(key.length()>0);
                            Preconditions.checkNotNull(value);
                            Preconditions.checkArgument(value.length()>0);

                            NameValueType nvt = new NameValueType();

                            nvt.setName(key);
                            nvt.setValueAttribute(value);

                            enclosingBuilder.currentSearchSummary.getParameter().add(nvt);

                            return this;
                        }

                        public MsMsRunSummaryBuilder msmsRunSummary(File msFile) {

                            return new MsMsRunSummaryBuilder(msFile, enclosingBuilder.enclosingBuilder.enclosingBuilder);
                        }

                        public PepXmlMetadata build() {

                            return enclosingBuilder.build();
                        }
                    }
                }
            }
        }
    }

    public MsmsPipelineAnalysis getPipelineAnalysis() {

        return pipelineAnalysis;
    }

    public Map<URI, MsmsPipelineAnalysis.MsmsRunSummary> getMsmsRunSummaryMap() {

        return msmsRunSummaryMap;
    }
}
