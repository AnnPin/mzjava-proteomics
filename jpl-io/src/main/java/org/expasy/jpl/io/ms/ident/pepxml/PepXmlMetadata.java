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

    PepXmlMetadata(Builder builder) {

        pipelineAnalysis = builder.pipelineAnalysis;
        msmsRunSummaryMap = builder.msmsRunSummaryMap;

        try {
            GregorianCalendar calendar = new GregorianCalendar();
            calendar.setTime(new Date());

            XMLGregorianCalendar date = DatatypeFactory.newInstance().newXMLGregorianCalendar(calendar);
            pipelineAnalysis.setDate(date);
        } catch (DatatypeConfigurationException e) {
            throw new IllegalStateException("invalid date cannot build metadata", e);
        }
    }

    public static class Builder {

        private MsmsPipelineAnalysis pipelineAnalysis;
        private Map<URI, MsmsPipelineAnalysis.MsmsRunSummary> msmsRunSummaryMap;

        public Builder() {

            pipelineAnalysis = new MsmsPipelineAnalysis();
            msmsRunSummaryMap = Maps.newHashMap();
        }

        public Builder pepXmlFile(File pepXmlFile) {

            Preconditions.checkNotNull(pepXmlFile);

            pipelineAnalysis.setSummaryXml(pepXmlFile.getAbsolutePath());

            return this;
        }

        public MsMsRunSummaryBuilder msmsRunSummary(File msFile) {

            return new MsMsRunSummaryBuilder(msFile);
        }

        public class MsMsRunSummaryBuilder {

            private MsmsPipelineAnalysis.MsmsRunSummary currentMsmsRunSummary;

            public MsMsRunSummaryBuilder(File msFile) {

                msmsRunSummary(msFile);
            }

            // add new msmsRunSummary to the pipelineAnalysis
            private MsMsRunSummaryBuilder msmsRunSummary(File msFile) {

                Preconditions.checkNotNull(msFile);

                currentMsmsRunSummary = new MsmsPipelineAnalysis.MsmsRunSummary();
                currentMsmsRunSummary.setBaseName(Files.getNameWithoutExtension(msFile.getAbsolutePath()));
                currentMsmsRunSummary.setRawDataType("raw");
                currentMsmsRunSummary.setRawData(Files.getFileExtension(msFile.getName()));

                //pipelineAnalysis.getMsmsRunSummary().add(currentMsmsRunSummary);

                msmsRunSummaryMap.put(msFile.toURI(), currentMsmsRunSummary);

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

                return new SampleEnzymeBuilder(name);
            }

            public class SampleEnzymeBuilder {

                private MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme enzyme;

                private SampleEnzymeBuilder(String name) {

                    Preconditions.checkNotNull(name);
                    Preconditions.checkArgument(name.length() > 0);

                    enzyme = new MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme();
                    enzyme.setName(name);

                    currentMsmsRunSummary.setSampleEnzyme(enzyme);
                }

                public SpecificityBuilder specificity(String sense, String cut) {

                    return new SpecificityBuilder(sense, cut);
                }

                // next step
                public SearchSummaryBuilder searchSummary(EngineType engine) {

                    return new SearchSummaryBuilder(engine);
                }

                public class SpecificityBuilder {

                    private MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme.Specificity currentSpecificity;

                    public SpecificityBuilder(String sense, String cut) {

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

                        enzyme.getSpecificity().add(currentSpecificity);

                        return this;
                    }

                    public SpecificityBuilder noCut(String noCut) {

                        Preconditions.checkNotNull(noCut);
                        Preconditions.checkArgument(noCut.length() > 0);

                        currentSpecificity.setNoCut(noCut);

                        return this;
                    }

                    // next step
                    public SearchSummaryBuilder searchSummary(EngineType engine) {

                        return SampleEnzymeBuilder.this.searchSummary(engine);
                    }
                }

                public class SearchSummaryBuilder {

                    private MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary currentSearchSummary;

                    private SearchSummaryBuilder(EngineType engine) {

                        searchSummary(engine);
                    }

                    public SearchSummaryBuilder searchSummary(EngineType engine) {

                        Preconditions.checkNotNull(engine);

                        currentSearchSummary = new MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary();

                        currentSearchSummary.setBaseName(currentMsmsRunSummary.getBaseName());
                        currentSearchSummary.setSearchEngine(engine);
                        // set default values
                        currentSearchSummary.setPrecursorMassType(MassType.MONOISOTOPIC);
                        currentSearchSummary.setFragmentMassType(MassType.MONOISOTOPIC);

                        currentMsmsRunSummary.getSearchSummary().add(currentSearchSummary);
                        currentSearchSummary.setSearchId(currentMsmsRunSummary.getSearchSummary().size());

                        return this;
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

                        return new AminoAcidModificationBuilder(aa, massDiff, mass);
                    }

                    public TerminalModificationBuilder terminalModification(String terminus, String proteinTerminus, String massDiff, float mass) {

                        return new TerminalModificationBuilder(terminus, proteinTerminus, massDiff, mass);
                    }

                    public ParameterBuilder parameter(String key, String value) {

                        return new ParameterBuilder(key, value);
                    }

                    public MsMsRunSummaryBuilder msmsRunSummary(File msFile) {

                        return new MsMsRunSummaryBuilder(msFile);
                    }

                    public PepXmlMetadata build() {

                        return new PepXmlMetadata(Builder.this);
                    }

                    public class AminoAcidModificationBuilder {

                        private MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.AminoacidModification currentAminoAcidModification;

                        private AminoAcidModificationBuilder(AminoAcid aa, String massDiff, float mass) {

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
                            //currentAminoAcidModification.setPeptideTerminus("nc");

                            currentSearchSummary.getAminoacidModification().add(currentAminoAcidModification);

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

                            return SearchSummaryBuilder.this.parameter(key, value);
                        }
                    }

                    public class TerminalModificationBuilder {

                        private MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.TerminalModification currentTerminalModification;

                        private TerminalModificationBuilder(String terminus, String proteinTerminus, String massDiff, float mass) {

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

                            currentSearchSummary.getTerminalModification().add(currentTerminalModification);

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

                            return SearchSummaryBuilder.this.parameter(key, value);
                        }
                    }

                    public class ParameterBuilder {

                        private ParameterBuilder(String key, String value) {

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

                            currentSearchSummary.getParameter().add(nvt);

                            return this;
                        }

                        public PepXmlMetadata build() {

                            return SearchSummaryBuilder.this.build();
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

    private class SearchSummaryEnzymeBuilder {

        private MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme sampleEnzyme;
        private MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary searchSummary;

        private SearchSummaryEnzymeBuilder(MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme otherEnzyme,
                                           MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary otherSearchSummary) {

            sampleEnzyme = new MsmsPipelineAnalysis.MsmsRunSummary.SampleEnzyme();

            sampleEnzyme.setName(otherEnzyme.getName());
            sampleEnzyme.getSpecificity().addAll(otherEnzyme.getSpecificity());

            searchSummary = new MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary();

            searchSummary.setBaseName(otherSearchSummary.getBaseName());
            searchSummary.setEnzymaticSearchConstraint(otherSearchSummary.getEnzymaticSearchConstraint());
            searchSummary.setFragmentMassType(otherSearchSummary.getFragmentMassType());
            searchSummary.setPrecursorMassType(otherSearchSummary.getPrecursorMassType());
            searchSummary.setSearchDatabase(otherSearchSummary.getSearchDatabase());
            searchSummary.setSearchEngine(otherSearchSummary.getSearchEngine());
            searchSummary.setSearchId(otherSearchSummary.getSearchId());
            searchSummary.getAminoacidModification().addAll(otherSearchSummary.getAminoacidModification());
            searchSummary.getTerminalModification().addAll(otherSearchSummary.getTerminalModification());
            searchSummary.getParameter().addAll(otherSearchSummary.getParameter());
        }
    }
}
