package org.expasy.jpl.io.ms.ident.pepxml;

import org.expasy.jpl.core.mol.AminoAcid;

/**
 * FluentInterface for PepXMLWriter.
 *
 * @author fnikitin
 * Date: 1/14/14
 */
public class Metadata {

    private String baseName;

    public static Metadata create() {

        return new Metadata();
    }

    public Metadata summaryXml(String summaryXml) {

        return this;
    }

    public Metadata basename(String baseName) {

        this.baseName = baseName;

        return this;
    }

    public SampleEnzyme sampleEnzyme(String name) {

        return new SampleEnzyme(name);
    }

    public SearchSummary searchSummary(String engine) {

        return new SearchSummary(baseName, engine);
    }

    public static class SampleEnzyme extends Metadata {

        public SampleEnzyme(String engine) {
            super();
        }

        public Specificity specificity(String sense, String cut) {

            return new Specificity(sense, cut);
        }

        public static class Specificity extends Metadata {

            public Specificity(String sense, String cut) {
                super();
            }

            public Metadata noCut(String noCut) {

                return this;
            }
        }
    }

    public static class SearchSummary extends Metadata {

        public enum MassType {

            MONO, AVG
        }

        public SearchSummary() {

        }

        public SearchSummary(String baseName, String engine) {

            super();
        }

        public Metadata precMassType(MassType massType) {

            return this;
        }

        public Metadata fragMassType(MassType massType) {

            return this;
        }

        public EnzymeSearchConstraint enzymeSearchConstraint(int maxNumInternalCleavages, int minNumberTermini) {

            return new EnzymeSearchConstraint(maxNumInternalCleavages, minNumberTermini);
        }

        public AminoAcidModification aminoAcidModification(AminoAcid aa, double massDiff, double mass) {

            return new AminoAcidModification(aa, massDiff, mass);
        }

        public SearchSummary parameter(String key, String value) {

            return new Parameter(key, value);
        }

        public static class EnzymeSearchConstraint extends SearchSummary {

            public EnzymeSearchConstraint(int maxNumInternalCleavages, int minNumberTermini) {

                super();
            }
        }

        public static class AminoAcidModification extends SearchSummary {

            public AminoAcidModification(AminoAcid aa, double massDiff, double mass) {
                super();
            }

            public SearchSummary variable() {

                return this;
            }

            public SearchSummary symbol(String symbol) {

                return this;
            }
        }

        public static class Parameter extends SearchSummary {

            private String key;
            private String value;

            public Parameter(String key, String value) {
                super();
            }
        }

    }
}
