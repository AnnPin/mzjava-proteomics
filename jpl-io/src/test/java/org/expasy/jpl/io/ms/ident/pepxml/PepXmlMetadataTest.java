package org.expasy.jpl.io.ms.ident.pepxml;

import org.expasy.jpl.core.mol.AminoAcid;
import org.expasy.jpl.io.ms.ident.pepxml.v117.EngineType;
import org.junit.Assert;
import org.junit.Test;

import java.io.File;

/**
 * @author fnikitin
 * Date: 2/12/14
 */
public class PepXmlMetadataTest {

    @Test
    public void test() throws Exception {

        PepXmlMetadata metadata = new PepXmlMetadata.Builder(EngineType.X_TANDEM)
            .msmsRunSummary(new File("\"/tmp/chludwig_B1103_063.mgf"))
                .sampleEnzyme("trypsin").specificity("C", "KR").noCut("P")
                .searchSummary()
                    .enzymaticSearchConstraint("trypsin", 1, 2)
                    .aminoAcidModification(AminoAcid.C, "57.02", 160.0312f)
                    .aminoAcidModification(AminoAcid.C, "-17.0265", 143.0047f).variable().symbol("^")
                .parameter("output, maximum valid expectation value", "0.1")
                .parameter("output, sequences", "yes")
            .msmsRunSummary(new File("\"/tmp/chludwig_B1103_064.mgf"))
                .sampleEnzyme("trypsin").specificity("C", "KR").noCut("P")
                .searchSummary()
                .enzymaticSearchConstraint("trypsin", 1, 2)
                .aminoAcidModification(AminoAcid.C, "57.02", 160.0312f)
                .aminoAcidModification(AminoAcid.C, "-17.0265", 143.0047f).variable().symbol("^")
                .parameter("output, maximum valid expectation value", "0.1")
                .parameter("output, sequences", "yes")
            .build();

        Assert.assertEquals(2, metadata.getMsmsRunSummaryMap().size());
        Assert.assertEquals(EngineType.X_TANDEM, metadata.getEngineType());
    }
}
