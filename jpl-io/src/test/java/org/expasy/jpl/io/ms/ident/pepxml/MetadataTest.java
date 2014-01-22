package org.expasy.jpl.io.ms.ident.pepxml;

import org.expasy.jpl.core.mol.AminoAcid;
import org.junit.Assert;
import org.junit.Test;

/**
 * @author fnikitin
 * Date: 1/14/14
 */
public class MetadataTest {

    @Test
    public void test() throws Exception {

        Metadata metadata = Metadata.create()
                .summaryXml("C:\\Users\\Markus\\data\\IMSB_Phospho_OsmoticShock\\results\\Tandem\\chludwig_B1103_063.pep.xml")
                .basename("C:\\Users\\Markus\\data\\IMSB_Phospho_OsmoticShock\\results\\Tandem\\chludwig_B1103_063.tandem.xml")
                .sampleEnzyme("trypsin").specificity("C", "KR").noCut("P")
                .searchSummary("X! Tandem")
                .enzymeSearchConstraint(1, 2)
                .aminoAcidModification(AminoAcid.C, 57.02, 160)
                .aminoAcidModification(AminoAcid.C, 57.02, 160).symbol("^")
                .parameter("output, maximum valid expectation value", "0.1")
                .parameter("output, sequences", "yes");

        Assert.assertNotNull(metadata);
    }
}
