package org.expasy.jpl.io.ms.ident.pepxml;

import org.expasy.jpl.io.ms.ident.pepxml.v117.EngineType;
import org.junit.Assert;
import org.junit.Test;

/**
 * @author fnikitin
 * Date: 2/12/14
 */
public class PepXmlMetadataTest {

    @Test
    public void test() throws Exception {

        PepXmlMetadata metadata = PepXmlMetadata.create(EngineType.X_TANDEM)
                .enzyme(PepXmlMetadata.createEnzyme("trypsin").specificity("C", "KR").noCut("P").endEnzyme())
                .parameter("output, maximum valid expectation value", "0.1")
                .parameter("output, sequences", "yes")
                .build();

        Assert.assertEquals(EngineType.X_TANDEM, metadata.getEngineType());
    }
}
