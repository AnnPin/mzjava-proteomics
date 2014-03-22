package org.expasy.mzjava.proteomics.io.ms.jrap;

import org.junit.Assert;
import org.junit.Test;

import java.io.File;

/**
 * Date: 2/28/13
 * Time: 4:52 PM
 */
public class ExtMSXMLParserTest {

	@Test
	public void test() {

		String filename =
				getClass().getResource("threeSpectra.mzXML").getFile();

		ExtMSXMLParser parser = new ExtMSXMLParser(filename);
		ExtScan s = parser.rap(3);

        Assert.assertEquals(309.587, s.getPrecursorIntensity(), 0.01);
        Assert.assertEquals(3, s.getPrecursorCharge());
	}

	@Test
    public void testShortFile() throws Exception {

        File file = new File(getClass().getResource("mzxml_test.mzXML").getFile());

        ExtMSXMLParser jrapParser = new ExtMSXMLParser(file.getAbsolutePath());

        Assert.assertEquals(3, jrapParser.getScanCount());
    }
}
