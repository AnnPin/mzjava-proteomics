package org.expasy.jpl.io.ms.jrap;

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
		ExtScan s = parser.rap(1);

		System.out.println(s);
		System.out.println("Prec intensity: " + s.getPrecursorIntensity());
		System.out.println("Prec charge: " + s.getPrecursorCharge());
		System.out.println("frag type: " + s.getActivationMethod());
	}

	@Test
    public void testShortFile() throws Exception {

        File file = new File(getClass().getResource("../reader/mzxml_test.mzXML").getFile());

        ExtMSXMLParser jrapParser = new ExtMSXMLParser(file.getAbsolutePath());

        Assert.assertEquals(3, jrapParser.getScanCount());
    }

    //@Test
    public void testBigFile() throws Exception {

        String filename = "/home/fredji/Desktop/Bogus.mzXML";

        ExtMSXMLParser jrapParser = new ExtMSXMLParser(filename);

        System.out.println("SCAN NUMBER="+jrapParser.getScanCount());
    }
}
