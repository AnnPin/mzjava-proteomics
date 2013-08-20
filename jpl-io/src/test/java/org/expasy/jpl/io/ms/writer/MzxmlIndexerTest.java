package org.expasy.jpl.io.ms.writer;

import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.Spectrum;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;
import org.expasy.jpl.io.ms.reader.MzxmlJrapReader;
import org.junit.Assert;
import org.junit.Ignore;
import org.junit.Test;

import java.io.File;
import java.io.IOException;

/**
 * @author fnikitin
 * Date: 3/8/13
 */
public class MzxmlIndexerTest {

	// weird jrap exception handling !!
	@Ignore @Test (expected = IOException.class)
	public void testReadNotIndexedFile() throws Exception {

		String filename = getClass().getResource("notIndexed.mzXML").getFile();

		File file = new File(filename);

		MzxmlJrapReader reader = new MzxmlJrapReader(file, PeakList.Precision.DOUBLE);
		reader.acceptUnsortedSpectra();

		reader.next();
		reader.next();
	}

	@Test
	public void testIndexation() throws Exception {

		String filename = getClass().getResource("notIndexed.mzXML").getFile();

		String out = System.getProperty("java.io.tmpdir") + File.separatorChar + "indexed.mzXML";

		MzxmlIndexer indexer = new MzxmlIndexer();
		indexer.write(filename, out);

		File file = new File(out);

		MzxmlJrapReader reader = new MzxmlJrapReader(file, PeakList.Precision.DOUBLE);
		reader.acceptUnsortedSpectra();

        Spectrum<FragmentAnnotation, SpectrumMetaData> spectrum = reader.next();
		Assert.assertEquals(186, spectrum.size());

		spectrum = reader.next();
		Assert.assertEquals(14420, spectrum.size());
	}
}
