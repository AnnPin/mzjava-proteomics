package org.expasy.jpl.io.ms.writer;

import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.Spectrum;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;
import org.expasy.jpl.io.ms.reader.MzxmlReader;
import org.junit.Assert;
import org.junit.Test;

import java.io.File;

/**
 * @author fnikitin
 * Date: 3/8/13
 */
public class MzxmlIndexerTest {

	@Test
	public void testIndexation() throws Exception {

		String filename = getClass().getResource("notIndexed.mzXML").getFile();

		String out = System.getProperty("java.io.tmpdir") + File.separatorChar + "indexed.mzXML";

		MzxmlIndexer indexer = new MzxmlIndexer();
		indexer.write(filename, out);

		File file = new File(out);

		MzxmlReader reader = MzxmlReader.newTolerantReader(file, PeakList.Precision.DOUBLE);
		reader.acceptUnsortedSpectra();

        Spectrum<FragmentAnnotation, SpectrumMetaData> spectrum = reader.next();
		Assert.assertEquals(186, spectrum.size());

		spectrum = reader.next();
		Assert.assertEquals(14420, spectrum.size());
	}
}
