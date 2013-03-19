package org.expasy.jpl.io.ms.reader;

import org.expasy.jpl.core.ms.spectrum.LibrarySpectrum;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.junit.Assert;
import org.junit.Before;
import org.junit.Test;

import java.io.File;

/**
 * User: fnikitin
 * Date: 7/6/12
 * Time: 9:56 AM
 */
public class MsReaderFactoryTest {

	MsReaderFactory factory;
	File file;

	@Before
	public void setup() {

		factory = new MsReaderFactory();
	}

	@Test
	public void testDta() throws Exception {

		file = new File(getClass().getResource("dta_test.dta").getFile());

		AbstractMsReader<MsnSpectrum<SpectrumMetaData>> reader =
				factory.newMsnSpectraReader(file, PeakList.Precision.DOUBLE).get();

		Assert.assertTrue(reader instanceof DtaReader);
	}

	@Test
	public void testMgf() throws Exception {

		file = new File(getClass().getResource("mgf_test.mgf").getFile());

		AbstractMsReader<MsnSpectrum<SpectrumMetaData>> reader =
				factory.newMsnSpectraReader(file, PeakList.Precision.DOUBLE).get();

		Assert.assertTrue(reader instanceof MgfReader);
	}

	@Test
	public void testMzxml() throws Exception {

		file = new File(getClass().getResource("mzxml_test.mzXML").getFile());

		AbstractMsReader<MsnSpectrum<SpectrumMetaData>> reader =
				factory.newMsnSpectraReader(file, PeakList.Precision.DOUBLE).get();

		Assert.assertTrue(reader instanceof MzxmlReader);
	}

	@Test
	public void testMsp() throws Exception {

		file = new File(getClass().getResource("msp_test.msp").getFile());

		AbstractMsReader<LibrarySpectrum> reader =
				factory.newLibrarySpectraReader(file, PeakList.Precision.DOUBLE).get();

		Assert.assertTrue(reader instanceof MspReader);
	}

	@Test
	public void testSptxt() throws Exception {

		file = new File(getClass().getResource("sptxt_test.sptxt").getFile());

		AbstractMsReader<LibrarySpectrum> reader =
				factory.newLibrarySpectraReader(file, PeakList.Precision.DOUBLE).get();

		Assert.assertTrue(reader instanceof SptxtReader);
	}
}
