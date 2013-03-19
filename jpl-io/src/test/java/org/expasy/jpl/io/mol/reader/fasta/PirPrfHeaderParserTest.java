package org.expasy.jpl.io.mol.reader.fasta;

import org.biojava3.core.sequence.DataSource;
import org.biojava3.core.sequence.ProteinSequence;
import org.junit.Assert;
import org.junit.Test;

/**
 * @author: fnikitin
 * Date: 10/5/12
 */
public class PirPrfHeaderParserTest {

	@Test
	public void testPir() throws Exception {

		HeaderParser headerParser = new PirPrfHeaderParser();

		ProteinSequence sequence = new ProteinSequence("PROTEIN");

		boolean parsed =
				headerParser.parseHeader("pir||acc", sequence);

		Assert.assertEquals(true, parsed);
		Assert.assertEquals("acc", sequence.getAccession().getID());
		Assert.assertEquals(DataSource.NBRF, sequence.getAccession().getDataSource());
	}

	@Test
	public void testPrf() throws Exception {

		HeaderParser headerParser = new PirPrfHeaderParser();

		ProteinSequence sequence = new ProteinSequence("PROTEIN");

		boolean parsed =
				headerParser.parseHeader("prf||acc", sequence);

		Assert.assertEquals(true, parsed);
		Assert.assertEquals("acc", sequence.getAccession().getID());
		Assert.assertEquals(DataSource.PRF, sequence.getAccession().getDataSource());
	}
}
