package org.expasy.jpl.io.mol.reader.fasta;

import org.expasy.jpl.core.mol.polymer.prot.Protein;
import org.expasy.jpl.io.mol.reader.fasta.HeaderParser;
import org.expasy.jpl.io.mol.reader.fasta.PirPrfHeaderParser;
import org.junit.Assert;
import org.junit.Test;

/**
 * @author fnikitin
 * Date: 10/5/12
 */
public class PirPrfHeaderParserTest {

	@Test
	public void testPir() throws Exception {

		HeaderParser headerParser = new PirPrfHeaderParser();

        Protein.Builder builder = new Protein.Builder("PROTEIN");

		boolean parsed =
				headerParser.parseHeader("pir||acc", builder);

		Assert.assertEquals(true, parsed);
		Assert.assertEquals("acc", builder.build().getAccessionId());
	}

	@Test
	public void testPrf() throws Exception {

		HeaderParser headerParser = new PirPrfHeaderParser();

		Protein.Builder sequence = new Protein.Builder("PROTEIN");

		boolean parsed =
				headerParser.parseHeader("prf||acc", sequence);

		Assert.assertEquals(true, parsed);
		Assert.assertEquals("acc", sequence.build().getAccessionId());
	}
}
