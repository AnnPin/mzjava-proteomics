package org.expasy.jpl.io.mol.reader.fasta;

import org.biojava3.core.sequence.DataSource;
import org.biojava3.core.sequence.ProteinSequence;
import org.biojava3.core.sequence.template.AbstractSequence;
import org.junit.Assert;
import org.junit.Test;

/**
 * @version sqrt(-1)
 * @author: fnikitin
 * Date: 10/5/12
 */
public class UniprotHeaderParserTest {

	@Test
	public void testSwissprot() throws Exception {

		HeaderParser headerParser = new UniprotHeaderParser();

		ProteinSequence sequence = new ProteinSequence("PROTEIN");

		boolean parsed =
				headerParser.parseHeader("sp|Q0TET7|Q0TET7_ECOL5 Putative uncharacterized protein OS=Escherichia coli O6:K15:H31 (strain 536 / UPEC) GN=ECP_2553 PE=4 SV=1", sequence);

		Assert.assertEquals(true, parsed);
		Assert.assertEquals("Q0TET7", sequence.getAccession().getID());
		Assert.assertEquals(DataSource.UNIPROT, sequence.getAccession().getDataSource());
		Assert.assertEquals(AbstractSequence.AnnotationType.CURATED, sequence.getAnnotationType());
		Assert.assertTrue(sequence.getDescription().length() > 0);
	}

	@Test
	public void testTrembl() throws Exception {

		HeaderParser headerParser = new UniprotHeaderParser();

		ProteinSequence sequence = new ProteinSequence("PROTEIN");

		boolean parsed =
				headerParser.parseHeader("tr|Q0TET7|Q0TET7_ECOL5 Putative uncharacterized protein OS=Escherichia coli O6:K15:H31 (strain 536 / UPEC) GN=ECP_2553 PE=4 SV=1", sequence);

		Assert.assertEquals(true, parsed);
		Assert.assertEquals("Q0TET7", sequence.getAccession().getID());
		Assert.assertEquals(DataSource.UNIPROT, sequence.getAccession().getDataSource());
		Assert.assertEquals(AbstractSequence.AnnotationType.PREDICTED, sequence.getAnnotationType());
		Assert.assertTrue(sequence.getDescription().length() > 0);
	}
}
