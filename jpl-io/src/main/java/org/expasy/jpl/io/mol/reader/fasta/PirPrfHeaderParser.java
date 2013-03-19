package org.expasy.jpl.io.mol.reader.fasta;


import org.biojava3.core.sequence.AccessionID;
import org.biojava3.core.sequence.DataSource;
import org.biojava3.core.sequence.ProteinSequence;
import org.openide.util.lookup.ServiceProvider;

@ServiceProvider(service = HeaderParser.class)
public class PirPrfHeaderParser implements HeaderParser {

	// pir|Q0TET7|Q0TET7_ECOL5 Putative uncharacterized protein OS=Escherichia coli O6:K15:H31 (strain 536 / UPEC) GN=ECP_2553 PE=4 SV=1
	@Override
	public boolean parseHeader(String header, ProteinSequence protein) {

		if (header != null && protein != null) {

			String[] data = header.split("\\|");

			protein.setOriginalHeader(header);

			if (data[0].equalsIgnoreCase("pir")) {

				if (data.length > 2) {
					protein.setAccession(new AccessionID(data[2], DataSource.NBRF));

					return true;
				}
			} else if (data[0].equalsIgnoreCase("prf")) {

				if (data.length > 2) {
					protein.setAccession(new AccessionID(data[2], DataSource.PRF));

					return true;
				}
			}

		}
		return false;
	}

}
