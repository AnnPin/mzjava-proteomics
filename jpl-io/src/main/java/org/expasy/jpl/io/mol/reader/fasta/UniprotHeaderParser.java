package org.expasy.jpl.io.mol.reader.fasta;


import org.biojava3.core.sequence.AccessionID;
import org.biojava3.core.sequence.DataSource;
import org.biojava3.core.sequence.ProteinSequence;
import org.openide.util.lookup.ServiceProvider;

@ServiceProvider(service = HeaderParser.class)
public class UniprotHeaderParser implements HeaderParser {

	// sp|Q0TET7|Q0TET7_ECOL5 Putative uncharacterized protein OS=Escherichia coli O6:K15:H31 (strain 536 / UPEC) GN=ECP_2553 PE=4 SV=1
	@Override
	public boolean parseHeader(String header, ProteinSequence protein) {

		if (header != null && protein != null) {

			String[] data = header.split("\\|");

			protein.setOriginalHeader(header);

			if (data[0].equalsIgnoreCase("sp") || data[0].equalsIgnoreCase("tr")) {

				if (data[0].equalsIgnoreCase("sp")) {
					protein.setAnnotationType(ProteinSequence.AnnotationType.CURATED);
				} else {
					protein.setAnnotationType(ProteinSequence.AnnotationType.PREDICTED);
				}

				if (data.length > 1) {
					protein.setAccession(new AccessionID(data[1], DataSource.UNIPROT));

					if (data.length > 2) {
						protein.setDescription(data[2]);
					}

					return true;
				}
			}
		}
		return false;
	}

}
