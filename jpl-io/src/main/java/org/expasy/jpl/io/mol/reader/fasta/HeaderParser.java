package org.expasy.jpl.io.mol.reader.fasta;

import org.biojava3.core.sequence.ProteinSequence;

/**
 * This interface has to be implemented by parsers that can extract information from
 * the Fasta header line.
 *
 * @version 1.0
 */
public interface HeaderParser {

    boolean parseHeader(String header, ProteinSequence protein);

}
