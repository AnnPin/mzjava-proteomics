package org.expasy.jpl.io.mol.reader.fasta;

import org.expasy.jpl.core.mol.polymer.prot.Protein;

/**
 * This interface has to be implemented by parsers that can extract information from
 * the Fasta header line.
 *
 * @version 1.0
 */
public interface FastaHeaderParser {

    boolean parseHeader(String header, Protein.Builder protein);

}
