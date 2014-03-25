package org.expasy.mzjava.proteomics.mol.digest;

import org.expasy.mzjava.commons.collection.symbol.seq.SymbolSequence;
import org.expasy.mzjava.core.mol.AminoAcid;

/**
 * @author fnikitin
 * Date: 12/3/13
 */
public interface CleavageSiteVisitor {

    void visit(SymbolSequence<AminoAcid> aaSeq, int index);
}
