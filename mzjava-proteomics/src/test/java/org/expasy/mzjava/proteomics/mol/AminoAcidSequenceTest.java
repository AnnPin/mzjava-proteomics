package org.expasy.mzjava.proteomics.mol;

import org.junit.Assert;
import org.junit.Test;

import static org.expasy.mzjava.proteomics.mol.AminoAcid.*;

public class AminoAcidSequenceTest {

    @Test
    public void testCalculateMonomerMassDefect() throws Exception {

        AminoAcidSequence sequence = new AminoAcidSequence(C, E, R, V, I, L, A, S){};

        Assert.assertEquals(0.45857267699994964, sequence.calculateMonomerMassDefect(), 0.00000001);
    }
}