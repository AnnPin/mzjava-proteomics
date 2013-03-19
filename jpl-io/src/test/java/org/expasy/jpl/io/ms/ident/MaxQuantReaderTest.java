/**
 * Copyright (c) 2010, SIB. All rights reserved.
 *
 * SIB (Swiss Institute of Bioinformatics) - http://www.isb-sib.ch Host -
 * https://sourceforge.net/projects/javaprotlib/
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 * Redistributions of source code must retain the above copyright notice, this
 * list of conditions and the following disclaimer. Redistributions in binary
 * form must reproduce the above copyright notice, this list of conditions and
 * the following disclaimer in the documentation and/or other materials provided
 * with the distribution. Neither the name of the SIB/GENEBIO nor the names of
 * its contributors may be used to endorse or promote products derived from this
 * software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL SIB/GENEBIO BE LIABLE FOR ANY DIRECT,
 * INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
 * (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
 * ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 * (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
 * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */
package org.expasy.jpl.io.ms.ident;

import org.expasy.jpl.core.mol.chem.CompositionMassFactory;
import org.expasy.jpl.core.mol.modif.Modification;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;
import org.expasy.jpl.core.ms.ident.SearchResult;
import org.expasy.jpl.core.ms.ident.SpectrumIdentifier;
import org.expasy.jpl.core.ms.lc.TimeUnit;
import org.junit.Assert;
import org.junit.Test;
import org.mockito.Mockito;

import java.io.File;
import java.sql.ResultSet;

import static org.mockito.Matchers.any;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.times;

/**
 * @author ohorlach
 * @version sqrt -1
 */
public class MaxQuantReaderTest {
    @Test
    public void testParse() throws Exception {

        MaxQuantReader maxQuantReader = new MaxQuantReader();

        IdentParserCallback callback = mock(IdentParserCallback.class);

        maxQuantReader.parse(new File(getClass().getResource("max_quant_msms.txt").getFile()), callback);

        SpectrumIdentifier expectedIdentifier = new SpectrumIdentifier();
        expectedIdentifier.setAssumedCharge(2);
        expectedIdentifier.setIndex(2383);
        expectedIdentifier.addScanNumber(4155);
        expectedIdentifier.addRetentionTime(38.689, TimeUnit.MINUTE);
        expectedIdentifier.setPrecursorNeutralMass(2260.9881);
        expectedIdentifier.setSpectrum("KH63_cow_MFGM_band5.4155.4155.2");

        SearchResult expectedSearchResult = new SearchResult();
        expectedSearchResult.setRank(0);
        expectedSearchResult.setPeptide(new Peptide("AAANFFSASCVPCADQSSFPK"));
        expectedSearchResult.setNumMissedCleavages(0);
        expectedSearchResult.setTotalNumIons(25);
        expectedSearchResult.addScore("score", 96.848);
        expectedSearchResult.addScore("delta-score", 68.299);

        Mockito.verify(callback, times(1)).resultRead(expectedIdentifier, expectedSearchResult);
    }

    @Test
    public void testParseAll() throws Exception {

        MaxQuantReader maxQuantReader = new MaxQuantReader();

        IdentParserCallback callback = mock(IdentParserCallback.class);

        maxQuantReader.parse(new File(getClass().getResource("max_quant_2_msms.txt").getFile()), callback);

        Mockito.verify(callback, times(7490)).resultRead(any(SpectrumIdentifier.class), any(SearchResult.class));
    }

    @Test
    public void testMakePeptide() throws Exception {

        MaxQuantReader reader = new MaxQuantReader();

        ResultSet results = mock(ResultSet.class);
        Mockito.when(results.getString("Modified sequence")).thenReturn("_(ac)AALTQM(ox)PQFKK_");
        Peptide actualPeptide = reader.makePeptide(results);

        Peptide expectedPeptide = new Peptide("AALTQMPQFKK");
        expectedPeptide.addNTermModification(new Modification("ac", CompositionMassFactory.getInstance().getComposition("H2C2O")));
        expectedPeptide.addModificationAt(5, new Modification("ox", CompositionMassFactory.getInstance().getComposition("O")));

        Assert.assertEquals(expectedPeptide, actualPeptide);
    }
}
