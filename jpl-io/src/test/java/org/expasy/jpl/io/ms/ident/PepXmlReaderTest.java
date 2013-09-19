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

import junit.framework.TestCase;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;
import org.expasy.jpl.core.ms.ident.ModificationMatch;
import org.expasy.jpl.core.ms.ident.PeptideMatch;
import org.expasy.jpl.core.ms.ident.SpectrumIdentifier;
import org.expasy.jpl.core.ms.spectrum.ScanNumberDiscrete;
import org.junit.Assert;
import org.mockito.Mockito;

import java.io.File;
import java.io.FileInputStream;
import java.io.InputStream;
import java.util.ArrayList;
import java.util.List;

import static org.mockito.Matchers.any;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.times;

/**
 * @author ohorlach
 * @version 1.0
 */
public class PepXmlReaderTest extends TestCase {

    public void test() throws Exception {

        InputStream fr = new FileInputStream(new File(getClass().getResource("pep_xml.pep.xml").getFile()));

        IdentParserCallback callback = mock(IdentParserCallback.class);

        PepXmlReader reader = new PepXmlReader();
        reader.parse(fr, callback);

        final String expectedPeptide = "ATLEEAEGESGVEDDAATGSSNK";

        final SpectrumIdentifier expectedIdentifier = new SpectrumIdentifier();
        expectedIdentifier.setSpectrum("chludwig_B1103_063.03375.03375.2");
        expectedIdentifier.addScanNumber(new ScanNumberDiscrete(1729));
        expectedIdentifier.setPrecursorNeutralMass(2345.94580078125);
        expectedIdentifier.setAssumedCharge(2);
        expectedIdentifier.setIndex(1);


        final PeptideMatch expectedPeptideMatch = new PeptideMatch(expectedPeptide);
        expectedPeptideMatch.addModificationMatch(9, new ModificationMatch(79.966));
        expectedPeptideMatch.setRank(1);
        expectedPeptideMatch.setNumMatchedIons(33);
        expectedPeptideMatch.setTotalNumIons(44);
        expectedPeptideMatch.setMassDiff(0.0080);
        expectedPeptideMatch.setNumMissedCleavages(0);
        expectedPeptideMatch.setRejected(false);
        expectedPeptideMatch.addScore("ascore", 0.0);
        expectedPeptideMatch.addScore("bscore", 9.7);
        expectedPeptideMatch.addScore("nextscore", 72.0);
        expectedPeptideMatch.addScore("yscore", 11.1);
        expectedPeptideMatch.addScore("cscore", 0.0);
        expectedPeptideMatch.addScore("xscore", 0.0);
        expectedPeptideMatch.addScore("zscore", 0.0);
        expectedPeptideMatch.addScore("hyperscore", 123.4);
        expectedPeptideMatch.addScore("expect", 7.4E-12);

        expectedPeptideMatch.addProteinAC("YLR196W");
        expectedPeptideMatch.setProteinNterm(false);
        expectedPeptideMatch.setProteinCterm(false);

//        Mockito.verify(callback).peptideProteinRead(expectedPeptide, "YLR196W");
        Mockito.verify(callback).resultRead(expectedIdentifier, expectedPeptideMatch);
    }

    public void test2() throws Exception {

        InputStream fr = new FileInputStream(new File(getClass().getResource("pep_xml_2.pep.xml").getFile()));

        IdentParserCallback callback = mock(IdentParserCallback.class);

        PepXmlReader reader = new PepXmlReader();
        reader.parse(fr, callback);

        Mockito.verify(callback, times(2)).resultRead(any(SpectrumIdentifier.class), any(PeptideMatch.class));
    }

    public void testPeprmlXml() throws Exception {

        InputStream fr = new FileInputStream(new File(getClass().getResource("pep_xml_3.pep.xml").getFile()));

        MockIdentParserCallback callback = new MockIdentParserCallback();

        PepXmlReader reader = new PepXmlReader();
        reader.parse(fr, callback);

        Assert.assertEquals(2, callback.idList.size());
    }

    public void testNoXmlNs() throws Exception {

        InputStream fr = new FileInputStream(new File(getClass().getResource("pep_xml_no_xmlns.pep.xml").getFile()));

        IdentParserCallback callback = mock(IdentParserCallback.class);

        PepXmlReader reader = new PepXmlReader();
        reader.parse(fr, callback);

        Mockito.verify(callback, times(2)).resultRead(any(SpectrumIdentifier.class), any(PeptideMatch.class));
    }

    public void testCp1252Encoding() throws Exception {

        InputStream fr = new FileInputStream(new File(getClass().getResource("pep_xml_cp1252.pep.xml").getFile()));

        IdentParserCallback callback = mock(IdentParserCallback.class);

        PepXmlReader reader = new PepXmlReader();
        reader.parse(fr, callback);

        Mockito.verify(callback, times(2)).resultRead(any(SpectrumIdentifier.class), any(PeptideMatch.class));
    }

    private class MockIdentParserCallback implements IdentParserCallback {

        List<SpectrumIdentifier> idList = new ArrayList<SpectrumIdentifier>();
        List<PeptideMatch> resultList = new ArrayList<PeptideMatch>();

        @Override
        public void resultRead(SpectrumIdentifier identifier, PeptideMatch searchResult) {

            idList.add(identifier);
            resultList.add(searchResult);
        }

        @Override
        public void peptideProteinRead(Peptide peptide, String proteinAccession) {

        }
    }
}
