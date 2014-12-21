/**
 * Copyright (c) 2010, SIB. All rights reserved.
 *
 * SIB (Swiss Institute of Bioinformatics) - http://www.isb-sib.ch Host -
 * http://mzjava.expasy.org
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
package org.expasy.mzjava.proteomics.io.ms.ident;

import com.google.common.base.Optional;
import junit.framework.TestCase;
import org.expasy.mzjava.core.ms.spectrum.ScanNumberDiscrete;
import org.expasy.mzjava.proteomics.mol.AminoAcid;
import org.expasy.mzjava.proteomics.mol.modification.ModAttachment;
import org.expasy.mzjava.proteomics.ms.ident.ModificationMatch;
import org.expasy.mzjava.proteomics.ms.ident.PeptideMatch;
import org.expasy.mzjava.proteomics.ms.ident.PeptideProteinMatch;
import org.expasy.mzjava.proteomics.ms.ident.SpectrumIdentifier;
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
 * @author Oliver Horlacher
 * @version 1.0
 */
public class PepXmlReader2Test extends TestCase {

    public void test() throws Exception {

        InputStream fr = new FileInputStream(new File(getClass().getResource("pep_xml.pep.xml").getFile()));

        PSMReaderCallback callback = mock(PSMReaderCallback.class);

        PepXmlReader2 reader = new PepXmlReader2(PepXmlReader2.ModMassStorage.AA_MASS_PLUS_MOD_MASS, false);
        reader.parse(fr, callback);

        final String expectedPeptide = "ATLEEAEGESGVEDDAATGSSNK";

        final SpectrumIdentifier expectedIdentifier = new SpectrumIdentifier("chludwig_B1103_063.03375.03375.2");
        expectedIdentifier.addScanNumber(new ScanNumberDiscrete(1729));
        expectedIdentifier.setPrecursorNeutralMass(2345.94580078125);
        expectedIdentifier.setAssumedCharge(2);
        expectedIdentifier.setIndex(1);

        final PeptideMatch expectedPeptideMatch = new PeptideMatch(expectedPeptide);
        double mass = 166.9980 - AminoAcid.valueOf('S').getMassOfMonomer();
        expectedPeptideMatch.addModificationMatch(9, new ModificationMatch(mass, AminoAcid.S, 9, ModAttachment.SIDE_CHAIN));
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

        expectedPeptideMatch.addProteinMatch(new PeptideProteinMatch("YLR196W", Optional.of("A"), Optional.of("K")));

//        Mockito.verify(callback).peptideProteinRead(expectedPeptide, "YLR196W");
        Mockito.verify(callback).resultRead(expectedIdentifier, expectedPeptideMatch);
    }

    public void test2() throws Exception {

        InputStream fr = new FileInputStream(new File(getClass().getResource("pep_xml_2.pep.xml").getFile()));

        PSMReaderCallback callback = mock(PSMReaderCallback.class);

        PepXmlReader2 reader = new PepXmlReader2(PepXmlReader2.ModMassStorage.AA_MASS_PLUS_MOD_MASS, false);
        reader.parse(fr, callback);

        Mockito.verify(callback, times(2)).resultRead(any(SpectrumIdentifier.class), any(PeptideMatch.class));
    }

    public void testPeprmlXml() throws Exception {

        InputStream fr = new FileInputStream(new File(getClass().getResource("pep_xml_3.pep.xml").getFile()));

        MockPSMReaderCallback callback = new MockPSMReaderCallback();

        PepXmlReader2 reader = new PepXmlReader2(PepXmlReader2.ModMassStorage.AA_MASS_PLUS_MOD_MASS, false);
        reader.parse(fr, callback);

        Assert.assertEquals(2, callback.idList.size());
    }

    /**
     * Tests that a xml without xmlns="http://regis-web.systemsbiology.net/pepXML" as an attribute in msms_pipeline_analysis
     * is read correctly.
     *
     * @throws Exception
     */
    public void testNoXmlNs() throws Exception {

        InputStream fr = new FileInputStream(new File(getClass().getResource("pep_xml_no_xmlns.pep.xml").getFile()));

        PSMReaderCallback callback = mock(PSMReaderCallback.class);

        PepXmlReader2 reader = new PepXmlReader2(PepXmlReader2.ModMassStorage.AA_MASS_PLUS_MOD_MASS, false);
        reader.parse(fr, callback);

        Mockito.verify(callback, times(2)).resultRead(any(SpectrumIdentifier.class), any(PeptideMatch.class));
    }

    /**
     * XML files are supposed to be UTF encoded but some files that we have are Cp1252 encoded.
     * Cp1252 encoding is a java encoding.
     *
     * @throws Exception
     */
    public void testCp1252Encoding() throws Exception {

        InputStream fr = new FileInputStream(new File(getClass().getResource("pep_xml_cp1252.pep.xml").getFile()));

        PSMReaderCallback callback = mock(PSMReaderCallback.class);

        PepXmlReader2 reader = new PepXmlReader2(PepXmlReader2.ModMassStorage.AA_MASS_PLUS_MOD_MASS, false);
        reader.parse(fr, callback);

        Mockito.verify(callback, times(2)).resultRead(any(SpectrumIdentifier.class), any(PeptideMatch.class));
    }

    private class MockPSMReaderCallback implements PSMReaderCallback {

        List<SpectrumIdentifier> idList = new ArrayList<>();
        List<PeptideMatch> resultList = new ArrayList<>();

        @Override
        public void resultRead(SpectrumIdentifier identifier, PeptideMatch searchResult) {

            idList.add(identifier);
            resultList.add(searchResult);
        }
    }
}
