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
package org.expasy.jpl.io.ms.ident.mzidentml;

import org.expasy.jpl.core.mol.modif.Modification;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;
import org.expasy.jpl.core.ms.ident.SearchResult;
import org.expasy.jpl.core.ms.ident.SpectrumIdentifier;
import org.expasy.jpl.core.ms.lc.TimeUnit;
import org.expasy.jpl.io.ms.ident.IdentParserCallback;
import org.expasy.jpl.io.ms.ident.mzidentml.v110.ModificationType;
import org.expasy.jpl.io.ms.ident.mzidentml.v110.PeptideType;
import org.expasy.jpl.io.ms.ident.mzidentml.v110.SequenceCollectionType;
import org.junit.Assert;
import org.junit.Test;
import org.mockito.Mockito;

import java.io.File;
import java.io.FileInputStream;
import java.io.InputStream;
import java.util.List;

import static org.mockito.Mockito.mock;

/**
 * @author ohorlach
 * @version sqrt -1
 */
public class MzIdentMlReaderTest {

    @Test
    public void testParse() throws Exception {

        InputStream fr = new FileInputStream(new File(getClass().getResource("mz_ident_ml.mzid").getFile()));

        IdentParserCallback callback = mock(IdentParserCallback.class);

        MzIdentMlReader reader = new MzIdentMlReader();

        reader.parse(fr, callback);

        SpectrumIdentifier identifier1 = newIdentifier("348: Scan 881 (rt=13.2621) [\\\\wzw.tum.de\\ipag\\Data\\MS_Data\\PIPELINE\\Thermo_LTQ_ORBITRAP_XL\\raw\\290709_Pepmix4_HCD.RAW]",
                881, 795.7248, 1562.6445077846, 2, 347);
        SpectrumIdentifier identifier2 = newIdentifier("518: Scan 1085 (rt=16.1531) [\\\\wzw.tum.de\\ipag\\Data\\MS_Data\\PIPELINE\\Thermo_LTQ_ORBITRAP_XL\\raw\\290709_Pepmix4_HCD.RAW]",
                1085, 969.1855, 1737.8237077846, 2, 517);

        Mockito.verify(callback).resultRead(identifier1,
                newSearchResult(1, "TGM({15.994915})GS({79.966331})GSAGKEGGPFK",
                        4.384999999729189E-4, 110.12, 1.63907907206418E-10, 98.52));
        Mockito.verify(callback).resultRead(identifier1,
                newSearchResult(2, "TGM({15.994915})GSGS({79.966331})AGKEGGPFK",
                        4.384999999729189E-4, 91.67, 1.14709636939896E-8, 1.41));
        Mockito.verify(callback).resultRead(identifier1,
                newSearchResult(3, "T({79.966331})GM({15.994915})GSGSAGKEGGPFK",
                        4.384999999729189E-4, 78.49, 2.38561251922769E-7, 0.07));
        Mockito.verify(callback).resultRead(identifier2,
                newSearchResult(1, "ETT({79.966331})TSPKKYYLAEK",
                        5.609999999478532E-4, 82.79, 1.44128730991053E-7, 48.88));
        Mockito.verify(callback).resultRead(identifier2,
                newSearchResult(2, "ET({79.966331})TTSPKKYYLAEK",
                        5.609999999478532E-4, 82.79, 1.44128730991053E-7, 48.88));
        Mockito.verify(callback).resultRead(identifier2,
                newSearchResult(3, "ETTT({79.966331})SPKKYYLAEK",
                        5.609999999478532E-4, 69.24, 3.26400310199501E-6, 2.16));
        Mockito.verify(callback).resultRead(identifier2,
                newSearchResult(4, "ETTTS({79.966331})PKKYYLAEK",
                        5.609999999478532E-4, 55.0, 8.66464078886136E-5, 0.08));
        Mockito.verify(callback).resultRead(identifier2,
                newSearchResult(5, "ETTTSPKKY({79.966331})YLAEK",
                        5.609999999478532E-4, 5.43, 7.84784763754403, 0.0));
        Mockito.verify(callback).resultRead(identifier2,
                newSearchResult(6, "NVTNNLKS({79.966331})LEAQAEK",
                        -0.003040000000055443, 1.92, 17.6096434544863));
        Mockito.verify(callback).resultRead(identifier2,
                newSearchResult(7, "NVT({79.966331})NNLKSLEAQAEK",
                        -0.003040000000055443, 1.92, 17.6096434544863));
        Mockito.verify(callback).resultRead(identifier2,
                newSearchResult(8, "IY({79.966331})VWKGKGAT({79.966331})KAEK",
                        -9.344999999711945E-4, 1.27, 20.4526959804358));

    }

    @Test
    public void testGetPeptide() throws Exception {

        MzIdentMlReader reader = new MzIdentMlReader();

        ModificationType mod0 = new ModificationType();
        mod0.setMonoisotopicMassDelta(42.0);
        mod0.setLocation(0);

        ModificationType mod1 = new ModificationType();
        mod1.setMonoisotopicMassDelta(50.0);
        mod1.setLocation(1);

        ModificationType mod8 = new ModificationType();
        mod8.setMonoisotopicMassDelta(80.0);
        mod8.setLocation(8);

        ModificationType mod9 = new ModificationType();
        mod9.setMonoisotopicMassDelta(12.0);
        mod9.setLocation(9);

        PeptideType peptideType = new PeptideType();
        peptideType.setId("peptide_3_5");
        peptideType.setPeptideSequence("CERVILAS");
        List<ModificationType> modifications = peptideType.getModification();
        modifications.add(mod0);
        modifications.add(mod1);
        modifications.add(mod8);
        modifications.add(mod9);

        SequenceCollectionType sequenceCollection = new SequenceCollectionType();
        List<PeptideType> peptides = sequenceCollection.getPeptide();
        peptides.add(peptideType);

        Peptide peptide = reader.getPeptide("peptide_3_5", sequenceCollection).get();

        Assert.assertEquals(2, peptide.getModifiedResidueCount());
        Assert.assertEquals(1, peptide.getNTermModList().size());
        Assert.assertEquals(1, peptide.getCTermModList().size());
        Assert.assertArrayEquals(new int[]{0, 7}, peptide.getModificationIndexes());
        Assert.assertEquals(new Modification(42.0), peptide.getNTermModList().get(0));
        Assert.assertEquals(new Modification(50.0), peptide.getModificationsAt(0).get(0));
        Assert.assertEquals(new Modification(80.0), peptide.getModificationsAt(7).get(0));
        Assert.assertEquals(new Modification(12.0), peptide.getCTermModList().get(0));
    }

    private SearchResult newSearchResult(int rank, String seq, double massDiff, double ionscore, double expectationValue) {

        SearchResult searchResult = new SearchResult();
        searchResult.setRank(rank);
        searchResult.setPeptide(new Peptide(seq));
        searchResult.setMassDiff(massDiff);
        searchResult.addScore("expectation_value", expectationValue);
        searchResult.addScore("ionscore", ionscore);

        return searchResult;
    }

    private SearchResult newSearchResult(int rank, String seq, double massDiff, double ionscore, double expectationValue, double mdScore) {

        SearchResult searchResult = newSearchResult(rank, seq, massDiff, ionscore, expectationValue);
        searchResult.addScore("mdscore", mdScore);

        return searchResult;
    }

    private SpectrumIdentifier newIdentifier(String spectrum, int scanNumber, double retentionTimeSeconds, double precursorNeutralMass, int assumedCharge, int index) {

        SpectrumIdentifier identifier = new SpectrumIdentifier();
        identifier.setSpectrum(spectrum);
        identifier.addScanNumber(scanNumber);
        identifier.addRetentionTime(retentionTimeSeconds, TimeUnit.SECOND);
        identifier.setPrecursorNeutralMass(precursorNeutralMass);
        identifier.setAssumedCharge(assumedCharge);
        identifier.setIndex(index);

        return identifier;
    }
}
