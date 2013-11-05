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
package org.expasy.jpl.io.ms.reader;

import org.expasy.jpl.commons.app.URIBuilder;
import org.expasy.jpl.core.ms.spectrum.LibrarySpectrum;
import org.expasy.jpl.core.ms.spectrum.LibrarySpectrumMetaData;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.io.ms.reader.sptxt.SptxtSpectrumBuilder;
import org.junit.Assert;
import org.junit.Test;

import java.io.Reader;
import java.io.StringReader;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;
import static org.mockito.Mockito.*;

/**
 * @author ohorlach
 * @version sqrt -1
 */
public class SptxtReaderTest2 {

    @Test
    public void testParsePrecursorMZLine() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SptxtReader2 reader = new SptxtReader2(mock(Reader.class), new URIBuilder("www.expasy.ch", "test").build(), PeakList.Precision.DOUBLE);

        boolean handled = reader.parsePrecursorMZLine("587.64", builder);
        Assert.assertEquals(true, handled);
        verify(builder).setPrecursorMz(587.64);
        verifyNoMoreInteractions(builder);
    }

    @Test
    public void testHandlePrecursorMZTag() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);
        SptxtReader2 reader = new SptxtReader2(mock(Reader.class), new URIBuilder("www.expasy.ch", "test").build(), PeakList.Precision.DOUBLE);

        boolean handled = reader.handleTagLine("PrecursorMZ", "587.64", builder);
        assertEquals(true, handled);
        verify(builder).setPrecursorMz(587.64);
        verifyNoMoreInteractions(builder);
    }

    @Test
    public void testParseStatusLine() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SptxtReader2 reader = new SptxtReader2(mock(Reader.class), new URIBuilder("www.expasy.ch", "test").build(), PeakList.Precision.DOUBLE);

        reader.parseStatusLine("Normal", builder);

        verify(builder).setStatus(LibrarySpectrumMetaData.Status.NORMAL);
        verifyNoMoreInteractions(builder);
    }

    @Test
    public void testHandleStatusTag() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SptxtReader2 reader = new SptxtReader2(mock(Reader.class), new URIBuilder("www.expasy.ch", "test").build(), PeakList.Precision.DOUBLE);

        reader.handleTagLine("Status", "Normal", builder);

        verify(builder).setStatus(LibrarySpectrumMetaData.Status.NORMAL);
        verifyNoMoreInteractions(builder);
    }

    @Test
    public void testParseNumPeaksLine() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SptxtReader2 reader = new SptxtReader2(mock(Reader.class), new URIBuilder("www.expasy.ch", "test").build(), PeakList.Precision.DOUBLE);

        reader.parseNumPeaksLine("137", builder);

        verify(builder, times(1)).ensureCapacity(137);
        verifyNoMoreInteractions(builder);
    }

    @Test
    public void testHandelNumPeaksLine() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SptxtReader2 reader = new SptxtReader2(mock(Reader.class), new URIBuilder("www.expasy.ch", "test").build(), PeakList.Precision.DOUBLE);

        reader.handleTagLine("NumPeaks", "137", builder);

        verify(builder, times(1)).ensureCapacity(137);
        verifyNoMoreInteractions(builder);
    }

    @Test
    public void testParseCommentLine() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SptxtReader2 reader = new SptxtReader2(mock(Reader.class), new URIBuilder("www.expasy.ch", "test").build(), PeakList.Precision.DOUBLE);

        reader.parseCommentLine("BinaryFileOffset=636655938 DUScorr=2.3/0.44/0.94 Dot_cons=0.937/0.043 Dotbest=0.92 Dotfull=0.882/0.038 Dottheory=0.87 Flags=0,0,0 Fullname=K.QWVNTVAGEK.L/2 Inst=it Max2med_orig=243.4/90.9 Missing=0.0687/0.0655 Mods=1/0,Q,Acetyl Mz_av=587.653 Mz_diff=0.582 Mz_exact=587.2991 Naa=10 Nreps=21/27 Organism=mouse Parent=587.299 Parent_med=587.8010/0.08 Pep=Tryptic Pfin=1.1e+005 Pfract=0 Prob=0.9978 Probcorr=1 Protein=\"tr|Q3UBS3|Q3UBS3_MOUSE Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830015M19 product:haptoglobin, full insert sequence (Osteoclast-like cell cDNA, RIKEN full-length enriched library, clone:I420027O20 product:haptoglobin, full insert sequence) (Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830082M22 product:haptoglobin, full insert sequence) (Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830058N19 product:haptoglobin, full insert sequence) (Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830007G13 product:haptoglobin, full insert sequence) [Mus musculus]\" Pseq=90 Sample=4/bi_m2_control_cam,15,16/bi_m2_kras_p53_cam,4,5/hms_colon_apcd580_8585847_7_krastins_ltqft_prop,1,1/hms_colon_apcmin_122804_nanospray_3cutscx_cam,1,1 Se=1^O21:ex=0.0408/0.1907,td=260/1206,pr=2.91e-006/1.514e-005,bs=0.00899,b2=0.00993,bd=5560 Spec=Consensus Tfratio=4.6e+002 Unassign_all=0.148 Unassigned=0.128",
                builder);

        verify(builder).setPeptideSequence("QWVNTVAGEK");
        verify(builder).setPrecursorCharge(2);

        verify(builder).addMod(0, "Acetyl");
//        verify(builder).addProteinAccessionNumber("Q3UBS3"); todo Markus
        verifyNoMoreInteractions(builder);
    }

    @Test
    public void testParseNameLine() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SptxtReader2 reader = new SptxtReader2(mock(Reader.class), new URIBuilder("www.expasy.ch", "test").build(), PeakList.Precision.DOUBLE);

        boolean handled = reader.parseNameLine("n[43]QWVNTVAGEK/2", builder);
        assertEquals(true, handled);

        verify(builder).setPeptideSequence("QWVNTVAGEK");
        verify(builder).setPrecursorCharge(2);
    }

    @Test
    public void testHandlePeakLine() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SptxtReader2 reader = new SptxtReader2(mock(Reader.class), new URIBuilder("www.expasy.ch", "test").build(), PeakList.Precision.DOUBLE);

        boolean handled = reader.handlePeakLine(builder, "351.3000\t706.0\ty3/0.10,y6^2/-0.40\t4/5 3.1");
        assertEquals(true, handled);

        verify(builder).addPeak(351.3000, 706.0, "y3/0.10,y6^2/-0.40\t4/5 3.1");
    }

    @Test(expected = IllegalArgumentException.class)
    public void testHandleInvalidPeakLine() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SptxtReader2 reader = new SptxtReader2(mock(Reader.class), new URIBuilder("www.expasy.ch", "test").build(), PeakList.Precision.DOUBLE);

        reader.handlePeakLine(builder, "peaks");
    }

    @Test
    public void testParse() throws Exception {

        StringReader stringReader = new StringReader(
                        "Name: n[43]QWVNTVAGEK/2\n" +
                        "LibID: 112594\n" +
                        "MW: 1175.28\n" +
                        "PrecursorMZ: 587.64\n" +
                        "Status: Normal\n" +
                        "FullName: K.n[43]QWVNTVAGEK.L/2\n" +
                        "Comment: BinaryFileOffset=636655938 DUScorr=2.3/0.44/0.94 Dot_cons=0.937/0.043 Dotbest=0.92 Dotfull=0.882/0.038 Dottheory=0.87 Flags=0,0,0 Fullname=K.QWVNTVAGEK.L/2 Inst=it Max2med_orig=243.4/90.9 Missing=0.0687/0.0655 Mods=1/0,Q,Acetyl Mz_av=587.653 Mz_diff=0.582 Mz_exact=587.2991 Naa=10 Nreps=21/27 Organism=mouse Parent=587.299 Parent_med=587.8010/0.08 Pep=Tryptic Pfin=1.1e+005 Pfract=0 Prob=0.9978 Probcorr=1 Protein=\"tr|Q3UBS3|Q3UBS3_MOUSE Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830015M19 product:haptoglobin, full insert sequence (Osteoclast-like cell cDNA, RIKEN full-length enriched library, clone:I420027O20 product:haptoglobin, full insert sequence) (Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830082M22 product:haptoglobin, full insert sequence) (Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830058N19 product:haptoglobin, full insert sequence) (Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830007G13 product:haptoglobin, full insert sequence) [Mus musculus]\" Pseq=90 Sample=4/bi_m2_control_cam,15,16/bi_m2_kras_p53_cam,4,5/hms_colon_apcd580_8585847_7_krastins_ltqft_prop,1,1/hms_colon_apcmin_122804_nanospray_3cutscx_cam,1,1 Se=1^O21:ex=0.0408/0.1907,td=260/1206,pr=2.91e-006/1.514e-005,bs=0.00899,b2=0.00993,bd=5560 Spec=Consensus Tfratio=4.6e+002 Unassign_all=0.148 Unassigned=0.128\n" +
                        "NumPeaks: 1\n" +
                        "172.1000\t824.0\tIWGx/1.00\t21/21 1.7\n" +
                        "\n" +
                        "Name: n[43]AATFGLILDDVSLTHLTFGK/2\n" +
                        "LibID: 1354\n" +
                        "MW: 2163.47\n" +
                        "PrecursorMZ: 1081.74\n" +
                        "Status: Normal\n" +
                        "FullName: R.n[43]AATFGLILDDVSLTHLTFGK.E/2\n" +
                        "Comment: BinaryFileOffset=7546411 DUScorr=10/0.71/2.9 Dot_cons=0.788/0.027 Dotbest=0.78 Dotfull=0.626/0.026 Dottheory=0.92 Flags=0,0,0 Fullname=R.AATFGLILDDVSLTHLTFGK.E/2 Inst=it Max2med_orig=91.0/33.4 Missing=0.2757/0.0460 Mods=1/0,A,Acetyl Mz_av=1081.749 Mz_diff=0.498 Mz_exact=1081.0812 Naa=20 Nreps=5/48 Organism=mouse Parent=1081.081 Parent_med=1081.0970/0.49 Pep=Tryptic Pfin=1.3e+011 Pfract=0 Prob=1.0000 Probcorr=1 Protein=\"sp|P67778|PHB_MOUSE Prohibitin (B-cell receptor-associated protein 32) (BAP 32) [Mus musculus]\" Pseq=19 Sample=5/bi_mitochondrial_adipose_gelcms_cam,1,1/bi_mitochondrial_placenta_gelcms_cam,1,1/bi_mitochondrial_testis_gelcms_cam,1,1/ut_mudpitvsoffgel_c2c12_cam,0,5/ut_placenta_mm_labyrinth_cam,2,23 Se=1^O5:ex=1.2e-005/7.953e-006,td=4.17e+006/1.565e+009,pr=2.43e-011/1.637e-011,bs=8.24e-009,b2=2.85e-008,bd=6.07e+009 Spec=Consensus Tfratio=6.1e+006 Unassign_all=0.181 Unassigned=0.097\n" +
                        "NumPeaks: 1\n" +
                        "351.3000\t706.0\ty3/0.10,y6^2/-0.40\t4/5 3.1\n"
        );

        SptxtReader2 reader = new SptxtReader2(stringReader, new URIBuilder("www.expasy.ch", "test").build(), PeakList.Precision.DOUBLE);

        assertEquals(true, reader.hasNext());
        LibrarySpectrum spectrum = reader.next();
        assertNotNull(spectrum);
        assertEquals("Q(Acetyl)WVNTVAGEK", spectrum.getPeptide().toString());
        assertEquals(587.64, spectrum.getPrecursor().getMz(), 0.000001);
        assertEquals(2, spectrum.getPrecursor().getCharge());
        assertEquals(1, spectrum.size());
        assertEquals(172.1000, spectrum.getMzAt(0), 0.00001);
        assertEquals(824.0, spectrum.getIntensityAt(0), 0.00001);

        assertEquals(true, reader.hasNext());
        spectrum = reader.next();
        assertNotNull(spectrum);
        assertEquals("A(Acetyl)ATFGLILDDVSLTHLTFGK", spectrum.getPeptide().toString());
        assertEquals(1081.74, spectrum.getPrecursor().getMz(), 0.000001);
        assertEquals(2, spectrum.getPrecursor().getCharge());
        assertEquals(1, spectrum.size());
        assertEquals(351.3000, spectrum.getMzAt(0), 0.00001);
        assertEquals(706.0, spectrum.getIntensityAt(0), 0.00001);
    }
}
