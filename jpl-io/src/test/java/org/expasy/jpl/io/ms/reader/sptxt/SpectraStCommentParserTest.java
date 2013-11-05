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
package org.expasy.jpl.io.ms.reader.sptxt;

import org.expasy.jpl.core.mol.modification.ModAttachment;
import org.junit.Ignore;
import org.junit.Test;

import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.verify;
import static org.mockito.Mockito.verifyNoMoreInteractions;

/**
 * @author ohorlach
 * @version sqrt -1
 */
public class SpectraStCommentParserTest {

    @Test
    public void testParseFullnameComment() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SpectraStCommentParser parser = new SpectraStCommentParser();

        parser.parseFullnameComment("K.QWVNTVAGEK.L/2", builder);
        verify(builder).setPeptideSequence("QWVNTVAGEK");
        verify(builder).setPrecursorCharge(2);
        verifyNoMoreInteractions(builder);
    }

    @Test
    public void testParseModsComment1() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SpectraStCommentParser parser = new SpectraStCommentParser();

        parser.parseModsComment("6/0,C,Carbamidomethyl/2,M,Oxidation/3,Y,Phospho/4,E,Methyl/16,E,Methyl/-2,R,Methyl", builder);

        verify(builder).addMod(0, "Carbamidomethyl");
        verify(builder).addMod(2, "Oxidation");
        verify(builder).addMod(3, "Phospho");
        verify(builder).addMod(4, "Methyl");
        verify(builder).addMod(16, "Methyl");
        verify(builder).addMod(ModAttachment.C_TERM, "Methyl");
        verifyNoMoreInteractions(builder);
    }

    @Test
    public void testParseModsComment2() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SpectraStCommentParser parser = new SpectraStCommentParser();

        parser.parseModsComment("0", builder);

        verifyNoMoreInteractions(builder);
    }

    @Test
    public void testParseModsComment3() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SpectraStCommentParser parser = new SpectraStCommentParser();

        parser.parseModsComment("2/-1,C,n-term/-2,M,c-term", builder);

        verify(builder).addMod(ModAttachment.N_TERM, "n-term");
        verify(builder).addMod(ModAttachment.C_TERM, "c-term");
        verifyNoMoreInteractions(builder);
    }

    @Test @Ignore
    public void testParseProteinComment() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SpectraStCommentParser parser = new SpectraStCommentParser();

        parser.parseProteinComment("\"tr|Q3UBS3|Q3UBS3_MOUSE Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830015M19 product:haptoglobin, full insert sequence (Osteoclast-like cell cDNA, RIKEN full-length enriched library, clone:I420027O20 product:haptoglobin, full insert sequence) (Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830082M22 product:haptoglobin, full insert sequence) (Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830058N19 product:haptoglobin, full insert sequence) (Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830007G13 product:haptoglobin, full insert sequence) [Mus musculus]\"",
                builder);

        verify(builder).addProteinAccessionNumber("Q3UBS3");
        verifyNoMoreInteractions();
    }

    @Test
    public void testParseComment() throws Exception {

        SptxtSpectrumBuilder builder = mock(SptxtSpectrumBuilder.class);

        SpectraStCommentParser parser = new SpectraStCommentParser();

        String comment = "BinaryFileOffset=636655938 DUScorr=2.3/0.44/0.94 Dot_cons=0.937/0.043 Dotbest=0.92 Dotfull=0.882/0.038 Dottheory=0.87 Flags=0,0,0 Fullname=K.QWVNTVAGEK.L/2 Inst=it Max2med_orig=243.4/90.9 Missing=0.0687/0.0655 Mods=1/0,Q,Acetyl Mz_av=587.653 Mz_diff=0.582 Mz_exact=587.2991 Naa=10 Nreps=21/27 Organism=mouse Parent=587.299 Parent_med=587.8010/0.08 Pep=Tryptic Pfin=1.1e+005 Pfract=0 Prob=0.9978 Probcorr=1 Protein=\"tr|Q3UBS3|Q3UBS3_MOUSE Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830015M19 product:haptoglobin, full insert sequence (Osteoclast-like cell cDNA, RIKEN full-length enriched library, clone:I420027O20 product:haptoglobin, full insert sequence) (Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830082M22 product:haptoglobin, full insert sequence) (Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830058N19 product:haptoglobin, full insert sequence) (Bone marrow macrophage cDNA, RIKEN full-length enriched library, clone:I830007G13 product:haptoglobin, full insert sequence) [Mus musculus]\" Pseq=90 Sample=4/bi_m2_control_cam,15,16/bi_m2_kras_p53_cam,4,5/hms_colon_apcd580_8585847_7_krastins_ltqft_prop,1,1/hms_colon_apcmin_122804_nanospray_3cutscx_cam,1,1 Se=1^O21:ex=0.0408/0.1907,td=260/1206,pr=2.91e-006/1.514e-005,bs=0.00899,b2=0.00993,bd=5560 Spec=Consensus Tfratio=4.6e+002 Unassign_all=0.148 Unassigned=0.128";
        parser.parseComment(comment, builder);

        verify(builder).setPeptideSequence("QWVNTVAGEK");
        verify(builder).setPrecursorCharge(2);

        verify(builder).addMod(0, "Acetyl");
//        verify(builder).addProteinAccessionNumber("Q3UBS3"); todo Markus
        verifyNoMoreInteractions(builder);
    }
}
