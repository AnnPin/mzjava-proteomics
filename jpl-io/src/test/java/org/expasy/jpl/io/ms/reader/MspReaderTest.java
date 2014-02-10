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

import com.google.common.base.Optional;
import org.expasy.jpl.commons.utils.URIBuilder;
import org.expasy.jpl.core.mol.Mass;
import org.expasy.jpl.core.mol.NumericMass;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;
import org.expasy.jpl.core.ms.spectrum.*;
import org.expasy.jpl.core.ms.spectrum.annot.PeptideFragmentAnnotation;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotationComparator;
import org.expasy.jpl.core.ms.spectrum.annot.LibraryPeakAnnotation;
import org.junit.Assert;
import org.junit.Test;

import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.util.Comparator;

/**
 * @author ohorlach
 * @version 1.0
 */
public class MspReaderTest extends AbstractReaderTest<LibraryPeakAnnotation, LibrarySpectrum>{

    @Test
    public void test() throws Exception {

        FileReader fr = new FileReader(new File(getClass().getResource("msp_test.msp").getFile()));

        MspReader reader = new MspReader(fr, new URIBuilder("www.expasy.ch", "test").build(), PeakList.Precision.DOUBLE);

        Peak precursor;
        LibrarySpectrum spectrum;
        double delta = 0.000001;

        final Comparator<PeptideFragmentAnnotation> annotationComparator = FragmentAnnotationComparator.newInstance();
        Comparator<LibraryPeakAnnotation> libAnnotationComparator = new Comparator<LibraryPeakAnnotation>() {
            @Override
            public int compare(LibraryPeakAnnotation a1, LibraryPeakAnnotation a2) {

                Optional<PeptideFragmentAnnotation> opt1 = a1.getOptFragmentAnnotation();
                Optional<PeptideFragmentAnnotation> opt2 = a2.getOptFragmentAnnotation();

                if (opt1.isPresent() && opt2.isPresent()) {

                    return annotationComparator.compare(opt1.get(), opt2.get());
                } else if (opt1.isPresent()) {

                    return -1;
                } else if (opt2.isPresent()) {

                    return 1;
                } else {

                    return 0;
                }
            }
        };

        //Spectrum 0
        spectrum = reader.next();
        spectrum.sortAnnotations(libAnnotationComparator);
        precursor = spectrum.getPrecursor();
        Assert.assertEquals("A(Acetyl)AAAAAGAGPEMVR", spectrum.getPeptide().toString());
        Assert.assertEquals(642.8224, precursor.getMz(), delta);
        Assert.assertEquals(0.0, precursor.getIntensity(), delta);
        Assert.assertEquals(2, precursor.getCharge());

        Assert.assertEquals("Spec=Consensus Pep=Tryptic Fullname=-.AAAAAAGAGPEMVR.G/2 Mods=1/0,A,Acetyl Parent=642.822 Inst=qtof Mz_diff=-0.012 Mz_exact=642.8224 Mz_av=643.234 Protein=\"IPI00003479.1|SWISS-PROT:P28482|TREMBL:Q499G7|REFSEQ_NP:NP_620407;NP_002736|ENSEMBL:ENSP00000215832|H-INV:HIT000038155|VEGA:OTTHUMP00000028754 Tax_Id=9606 Mitogen-activated protein kinase 1\" Pseq=40 Organism=\"human\" Se=3^X19:ex=1.5e-006/1.796e-006,td=0/3.292e+006,sd=0/0,hs=48/1.942,bs=3.9e-008,b2=7e-008,bd=3.08e+007^O20:ex=6.74e-013/9.778e-011,td=415/3.73e+008,pr=5.125e-016/7.496e-014,bs=3.14e-014,b2=4.39e-014,bd=3740^P17:sc=32/1.147,dc=21.7/1.076,ps=3.59/0.1929,bs=0 Sample=6/ca_hela2_bentscheff_cam,2,2/ca_k562_2_bantscheff_cam,4,5/gu_platelets_cofradic_none,0,1/mpi_a459_cam,6,6/mpi_hct116_cam,3,3/mpi_jurkat_cam,5,5 Nreps=20/28 Missing=0.0702/0.0402 Parent_med=642.82/0.02 Max2med_orig=227.9/103.0 Dotfull=0.903/0.028 Dot_cons=0.945/0.032 Unassign_all=0.109 Unassigned=0.052 Dotbest=0.95 Flags=0,0,0 Naa=14 DUScorr=3.3/1.4/2.9 Dottheory=0.88 Pfin=1.1e+015 Probcorr=1 Tfratio=3e+009 Pfract=0",
                spectrum.getComment());
        Assert.assertEquals(2, spectrum.getMsLevel());
        Assert.assertNotNull(spectrum.getId());
	    checkPeaksSpectrum0(spectrum, delta);

        //Spectrum 1
        spectrum = reader.next();
        spectrum.sortAnnotations(libAnnotationComparator);
        precursor = spectrum.getPrecursor();
        Assert.assertEquals("A(Acetyl)AAAAAGAGPEM(Oxidation)VR", spectrum.getPeptide().toString());
        Assert.assertEquals(650.8199, precursor.getMz(), delta);
        Assert.assertEquals(0.0, precursor.getIntensity(), delta);
        Assert.assertEquals(2, precursor.getCharge());

        Assert.assertEquals("Spec=Consensus Pep=Tryptic Fullname=-.AAAAAAGAGPEM(O)VR.G/2 Mods=2/0,A,Acetyl/11,M,Oxidation Parent=650.820 Inst=qtof Mz_diff=0.000 Mz_exact=650.8199 Mz_av=651.234 Protein=\"IPI00003479.1|SWISS-PROT:P28482|TREMBL:Q499G7|REFSEQ_NP:NP_620407;NP_002736|ENSEMBL:ENSP00000215832|H-INV:HIT000038155|VEGA:OTTHUMP00000028754 Tax_Id=9606 Mitogen-activated protein kinase 1\" Pseq=40 Organism=\"human\" Se=3^X8:ex=2.95e-005/0.0001596,td=0/1.663e+006,sd=0/0,hs=47.3/4.537,bs=6.3e-007,b2=4.3e-006,bd=1.33e+007^O8:ex=5.355e-011/1.843e-007,td=83950/1.668e+005,pr=3.5575e-014/1.015e-010,bs=2.1e-012,b2=8.8e-012,bd=17900^P8:sc=32.45/2.813,dc=21.05/2.4,ps=3.52/0.385,bs=0 Sample=6/ca_hela2_bentscheff_cam,0,1/ca_k562_2_bantscheff_cam,1,3/gu_platelets_cofradic_none,0,1/mpi_a459_cam,4,5/mpi_hct116_cam,0,1/mpi_jurkat_cam,3,5 Nreps=8/23 Missing=0.0755/0.0816 Parent_med=650.82/0.01 Max2med_orig=215.6/77.0 Dotfull=0.824/0.038 Dot_cons=0.935/0.054 Unassign_all=0.078 Unassigned=0.021 Dotbest=0.96 Flags=0,0,0 Naa=14 DUScorr=2.3/1.9/2.9 Dottheory=0.87 Pfin=6e+014 Probcorr=1 Tfratio=2e+009 Pfract=0",
                spectrum.getComment());
        Assert.assertEquals(2, spectrum.getMsLevel());
        Assert.assertNotNull(spectrum.getId());
        Assert.assertEquals(161, spectrum.size());
        checkPeak(86.1, 176.0, 0, spectrum, delta, nAnt(IonType.a, 1, 1, 0, new NumericMass(0.0), spectrum));
        checkPeak(115.1, 87.0, 1, spectrum, delta);
        checkPeak(143.1, 187.0, 2, spectrum, delta);
        checkPeak(155.1, 141.0, 3, spectrum, delta);
        checkPeak(157.1, 105.0, 4, spectrum, delta, nAnt(IonType.y, 1, 1, 0, new NumericMass(-18.0), spectrum), nAnt(IonType.a, 1, 2, 0, new NumericMass(0.0), spectrum));
        checkPeak(169.1, 79.0, 5, spectrum, delta);
        checkPeak(175.1, 350.0, 6, spectrum, delta, nAnt(IonType.y, 1, 1, 0, new NumericMass(0.0), spectrum));
        checkPeak(185.1, 1511.0, 7, spectrum, delta, nAnt(IonType.b, 1, 2, 0, new NumericMass(0.0), spectrum));
        checkPeak(186.1, 134.0, 8, spectrum, delta, nAnt(IonType.b, 1, 2, 1, new NumericMass(0.0), spectrum));
        checkPeak(200.1, 90.0, 9, spectrum, delta);
        checkPeak(214.1, 344.0, 10, spectrum, delta, nAnt(IonType.b, 2, 6, 0, new NumericMass(-43.0), spectrum));
        checkPeak(226.1, 68.0, 11, spectrum, delta);
        checkPeak(227.1, 70.0, 12, spectrum, delta);
        checkPeak(228.1, 845.0, 13, spectrum, delta, nAnt(IonType.a, 1, 3, 0, new NumericMass(0.0), spectrum));
        checkPeak(229.1, 112.0, 14, spectrum, delta, nAnt(IonType.a, 1, 3, 1, new NumericMass(0.0), spectrum));
        checkPeak(243.1, 132.0, 15, spectrum, delta, nAnt(IonType.y, 2, 4, 0, new NumericMass(-64.0), spectrum));
        checkPeak(255.1, 59.0, 16, spectrum, delta);
        checkPeak(255.5, 60.0, 17, spectrum, delta);
        checkPeak(256.1, 6855.0, 18, spectrum, delta, nAnt(IonType.y, 1, 2, 0, new NumericMass(-18.0), spectrum), nAnt(IonType.b, 1, 3, 0, new NumericMass(0.0), spectrum));
        checkPeak(257.1, 959.0, 19, spectrum, delta, nAnt(IonType.y, 1, 2, 0, new NumericMass(-17.0), spectrum));
        checkPeak(258.1, 146.0, 20, spectrum, delta, nAnt(IonType.y, 1, 2, 1, new NumericMass(-17.0), spectrum));
        checkPeak(258.7, 49.0, 21, spectrum, delta);
        checkPeak(271.1, 180.0, 22, spectrum, delta);
        checkPeak(274.2, 258.0, 23, spectrum, delta, nAnt(IonType.y, 1, 2, 0, new NumericMass(0.0), spectrum));
        checkPeak(275.2, 59.0, 24, spectrum, delta, nAnt(IonType.y, 2, 4, 0, new NumericMass(0.0), spectrum));
        checkPeak(284.1, 96.0, 25, spectrum, delta, nAnt(IonType.b, 1, 4, 0, new NumericMass(-43.0), spectrum));
        checkPeak(285.2, 202.0, 26, spectrum, delta, nAnt(IonType.b, 1, 4, 1, new NumericMass(-43.0), spectrum));
        checkPeak(297.1, 82.0, 27, spectrum, delta);
        checkPeak(299.2, 151.0, 28, spectrum, delta, nAnt(IonType.a, 1, 4, 0, new NumericMass(0.0), spectrum), nAnt(IonType.b, 2, 8, 0, new NumericMass(0.0), spectrum));
        checkPeak(300.1, 121.0, 29, spectrum, delta, nAnt(IonType.b, 2, 8, 1, new NumericMass(0.0), spectrum));
        checkPeak(310.1, 92.0, 30, spectrum, delta, nAnt(IonType.b, 1, 4, 0, new NumericMass(-17.0), spectrum));
        checkPeak(311.2, 67.0, 31, spectrum, delta, nAnt(IonType.y, 2, 6, 0, new NumericMass(-82.0), spectrum));
        checkPeak(314.2, 76.0, 32, spectrum, delta);
        checkPeak(315.2, 66.0, 33, spectrum, delta, nAnt(IonType.y, 2, 5, 0, new NumericMass(-17.0), spectrum), nAnt(IonType.y, 2, 5, 0, new NumericMass(-18.0), spectrum));
        checkPeak(324.2, 65.0, 34, spectrum, delta, nAnt(IonType.y, 2, 5, 0, new NumericMass(0.0), spectrum));
        checkPeak(326.2, 87.0, 35, spectrum, delta);
        checkPeak(327.2, 10000.0, 36, spectrum, delta, nAnt(IonType.b, 1, 4, 0, new NumericMass(0.0), spectrum), nAnt(IonType.b, 2, 9, 0, new NumericMass(0.0), spectrum));
        checkPeak(327.7, 82.0, 37, spectrum, delta, nAnt(IonType.b, 1, 4, 0, new NumericMass(0.0), spectrum), nAnt(IonType.b, 2, 9, 0, new NumericMass(0.0), spectrum));
        checkPeak(328.2, 1420.0, 38, spectrum, delta, nAnt(IonType.b, 2, 9, 0, new NumericMass(0.0), spectrum));
        checkPeak(328.6, 84.0, 39, spectrum, delta);
        checkPeak(329.2, 266.0, 40, spectrum, delta, nAnt(IonType.y, 2, 6, 0, new NumericMass(-46.0), spectrum));
        checkPeak(330.2, 63.0, 41, spectrum, delta, nAnt(IonType.y, 2, 6, 0, new NumericMass(-44.0), spectrum), nAnt(IonType.y, 2, 6, 0, new NumericMass(-46.0), spectrum));
        checkPeak(340.2, 92.0, 42, spectrum, delta);
        checkPeak(342.2, 178.0, 43, spectrum, delta);
        checkPeak(352.7, 82.0, 44, spectrum, delta, nAnt(IonType.y, 2, 6, 0, new NumericMass(0.0), spectrum));
        checkPeak(353.2, 51.0, 45, spectrum, delta, nAnt(IonType.y, 2, 6, 1, new NumericMass(0.0), spectrum));
        checkPeak(356.2, 104.0, 46, spectrum, delta, nAnt(IonType.y, 2, 7, 0, new NumericMass(-64.0), spectrum));
        checkPeak(357.2, 353.0, 47, spectrum, delta, nAnt(IonType.y, 1, 3, 0, new NumericMass(-64.0), spectrum));
        checkPeak(358.2, 86.0, 48, spectrum, delta, nAnt(IonType.y, 1, 3, 1, new NumericMass(-64.0), spectrum));
        checkPeak(367.1, 160.0, 49, spectrum, delta, nAnt(IonType.y, 2, 7, 0, new NumericMass(-43.0), spectrum));
        checkPeak(368.2, 75.0, 50, spectrum, delta, nAnt(IonType.y, 2, 7, 1, new NumericMass(-43.0), spectrum));
        checkPeak(385.1, 143.0, 51, spectrum, delta, nAnt(IonType.y, 2, 8, 0, new NumericMass(-64.0), spectrum));
        checkPeak(397.2, 77.0, 52, spectrum, delta);
        checkPeak(398.2, 6178.0, 53, spectrum, delta, nAnt(IonType.b, 1, 5, 0, new NumericMass(0.0), spectrum));
        checkPeak(398.7, 98.0, 54, spectrum, delta, nAnt(IonType.b, 1, 5, 1, new NumericMass(0.0), spectrum));
        checkPeak(399.2, 1060.0, 55, spectrum, delta);
        checkPeak(400.2, 214.0, 56, spectrum, delta);
        checkPeak(404.2, 61.0, 57, spectrum, delta, nAnt(IonType.y, 1, 3, 0, new NumericMass(-17.0), spectrum));
        checkPeak(413.2, 153.0, 58, spectrum, delta);
        checkPeak(416.7, 44.0, 59, spectrum, delta, nAnt(IonType.y, 2, 8, 0, new NumericMass(0.0), spectrum));
        checkPeak(421.2, 220.0, 60, spectrum, delta, nAnt(IonType.y, 1, 3, 0, new NumericMass(0.0), spectrum));
        checkPeak(422.2, 53.0, 61, spectrum, delta, nAnt(IonType.y, 1, 3, 1, new NumericMass(0.0), spectrum));
        checkPeak(431.2, 49.0, 62, spectrum, delta, nAnt(IonType.b, 2, 11, 0, new NumericMass(-18.0), spectrum));
        checkPeak(438.2, 75.0, 63, spectrum, delta);
        checkPeak(452.2, 88.0, 64, spectrum, delta, nAnt(IonType.b, 1, 6, 0, new NumericMass(-17.0), spectrum), nAnt(IonType.y, 2, 9, 0, new NumericMass(0.0), spectrum));
        checkPeak(466.2, 80.0, 65, spectrum, delta);
        checkPeak(469.2, 1896.0, 66, spectrum, delta, nAnt(IonType.b, 1, 6, 0, new NumericMass(0.0), spectrum));
        checkPeak(470.2, 397.0, 67, spectrum, delta, nAnt(IonType.b, 1, 6, 1, new NumericMass(0.0), spectrum));
        checkPeak(471.3, 90.0, 68, spectrum, delta, nAnt(IonType.b, 1, 6, 1, new NumericMass(0.0), spectrum));
        checkPeak(473.2, 52.0, 69, spectrum, delta, nAnt(IonType.b, 2, 12, 0, new NumericMass(-82.0), spectrum));
        checkPeak(484.2, 195.0, 70, spectrum, delta);
        checkPeak(526.3, 1472.0, 71, spectrum, delta, nAnt(IonType.b, 1, 7, 0, new NumericMass(0.0), spectrum));
        checkPeak(527.3, 303.0, 72, spectrum, delta, nAnt(IonType.b, 1, 7, 1, new NumericMass(0.0), spectrum));
        checkPeak(528.3, 83.0, 73, spectrum, delta, nAnt(IonType.b, 1, 7, 1, new NumericMass(0.0), spectrum));
        checkPeak(541.3, 54.0, 74, spectrum, delta, nAnt(IonType.b, 2, 13, 0, new NumericMass(-44.0), spectrum), nAnt(IonType.b, 2, 13, 0, new NumericMass(-46.0), spectrum));
        checkPeak(550.3, 49.0, 75, spectrum, delta, nAnt(IonType.y, 1, 4, 0, new NumericMass(0.0), spectrum), nAnt(IonType.y, 2, 12, 0, new NumericMass(-17.0), spectrum));
        checkPeak(551.3, 40.0, 76, spectrum, delta, nAnt(IonType.y, 1, 4, 1, new NumericMass(0.0), spectrum));
        checkPeak(554.3, 47.0, 77, spectrum, delta, nAnt(IonType.b, 1, 8, 0, new NumericMass(-43.0), spectrum), nAnt(IonType.b, 2, 13, 0, new NumericMass(-18.0), spectrum));
        checkPeak(555.3, 88.0, 78, spectrum, delta, nAnt(IonType.b, 2, 13, 0, new NumericMass(-18.0), spectrum));
        checkPeak(556.3, 68.0, 79, spectrum, delta, nAnt(IonType.b, 2, 13, 1, new NumericMass(-18.0), spectrum));
        checkPeak(559.2, 46.0, 80, spectrum, delta, nAnt(IonType.y, 2, 12, 0, new NumericMass(0.0), spectrum));
        checkPeak(566.3, 101.0, 81, spectrum, delta);
        checkPeak(583.3, 1079.0, 82, spectrum, delta, nAnt(IonType.y, 1, 5, 0, new NumericMass(-64.0), spectrum));
        checkPeak(584.3, 295.0, 83, spectrum, delta, nAnt(IonType.y, 1, 5, 1, new NumericMass(-64.0), spectrum));
        checkPeak(585.3, 105.0, 84, spectrum, delta, nAnt(IonType.y, 2, 13, 0, new NumericMass(-17.0), spectrum), nAnt(IonType.y, 2, 13, 0, new NumericMass(-18.0), spectrum));
        checkPeak(586.3, 92.0, 85, spectrum, delta, nAnt(IonType.y, 2, 13, 0, new NumericMass(-17.0), spectrum));
        checkPeak(597.3, 199.0, 86, spectrum, delta, nAnt(IonType.b, 1, 8, 0, new NumericMass(0.0), spectrum));
        checkPeak(598.4, 83.0, 87, spectrum, delta, nAnt(IonType.b, 1, 8, 1, new NumericMass(0.0), spectrum));
        checkPeak(613.3, 125.0, 88, spectrum, delta);
        checkPeak(622.3, 75.0, 89, spectrum, delta, nAnt(IonType.y, 1, 6, 0, new NumericMass(-82.0), spectrum));
        checkPeak(623.3, 191.0, 90, spectrum, delta, nAnt(IonType.y, 1, 6, 1, new NumericMass(-82.0), spectrum));
        checkPeak(624.4, 60.0, 91, spectrum, delta, nAnt(IonType.y, 1, 6, 1, new NumericMass(-82.0), spectrum));
        checkPeak(630.3, 86.0, 92, spectrum, delta, nAnt(IonType.y, 1, 5, 0, new NumericMass(-17.0), spectrum));
        checkPeak(639.2, 77.0, 93, spectrum, delta);
        checkPeak(640.3, 2368.0, 94, spectrum, delta, nAnt(IonType.y, 1, 6, 0, new NumericMass(-64.0), spectrum));
        checkPeak(641.3, 602.0, 95, spectrum, delta, nAnt(IonType.p, 1, 14, 0, new NumericMass(-18.0), spectrum));
        checkPeak(641.8, 102.0, 96, spectrum, delta, nAnt(IonType.p, 1, 14, 0, new NumericMass(-18.0), spectrum));
        checkPeak(642.3, 169.0, 97, spectrum, delta, nAnt(IonType.p, 1, 14, 0, new NumericMass(-17.0), spectrum), nAnt(IonType.p, 1, 14, 0, new NumericMass(-18.0), spectrum));
        checkPeak(643.4, 69.0, 98, spectrum, delta, nAnt(IonType.p, 1, 14, 1, new NumericMass(-17.0), spectrum));
        checkPeak(647.3, 1025.0, 99, spectrum, delta, nAnt(IonType.y, 1, 5, 0, new NumericMass(0.0), spectrum));
        checkPeak(648.3, 272.0, 100, spectrum, delta, nAnt(IonType.y, 1, 5, 1, new NumericMass(0.0), spectrum));
        checkPeak(649.3, 106.0, 101, spectrum, delta, nAnt(IonType.y, 1, 5, 1, new NumericMass(0.0), spectrum));
        checkPeak(650.3, 143.0, 102, spectrum, delta, nAnt(IonType.p, 1, 14, 0, new NumericMass(0.0), spectrum));
        checkPeak(652.3, 205.0, 103, spectrum, delta);
        checkPeak(682.3, 81.0, 104, spectrum, delta);
        checkPeak(684.3, 62.0, 105, spectrum, delta);
        checkPeak(686.4, 66.0, 106, spectrum, delta, nAnt(IonType.y, 1, 6, 0, new NumericMass(-18.0), spectrum));
        checkPeak(687.3, 89.0, 107, spectrum, delta, nAnt(IonType.y, 1, 6, 0, new NumericMass(-17.0), spectrum));
        checkPeak(689.3, 42.0, 108, spectrum, delta);
        checkPeak(704.3, 2547.0, 109, spectrum, delta, nAnt(IonType.y, 1, 6, 0, new NumericMass(0.0), spectrum));
        checkPeak(705.3, 683.0, 110, spectrum, delta, nAnt(IonType.y, 1, 6, 1, new NumericMass(0.0), spectrum));
        checkPeak(705.8, 107.0, 111, spectrum, delta);
        checkPeak(706.4, 205.0, 112, spectrum, delta);
        checkPeak(711.4, 861.0, 113, spectrum, delta, nAnt(IonType.y, 1, 7, 0, new NumericMass(-64.0), spectrum));
        checkPeak(712.4, 290.0, 114, spectrum, delta, nAnt(IonType.y, 1, 7, 1, new NumericMass(-64.0), spectrum));
        checkPeak(713.5, 74.0, 115, spectrum, delta, nAnt(IonType.y, 1, 7, 1, new NumericMass(-64.0), spectrum));
        checkPeak(741.4, 152.0, 116, spectrum, delta);
        checkPeak(742.3, 42.0, 117, spectrum, delta);
        checkPeak(750.4, 49.0, 118, spectrum, delta, nAnt(IonType.y, 1, 8, 0, new NumericMass(-82.0), spectrum));
        checkPeak(751.4, 150.0, 119, spectrum, delta, nAnt(IonType.b, 1, 10, 0, new NumericMass(0.0), spectrum));
        checkPeak(752.4, 47.0, 120, spectrum, delta, nAnt(IonType.b, 1, 10, 1, new NumericMass(0.0), spectrum));
        checkPeak(767.7, 259.0, 121, spectrum, delta);
        checkPeak(768.4, 3565.0, 122, spectrum, delta, nAnt(IonType.y, 1, 8, 0, new NumericMass(-64.0), spectrum));
        checkPeak(769.4, 1135.0, 123, spectrum, delta, nAnt(IonType.y, 1, 8, 1, new NumericMass(-64.0), spectrum));
        checkPeak(770.3, 277.0, 124, spectrum, delta, nAnt(IonType.y, 1, 8, 1, new NumericMass(-64.0), spectrum));
        checkPeak(770.9, 44.0, 125, spectrum, delta);
        checkPeak(771.4, 53.0, 126, spectrum, delta);
        checkPeak(775.4, 676.0, 127, spectrum, delta, nAnt(IonType.y, 1, 7, 0, new NumericMass(0.0), spectrum));
        checkPeak(775.8, 55.0, 128, spectrum, delta, nAnt(IonType.y, 1, 7, 1, new NumericMass(0.0), spectrum));
        checkPeak(776.4, 210.0, 129, spectrum, delta);
        checkPeak(777.4, 95.0, 130, spectrum, delta);
        checkPeak(812.4, 89.0, 131, spectrum, delta);
        checkPeak(814.5, 60.0, 132, spectrum, delta, nAnt(IonType.y, 1, 8, 0, new NumericMass(-18.0), spectrum));
        checkPeak(815.3, 59.0, 133, spectrum, delta, nAnt(IonType.y, 1, 8, 0, new NumericMass(-17.0), spectrum));
        checkPeak(817.3, 41.0, 134, spectrum, delta);
        checkPeak(822.4, 82.0, 135, spectrum, delta);
        checkPeak(832.4, 2937.0, 136, spectrum, delta, nAnt(IonType.y, 1, 8, 0, new NumericMass(0.0), spectrum));
        checkPeak(833.4, 904.0, 137, spectrum, delta, nAnt(IonType.y, 1, 8, 1, new NumericMass(0.0), spectrum));
        checkPeak(834.4, 321.0, 138, spectrum, delta, nAnt(IonType.b, 1, 11, 0, new NumericMass(-46.0), spectrum));
        checkPeak(835.4, 101.0, 139, spectrum, delta, nAnt(IonType.b, 1, 11, 1, new NumericMass(-46.0), spectrum));
        checkPeak(839.4, 1993.0, 140, spectrum, delta, nAnt(IonType.y, 1, 9, 0, new NumericMass(-64.0), spectrum));
        checkPeak(840.4, 595.0, 141, spectrum, delta, nAnt(IonType.y, 1, 9, 1, new NumericMass(-64.0), spectrum));
        checkPeak(840.8, 238.0, 142, spectrum, delta);
        checkPeak(841.4, 148.0, 143, spectrum, delta);
        checkPeak(883.4, 58.0, 144, spectrum, delta);
        checkPeak(903.4, 1404.0, 145, spectrum, delta, nAnt(IonType.y, 1, 9, 0, new NumericMass(0.0), spectrum));
        checkPeak(904.4, 492.0, 146, spectrum, delta, nAnt(IonType.y, 1, 9, 1, new NumericMass(0.0), spectrum));
        checkPeak(905.5, 207.0, 147, spectrum, delta, nAnt(IonType.y, 1, 9, 1, new NumericMass(0.0), spectrum));
        checkPeak(910.5, 1183.0, 148, spectrum, delta, nAnt(IonType.y, 1, 10, 0, new NumericMass(-64.0), spectrum));
        checkPeak(911.5, 419.0, 149, spectrum, delta, nAnt(IonType.y, 1, 10, 1, new NumericMass(-64.0), spectrum));
        checkPeak(911.9, 56.0, 150, spectrum, delta);
        checkPeak(912.5, 103.0, 151, spectrum, delta);
        checkPeak(974.5, 797.0, 152, spectrum, delta, nAnt(IonType.y, 1, 10, 0, new NumericMass(0.0), spectrum));
        checkPeak(975.5, 239.0, 153, spectrum, delta, nAnt(IonType.y, 1, 10, 1, new NumericMass(0.0), spectrum));
        checkPeak(976.5, 123.0, 154, spectrum, delta, nAnt(IonType.y, 1, 10, 1, new NumericMass(0.0), spectrum));
        checkPeak(981.5, 396.0, 155, spectrum, delta, nAnt(IonType.y, 1, 11, 0, new NumericMass(-64.0), spectrum), nAnt(IonType.b, 1, 12, 0, new NumericMass(-46.0), spectrum));
        checkPeak(982.5, 178.0, 156, spectrum, delta, nAnt(IonType.y, 1, 11, 1, new NumericMass(-64.0), spectrum));
        checkPeak(982.9, 69.0, 157, spectrum, delta, nAnt(IonType.b, 1, 12, 0, new NumericMass(-44.0), spectrum));
        checkPeak(983.5, 64.0, 158, spectrum, delta, nAnt(IonType.b, 1, 12, 0, new NumericMass(-44.0), spectrum));
        checkPeak(1045.5, 283.0, 159, spectrum, delta, nAnt(IonType.y, 1, 11, 0, new NumericMass(0.0), spectrum));
        checkPeak(1046.6, 155.0, 160, spectrum, delta, nAnt(IonType.y, 1, 11, 1, new NumericMass(0.0), spectrum));
        Assert.assertFalse(reader.hasNext());
    }

    private LibraryPeakAnnotation nAnt(IonType ionType, int charge, int residueNumber, int isotopeCount, Mass massShift, LibrarySpectrum spectrum) {

        Peptide peptideFragment;
        if (ionType == IonType.p) {

            peptideFragment = spectrum.getPeptide().copy();
        } else {

            peptideFragment = spectrum.getPeptide().subSequence(ionType, residueNumber);
        }
        return new LibraryPeakAnnotation(0, 0, 0, Optional.of(new PeptideFragmentAnnotation.Builder(ionType, charge, peptideFragment).addC13(isotopeCount).setNeutralLoss(massShift).build()));
    }

	@Test
	public void testReadUnsortedPeaks() throws Exception {

		FileReader fr = new FileReader(new File(getClass().getResource("msp-unsorted_test.msp").getFile()));

		MspReader reader = new MspReader(fr, new URIBuilder("www.expasy.ch", "test").build(), PeakList.Precision.DOUBLE);
		reader.acceptUnsortedSpectra();

		//Spectrum 0
		LibrarySpectrum spectrum = reader.next();

        final FragmentAnnotationComparator<PeptideFragmentAnnotation> annotationComparator = FragmentAnnotationComparator.newInstance();
        spectrum.sortAnnotations(new Comparator<LibraryPeakAnnotation>() {
            @Override
            public int compare(LibraryPeakAnnotation a1, LibraryPeakAnnotation a2) {

                Optional<PeptideFragmentAnnotation> opt1 = a1.getOptFragmentAnnotation();
                Optional<PeptideFragmentAnnotation> opt2 = a2.getOptFragmentAnnotation();

                if(opt1.isPresent() && opt2.isPresent()) {

                    return annotationComparator.compare(opt1.get(), opt2.get());
                } else if(opt1.isPresent()) {

                    return -1;
                } else if(opt2.isPresent()) {

                    return 1;
                } else {

                    return 0;
                }
            }
        });

		checkPeaksSpectrum0(spectrum, 0.000001);
	}

	@Test(expected = IOException.class)
	public void testReadUnsortedPeaksNotAccepted() throws Exception {

		FileReader fr = new FileReader(new File(getClass().getResource("msp-unsorted_test.msp").getFile()));

		MspReader reader = new MspReader(fr, new URIBuilder("www.expasy.ch", "test").build(), PeakList.Precision.DOUBLE);

		//Spectrum 0
		reader.next();
	}

	private void checkPeaksSpectrum0(LibrarySpectrum spectrum, double delta) {

		Assert.assertEquals(182, spectrum.size());
		checkPeak(70.1, 88.0, 0, spectrum, delta, nAnt(IonType.i, 1, 1, 0, new NumericMass(0.0), spectrum), nAnt(IonType.i, 1, 1, 0, new NumericMass(0.0), spectrum));
		checkPeak(112.1, 45.0, 1, spectrum, delta, nAnt(IonType.i, 1, 1, 0, new NumericMass(0.0), spectrum));
		checkPeak(114.1, 47.0, 2, spectrum, delta, nAnt(IonType.b, 1, 1, 0, new NumericMass(0.0), spectrum));
		checkPeak(115.1, 119.0, 3, spectrum, delta);
		checkPeak(143.1, 215.0, 4, spectrum, delta);
		checkPeak(155.1, 70.0, 5, spectrum, delta);
		checkPeak(157.1, 102.0, 6, spectrum, delta, nAnt(IonType.y, 1, 1, 0, new NumericMass(-18.0), spectrum), nAnt(IonType.a, 1, 2, 0, new NumericMass(0.0), spectrum));
		checkPeak(158.1, 49.0, 7, spectrum, delta, nAnt(IonType.y, 1, 1, 0, new NumericMass(-17.0), spectrum));
		checkPeak(169.1, 89.0, 8, spectrum, delta);
		checkPeak(175.1, 543.0, 9, spectrum, delta, nAnt(IonType.y, 1, 1, 0, new NumericMass(0.0), spectrum));
		checkPeak(176.1, 49.0, 10, spectrum, delta, nAnt(IonType.y, 1, 1, 1, new NumericMass(0.0), spectrum));
		checkPeak(185.1, 1791.0, 11, spectrum, delta, nAnt(IonType.b, 1, 2, 0, new NumericMass(0.0), spectrum));
		checkPeak(186.1, 180.0, 12, spectrum, delta, nAnt(IonType.b, 1, 2, 1, new NumericMass(0.0), spectrum));
		checkPeak(200.1, 107.0, 13, spectrum, delta);
		checkPeak(214.1, 386.0, 14, spectrum, delta, nAnt(IonType.b, 2, 6, 0, new NumericMass(-43.0), spectrum));
		checkPeak(215.1, 65.0, 15, spectrum, delta, nAnt(IonType.b, 2, 6, 1, new NumericMass(-43.0), spectrum));
		checkPeak(226.1, 54.0, 16, spectrum, delta);
		checkPeak(227.1, 147.0, 17, spectrum, delta);
		checkPeak(228.1, 902.0, 18, spectrum, delta, nAnt(IonType.a, 1, 3, 0, new NumericMass(0.0), spectrum));
		checkPeak(229.1, 116.0, 19, spectrum, delta, nAnt(IonType.a, 1, 3, 1, new NumericMass(0.0), spectrum));
		checkPeak(231.1, 65.0, 20, spectrum, delta);
		checkPeak(240.1, 51.0, 21, spectrum, delta);
		checkPeak(243.1, 70.0, 22, spectrum, delta);
		checkPeak(244.1, 61.0, 23, spectrum, delta, nAnt(IonType.y, 2, 4, 0, new NumericMass(-46.0), spectrum));
		checkPeak(255.2, 74.0, 24, spectrum, delta);
		checkPeak(256.1, 7426.0, 25, spectrum, delta, nAnt(IonType.y, 1, 2, 0, new NumericMass(-18.0), spectrum), nAnt(IonType.b, 1, 3, 0, new NumericMass(0.0), spectrum));
		checkPeak(256.5, 417.0, 26, spectrum, delta, nAnt(IonType.y, 1, 2, 1, new NumericMass(-18.0), spectrum), nAnt(IonType.b, 1, 3, 1, new NumericMass(0.0), spectrum));
		checkPeak(256.8, 62.0, 27, spectrum, delta, nAnt(IonType.y, 1, 2, 0, new NumericMass(-17.0), spectrum));
		checkPeak(257.1, 1042.0, 28, spectrum, delta, nAnt(IonType.y, 1, 2, 0, new NumericMass(-17.0), spectrum));
		checkPeak(257.5, 80.0, 29, spectrum, delta, nAnt(IonType.y, 1, 2, 1, new NumericMass(-17.0), spectrum));
		checkPeak(258.1, 170.0, 30, spectrum, delta, nAnt(IonType.y, 2, 4, 0, new NumericMass(-18.0), spectrum));
		checkPeak(261.1, 52.0, 31, spectrum, delta);
		checkPeak(271.1, 148.0, 32, spectrum, delta);
		checkPeak(274.2, 257.0, 33, spectrum, delta, nAnt(IonType.y, 1, 2, 0, new NumericMass(0.0), spectrum));
		checkPeak(275.2, 43.0, 34, spectrum, delta, nAnt(IonType.y, 1, 2, 1, new NumericMass(0.0), spectrum));
		checkPeak(283.1, 54.0, 35, spectrum, delta);
		checkPeak(284.1, 276.0, 36, spectrum, delta, nAnt(IonType.b, 1, 4, 0, new NumericMass(-43.0), spectrum));
		checkPeak(285.1, 240.0, 37, spectrum, delta, nAnt(IonType.b, 1, 4, 1, new NumericMass(-43.0), spectrum));
		checkPeak(286.1, 51.0, 38, spectrum, delta, nAnt(IonType.b, 1, 4, 1, new NumericMass(-43.0), spectrum));
		checkPeak(297.1, 73.0, 39, spectrum, delta);
		checkPeak(299.2, 117.0, 40, spectrum, delta, nAnt(IonType.a, 1, 4, 0, new NumericMass(0.0), spectrum), nAnt(IonType.b, 2, 8, 0, new NumericMass(0.0), spectrum));
		checkPeak(300.1, 51.0, 41, spectrum, delta, nAnt(IonType.b, 2, 8, 1, new NumericMass(0.0), spectrum));
		checkPeak(301.1, 56.0, 42, spectrum, delta, nAnt(IonType.b, 2, 8, 1, new NumericMass(0.0), spectrum));
		checkPeak(309.1, 64.0, 43, spectrum, delta, nAnt(IonType.b, 1, 4, 0, new NumericMass(-18.0), spectrum));
		checkPeak(311.2, 52.0, 44, spectrum, delta);
		checkPeak(314.2, 94.0, 45, spectrum, delta);
		checkPeak(316.2, 59.0, 46, spectrum, delta, nAnt(IonType.y, 2, 5, 0, new NumericMass(0.0), spectrum));
		checkPeak(326.4, 80.0, 47, spectrum, delta);
		checkPeak(327.2, 10000.0, 48, spectrum, delta, nAnt(IonType.b, 1, 4, 0, new NumericMass(0.0), spectrum), nAnt(IonType.b, 2, 9, 0, new NumericMass(0.0), spectrum));
		checkPeak(328.2, 1407.0, 49, spectrum, delta, nAnt(IonType.b, 2, 9, 0, new NumericMass(0.0), spectrum));
		checkPeak(328.5, 64.0, 50, spectrum, delta);
		checkPeak(329.2, 216.0, 51, spectrum, delta);
		checkPeak(330.1, 77.0, 52, spectrum, delta);
		checkPeak(337.2, 66.0, 53, spectrum, delta);
		checkPeak(339.2, 65.0, 54, spectrum, delta);
		checkPeak(342.2, 129.0, 55, spectrum, delta);
		checkPeak(344.7, 48.0, 56, spectrum, delta, nAnt(IonType.y, 2, 6, 0, new NumericMass(0.0), spectrum));
		checkPeak(355.2, 75.0, 57, spectrum, delta, nAnt(IonType.b, 1, 5, 0, new NumericMass(-43.0), spectrum));
		checkPeak(356.2, 65.0, 58, spectrum, delta, nAnt(IonType.b, 1, 5, 1, new NumericMass(-43.0), spectrum));
		checkPeak(358.1, 213.0, 59, spectrum, delta, nAnt(IonType.y, 2, 7, 0, new NumericMass(-44.0), spectrum));
		checkPeak(359.1, 60.0, 60, spectrum, delta, nAnt(IonType.y, 2, 7, 0, new NumericMass(-43.0), spectrum));
		checkPeak(368.2, 53.0, 61, spectrum, delta);
		checkPeak(370.2, 52.0, 62, spectrum, delta, nAnt(IonType.a, 1, 5, 0, new NumericMass(0.0), spectrum));
		checkPeak(377.1, 24.0, 63, spectrum, delta);
		checkPeak(380.2, 71.0, 64, spectrum, delta, nAnt(IonType.b, 1, 5, 0, new NumericMass(-18.0), spectrum), nAnt(IonType.y, 2, 7, 0, new NumericMass(0.0), spectrum));
		checkPeak(385.2, 54.0, 65, spectrum, delta, nAnt(IonType.y, 2, 8, 0, new NumericMass(-46.0), spectrum));
		checkPeak(387.2, 59.0, 66, spectrum, delta, nAnt(IonType.y, 1, 3, 0, new NumericMass(-18.0), spectrum), nAnt(IonType.y, 2, 8, 0, new NumericMass(-43.0), spectrum));
		checkPeak(388.2, 165.0, 67, spectrum, delta, nAnt(IonType.y, 1, 3, 0, new NumericMass(-17.0), spectrum));
		checkPeak(394.2, 81.0, 68, spectrum, delta);
		checkPeak(397.2, 88.0, 69, spectrum, delta);
		checkPeak(397.8, 80.0, 70, spectrum, delta, nAnt(IonType.b, 1, 5, 0, new NumericMass(0.0), spectrum));
		checkPeak(398.2, 5544.0, 71, spectrum, delta, nAnt(IonType.b, 1, 5, 0, new NumericMass(0.0), spectrum));
		checkPeak(398.5, 79.0, 72, spectrum, delta, nAnt(IonType.b, 1, 5, 1, new NumericMass(0.0), spectrum));
		checkPeak(399.2, 1010.0, 73, spectrum, delta, nAnt(IonType.y, 2, 8, 0, new NumericMass(-18.0), spectrum));
		checkPeak(399.7, 76.0, 74, spectrum, delta, nAnt(IonType.y, 2, 8, 0, new NumericMass(-18.0), spectrum));
		checkPeak(400.2, 190.0, 75, spectrum, delta, nAnt(IonType.y, 2, 8, 0, new NumericMass(-17.0), spectrum), nAnt(IonType.y, 2, 8, 0, new NumericMass(-18.0), spectrum));
		checkPeak(405.2, 707.0, 76, spectrum, delta, nAnt(IonType.y, 1, 3, 0, new NumericMass(0.0), spectrum));
		checkPeak(406.2, 132.0, 77, spectrum, delta, nAnt(IonType.y, 1, 3, 1, new NumericMass(0.0), spectrum));
		checkPeak(407.2, 55.0, 78, spectrum, delta, nAnt(IonType.y, 1, 3, 1, new NumericMass(0.0), spectrum));
		checkPeak(408.7, 49.0, 79, spectrum, delta, nAnt(IonType.y, 2, 8, 0, new NumericMass(0.0), spectrum));
		checkPeak(410.2, 62.0, 80, spectrum, delta);
		checkPeak(412.2, 71.0, 81, spectrum, delta);
		checkPeak(413.2, 99.0, 82, spectrum, delta);
		checkPeak(415.2, 149.0, 83, spectrum, delta);
		checkPeak(429.2, 77.0, 84, spectrum, delta);
		checkPeak(438.2, 67.0, 85, spectrum, delta);
		checkPeak(445.2, 41.0, 86, spectrum, delta);
		checkPeak(449.2, 27.0, 87, spectrum, delta);
		checkPeak(450.2, 34.0, 88, spectrum, delta);
		checkPeak(457.2, 101.0, 89, spectrum, delta);
		checkPeak(465.2, 66.0, 90, spectrum, delta);
		checkPeak(466.2, 56.0, 91, spectrum, delta);
		checkPeak(467.2, 108.0, 92, spectrum, delta);
		checkPeak(468.2, 71.0, 93, spectrum, delta);
		checkPeak(469.2, 1544.0, 94, spectrum, delta, nAnt(IonType.b, 1, 6, 0, new NumericMass(0.0), spectrum));
		checkPeak(470.2, 336.0, 95, spectrum, delta, nAnt(IonType.y, 2, 10, 0, new NumericMass(-18.0), spectrum));
		checkPeak(471.2, 77.0, 96, spectrum, delta, nAnt(IonType.y, 2, 10, 0, new NumericMass(-17.0), spectrum), nAnt(IonType.y, 2, 10, 0, new NumericMass(-18.0), spectrum));
		checkPeak(483.2, 56.0, 97, spectrum, delta, nAnt(IonType.b, 1, 7, 0, new NumericMass(-43.0), spectrum), nAnt(IonType.b, 2, 12, 0, new NumericMass(-46.0), spectrum));
		checkPeak(486.2, 133.0, 98, spectrum, delta);
		checkPeak(487.2, 42.0, 99, spectrum, delta);
		checkPeak(496.2, 47.0, 100, spectrum, delta);
		checkPeak(508.3, 38.0, 101, spectrum, delta, nAnt(IonType.b, 1, 7, 0, new NumericMass(-18.0), spectrum));
		checkPeak(514.2, 94.0, 102, spectrum, delta);
		checkPeak(515.2, 55.0, 103, spectrum, delta, nAnt(IonType.y, 2, 11, 0, new NumericMass(0.0), spectrum));
		checkPeak(516.2, 44.0, 104, spectrum, delta, nAnt(IonType.y, 1, 4, 0, new NumericMass(-18.0), spectrum));
		checkPeak(525.2, 68.0, 105, spectrum, delta);
		checkPeak(526.2, 1164.0, 106, spectrum, delta, nAnt(IonType.b, 1, 7, 0, new NumericMass(0.0), spectrum));
		checkPeak(527.2, 291.0, 107, spectrum, delta, nAnt(IonType.b, 1, 7, 1, new NumericMass(0.0), spectrum));
		checkPeak(528.2, 77.0, 108, spectrum, delta, nAnt(IonType.b, 1, 7, 1, new NumericMass(0.0), spectrum));
		checkPeak(534.3, 60.0, 109, spectrum, delta, nAnt(IonType.y, 1, 4, 0, new NumericMass(0.0), spectrum), nAnt(IonType.b, 2, 13, 0, new NumericMass(-43.0), spectrum));
		checkPeak(538.3, 56.0, 110, spectrum, delta);
		checkPeak(543.2, 80.0, 111, spectrum, delta);
		checkPeak(544.2, 49.0, 112, spectrum, delta);
		checkPeak(554.3, 42.0, 113, spectrum, delta, nAnt(IonType.b, 1, 8, 0, new NumericMass(-43.0), spectrum));
		checkPeak(566.3, 43.0, 114, spectrum, delta);
		checkPeak(571.3, 41.0, 115, spectrum, delta);
		checkPeak(585.3, 46.0, 116, spectrum, delta, nAnt(IonType.y, 1, 5, 0, new NumericMass(-46.0), spectrum));
		checkPeak(596.3, 76.0, 117, spectrum, delta);
		checkPeak(597.3, 185.0, 118, spectrum, delta, nAnt(IonType.b, 1, 8, 0, new NumericMass(0.0), spectrum));
		checkPeak(598.3, 68.0, 119, spectrum, delta, nAnt(IonType.b, 1, 8, 1, new NumericMass(0.0), spectrum));
		checkPeak(614.3, 211.0, 120, spectrum, delta, nAnt(IonType.y, 1, 5, 0, new NumericMass(-17.0), spectrum));
		checkPeak(615.3, 69.0, 121, spectrum, delta, nAnt(IonType.y, 1, 5, 1, new NumericMass(-17.0), spectrum));
		checkPeak(624.3, 79.0, 122, spectrum, delta, nAnt(IonType.p, 1, 14, 0, new NumericMass(-36.0), spectrum));
		checkPeak(625.3, 53.0, 123, spectrum, delta, nAnt(IonType.p, 1, 14, 0, new NumericMass(-35.0), spectrum), nAnt(IonType.p, 1, 14, 0, new NumericMass(-36.0), spectrum));
		checkPeak(626.3, 39.0, 124, spectrum, delta, nAnt(IonType.p, 1, 14, 1, new NumericMass(-35.0), spectrum));
		checkPeak(631.3, 1278.0, 125, spectrum, delta, nAnt(IonType.y, 1, 5, 0, new NumericMass(0.0), spectrum));
		checkPeak(632.3, 325.0, 126, spectrum, delta, nAnt(IonType.y, 1, 5, 1, new NumericMass(0.0), spectrum));
		checkPeak(633.3, 124.0, 127, spectrum, delta, nAnt(IonType.p, 1, 14, 0, new NumericMass(-18.0), spectrum));
		checkPeak(633.8, 88.0, 128, spectrum, delta, nAnt(IonType.p, 1, 14, 0, new NumericMass(-18.0), spectrum));
		checkPeak(634.3, 84.0, 129, spectrum, delta, nAnt(IonType.p, 1, 14, 0, new NumericMass(-17.0), spectrum), nAnt(IonType.p, 1, 14, 0, new NumericMass(-18.0), spectrum));
		checkPeak(642.3, 126.0, 130, spectrum, delta, nAnt(IonType.y, 1, 6, 0, new NumericMass(-46.0), spectrum), nAnt(IonType.p, 1, 14, 0, new NumericMass(0.0), spectrum));
		checkPeak(654.3, 67.0, 131, spectrum, delta, nAnt(IonType.b, 1, 9, 0, new NumericMass(0.0), spectrum));
		checkPeak(670.3, 61.0, 132, spectrum, delta, nAnt(IonType.y, 1, 6, 0, new NumericMass(-18.0), spectrum));
		checkPeak(671.3, 321.0, 133, spectrum, delta, nAnt(IonType.y, 1, 6, 0, new NumericMass(-17.0), spectrum));
		checkPeak(672.3, 91.0, 134, spectrum, delta, nAnt(IonType.y, 1, 6, 1, new NumericMass(-17.0), spectrum));
		checkPeak(685.3, 60.0, 135, spectrum, delta);
		checkPeak(687.8, 72.0, 136, spectrum, delta, nAnt(IonType.y, 1, 6, 0, new NumericMass(0.0), spectrum));
		checkPeak(688.3, 3772.0, 137, spectrum, delta, nAnt(IonType.y, 1, 6, 0, new NumericMass(0.0), spectrum));
		checkPeak(688.8, 90.0, 138, spectrum, delta, nAnt(IonType.y, 1, 6, 1, new NumericMass(0.0), spectrum));
		checkPeak(689.3, 1010.0, 139, spectrum, delta);
		checkPeak(690.3, 383.0, 140, spectrum, delta);
		checkPeak(690.8, 60.0, 141, spectrum, delta);
		checkPeak(691.3, 93.0, 142, spectrum, delta);
		checkPeak(695.4, 40.0, 143, spectrum, delta);
		checkPeak(713.4, 49.0, 144, spectrum, delta, nAnt(IonType.y, 1, 7, 0, new NumericMass(-46.0), spectrum));
		checkPeak(742.4, 60.0, 145, spectrum, delta, nAnt(IonType.y, 1, 7, 0, new NumericMass(-17.0), spectrum));
		checkPeak(759.3, 1310.0, 146, spectrum, delta, nAnt(IonType.y, 1, 7, 0, new NumericMass(0.0), spectrum));
		checkPeak(760.3, 389.0, 147, spectrum, delta, nAnt(IonType.y, 1, 7, 1, new NumericMass(0.0), spectrum));
		checkPeak(761.3, 148.0, 148, spectrum, delta, nAnt(IonType.y, 1, 7, 1, new NumericMass(0.0), spectrum));
		checkPeak(781.3, 72.0, 149, spectrum, delta);
		checkPeak(782.4, 40.0, 150, spectrum, delta);
		checkPeak(798.4, 65.0, 151, spectrum, delta, nAnt(IonType.y, 1, 8, 0, new NumericMass(-18.0), spectrum));
		checkPeak(799.3, 249.0, 152, spectrum, delta, nAnt(IonType.y, 1, 8, 0, new NumericMass(-17.0), spectrum));
		checkPeak(800.4, 84.0, 153, spectrum, delta, nAnt(IonType.y, 1, 8, 1, new NumericMass(-17.0), spectrum));
		checkPeak(801.3, 50.0, 154, spectrum, delta, nAnt(IonType.y, 1, 8, 1, new NumericMass(-17.0), spectrum));
		checkPeak(815.1, 59.0, 155, spectrum, delta);
		checkPeak(815.8, 76.0, 156, spectrum, delta);
		checkPeak(816.4, 5688.0, 157, spectrum, delta, nAnt(IonType.y, 1, 8, 0, new NumericMass(0.0), spectrum));
		checkPeak(816.8, 74.0, 158, spectrum, delta, nAnt(IonType.y, 1, 8, 1, new NumericMass(0.0), spectrum));
		checkPeak(817.4, 1799.0, 159, spectrum, delta);
		checkPeak(817.9, 88.0, 160, spectrum, delta);
		checkPeak(818.4, 701.0, 161, spectrum, delta);
		checkPeak(819.4, 181.0, 162, spectrum, delta);
		checkPeak(869.5, 53.0, 163, spectrum, delta, nAnt(IonType.y, 1, 9, 0, new NumericMass(-18.0), spectrum));
		checkPeak(870.4, 88.0, 164, spectrum, delta, nAnt(IonType.y, 1, 9, 0, new NumericMass(-17.0), spectrum));
		checkPeak(871.5, 52.0, 165, spectrum, delta, nAnt(IonType.y, 1, 9, 1, new NumericMass(-17.0), spectrum));
		checkPeak(887.4, 3434.0, 166, spectrum, delta, nAnt(IonType.y, 1, 9, 0, new NumericMass(0.0), spectrum));
		checkPeak(888.4, 1172.0, 167, spectrum, delta, nAnt(IonType.y, 1, 9, 1, new NumericMass(0.0), spectrum));
		checkPeak(889.4, 403.0, 168, spectrum, delta, nAnt(IonType.y, 1, 9, 1, new NumericMass(0.0), spectrum));
		checkPeak(890.4, 130.0, 169, spectrum, delta, nAnt(IonType.y, 1, 9, 1, new NumericMass(0.0), spectrum));
		checkPeak(923.5, 41.0, 170, spectrum, delta);
		checkPeak(940.4, 48.0, 171, spectrum, delta, nAnt(IonType.y, 1, 10, 0, new NumericMass(-18.0), spectrum));
		checkPeak(941.4, 52.0, 172, spectrum, delta, nAnt(IonType.y, 1, 10, 0, new NumericMass(-17.0), spectrum));
		checkPeak(958.4, 2337.0, 173, spectrum, delta, nAnt(IonType.y, 1, 10, 0, new NumericMass(0.0), spectrum));
		checkPeak(959.4, 835.0, 174, spectrum, delta, nAnt(IonType.y, 1, 10, 1, new NumericMass(0.0), spectrum));
		checkPeak(960.4, 323.0, 175, spectrum, delta, nAnt(IonType.y, 1, 10, 1, new NumericMass(0.0), spectrum));
		checkPeak(961.4, 113.0, 176, spectrum, delta, nAnt(IonType.y, 1, 10, 1, new NumericMass(0.0), spectrum));
		checkPeak(1029.4, 790.0, 177, spectrum, delta, nAnt(IonType.y, 1, 11, 0, new NumericMass(0.0), spectrum));
		checkPeak(1030.4, 334.0, 178, spectrum, delta, nAnt(IonType.y, 1, 11, 1, new NumericMass(0.0), spectrum));
		checkPeak(1031.4, 143.0, 179, spectrum, delta, nAnt(IonType.y, 1, 11, 1, new NumericMass(0.0), spectrum));
		checkPeak(1031.9, 66.0, 180, spectrum, delta);
		checkPeak(1100.5, 80.0, 181, spectrum, delta, nAnt(IonType.y, 1, 12, 0, new NumericMass(0.0), spectrum));

	}
}
