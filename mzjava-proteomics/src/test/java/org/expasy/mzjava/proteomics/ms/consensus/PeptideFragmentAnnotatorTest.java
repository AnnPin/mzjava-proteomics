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
package org.expasy.mzjava.proteomics.ms.consensus;

import org.expasy.mzjava.core.mol.Composition;
import org.expasy.mzjava.core.mol.Mass;
import org.expasy.mzjava.core.ms.AbsoluteTolerance;
import org.expasy.mzjava.core.ms.peaklist.PeakList;
import org.expasy.mzjava.core.ms.spectrum.IonType;
import org.expasy.mzjava.proteomics.mol.AminoAcid;
import org.expasy.mzjava.proteomics.mol.Peptide;
import org.expasy.mzjava.proteomics.ms.fragment.BackbonePeakGenerator;
import org.expasy.mzjava.proteomics.ms.fragment.PeptideFragmenter;
import org.expasy.mzjava.proteomics.ms.fragment.PeptideNeutralLossPeakGenerator;
import org.expasy.mzjava.proteomics.ms.fragment.PeptidePeakGenerator;
import org.expasy.mzjava.proteomics.ms.spectrum.PepFragAnnotation;
import org.expasy.mzjava.proteomics.ms.spectrum.PepLibPeakAnnotation;
import org.expasy.mzjava.proteomics.ms.spectrum.PeptideSpectrum;
import org.junit.Assert;
import org.junit.Test;

import java.util.*;

/**
 * @author Oliver Horlacher
 * @version sqrt -1
 */
public class PeptideFragmentAnnotatorTest {


    @Test
    public void test() throws Exception {

        List<PeptidePeakGenerator<PepFragAnnotation>> peakGeneratorList = new ArrayList<PeptidePeakGenerator<PepFragAnnotation>>();
        peakGeneratorList.add(new BackbonePeakGenerator(EnumSet.of(IonType.a, IonType.b, IonType.y), 10));
        Mass waterLoss = Composition.parseComposition("H-2O-1");
        Set<AminoAcid> aa = EnumSet.of(AminoAcid.S, AminoAcid.T, AminoAcid.D, AminoAcid.E);
        Set<IonType> ions = EnumSet.of(IonType.b, IonType.y);
        peakGeneratorList.add(new PeptideNeutralLossPeakGenerator(waterLoss, aa, ions, 5));

        Peptide peptide = Peptide.parse("CERV");
        PeptideSpectrum theoreticalSpectrum = new PeptideFragmenter(peakGeneratorList, PeakList.Precision.DOUBLE).fragment(peptide, 2, new int[]{1});

        Set<UUID> memberIds = new HashSet<UUID>();
        memberIds.add(UUID.randomUUID());
        PeptideConsensusSpectrum consensus = new PeptideConsensusSpectrum(peptide,memberIds);

        PeptideFragmentAnnotator sink = new PeptideFragmentAnnotator(new AbsoluteTolerance(0.5),consensus,theoreticalSpectrum);

        PeptideConsensusSpectrumPeakFilter peakFilter = new PeptideConsensusSpectrumPeakFilter(consensus,0.0,1);
        sink.setSink(peakFilter);

        sink.start(20);

        sink.processPeak(104.02, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//b1
        sink.processPeak(118.09, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//y1
        sink.processPeak(205.06, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//a2
        sink.processPeak(215.05, 5.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//b2-18.011

        sink.processPeak(233.06, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//b2
        sink.processPeak(274.19, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//y2
        sink.processPeak(371.15, 5.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	    //b3-18.011
        sink.processPeak(385.22, 5.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	    //y3-18.011
        sink.processPeak(389.16, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//b3
        sink.processPeak(403.23, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//y3

        sink.end();

        PeptideConsensusSpectrum peptideConsensusSpectrum = sink.getLibSpectrum();

        Assert.assertEquals(10, peptideConsensusSpectrum.size());

        checkAnnotation(IonType.b, 1, 1, Mass.ZERO, peptideConsensusSpectrum.getAnnotations(0), peptideConsensusSpectrum);
        checkAnnotation(IonType.y, 1, 1, Mass.ZERO, peptideConsensusSpectrum.getAnnotations(1), peptideConsensusSpectrum);
        checkAnnotation(IonType.a, 2, 1, Mass.ZERO, peptideConsensusSpectrum.getAnnotations(2), peptideConsensusSpectrum);
        checkAnnotation(IonType.b, 2, 1, waterLoss, peptideConsensusSpectrum.getAnnotations(3), peptideConsensusSpectrum);
        checkAnnotation(IonType.b, 2, 1, Mass.ZERO, peptideConsensusSpectrum.getAnnotations(4), peptideConsensusSpectrum);
        checkAnnotation(IonType.y, 2, 1, Mass.ZERO, peptideConsensusSpectrum.getAnnotations(5), peptideConsensusSpectrum);
        checkAnnotation(IonType.b, 3, 1, waterLoss, peptideConsensusSpectrum.getAnnotations(6), peptideConsensusSpectrum);
        checkAnnotation(IonType.y, 3, 1, waterLoss, peptideConsensusSpectrum.getAnnotations(7), peptideConsensusSpectrum);
        checkAnnotation(IonType.b, 3, 1, Mass.ZERO, peptideConsensusSpectrum.getAnnotations(8), peptideConsensusSpectrum);
        checkAnnotation(IonType.y, 3, 1, Mass.ZERO, peptideConsensusSpectrum.getAnnotations(9), peptideConsensusSpectrum);
    }

    @Test(timeout = 2000)
    public void test2() throws Exception {

        List<PeptidePeakGenerator<PepFragAnnotation>> peakGeneratorList = new ArrayList<PeptidePeakGenerator<PepFragAnnotation>>();
        peakGeneratorList.add(new BackbonePeakGenerator(EnumSet.of(IonType.a, IonType.b, IonType.y), 10));
        Mass waterLoss = Composition.parseComposition("H-2O-1");
        Set<AminoAcid> aa = EnumSet.of(AminoAcid.S, AminoAcid.T, AminoAcid.D, AminoAcid.E);
        Set<IonType> ions = EnumSet.of(IonType.b, IonType.y);
        peakGeneratorList.add(new PeptideNeutralLossPeakGenerator(waterLoss, aa, ions, 5));

        Peptide peptide = Peptide.parse("CERV");
        PeptideSpectrum theoreticalSpectrum = new PeptideFragmenter(peakGeneratorList, PeakList.Precision.DOUBLE).fragment(peptide, 2, new int[]{1});

        Set<UUID> memberIds = new HashSet<UUID>();
        memberIds.add(UUID.randomUUID());
        memberIds.add(UUID.randomUUID());
        memberIds.add(UUID.randomUUID());
        memberIds.add(UUID.randomUUID());
        memberIds.add(UUID.randomUUID());
        PeptideConsensusSpectrum consensus = new PeptideConsensusSpectrum(peptide,memberIds);

        PeptideFragmentAnnotator sink = new PeptideFragmentAnnotator(new AbsoluteTolerance(0.5),consensus,theoreticalSpectrum);

        PeptideConsensusSpectrumPeakFilter peakFilter = new PeptideConsensusSpectrumPeakFilter(consensus,0.0,2);
        sink.setSink(peakFilter);

        sink.processPeak(103.50, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//unknown
        sink.processPeak(104.02, 10.0, Collections.singletonList(new PepLibPeakAnnotation(1, 0, 0)));	//b1
        sink.processPeak(104.60, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//unknown
        sink.processPeak(371.15,  5.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//b3-18.011
        sink.processPeak(371.65, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//unknown
        sink.processPeak(389.16, 10.0, Collections.singletonList(new PepLibPeakAnnotation(1, 0, 0)));	//b3
        sink.processPeak(402.63, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//unknown
        sink.processPeak(403.23, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//y3
        sink.processPeak(457.23, 10.0, Collections.singletonList(new PepLibPeakAnnotation(1, 0, 0)));	//unknown

        sink.end();

        PeptideConsensusSpectrum peptideConsensusSpectrum = sink.getLibSpectrum();

        Assert.assertEquals(8, peptideConsensusSpectrum.size());

        Assert.assertEquals(false, peptideConsensusSpectrum.getAnnotations(0).get(0).getOptFragmentAnnotation().isPresent());
        checkAnnotation(IonType.b, 1, 1, Mass.ZERO, peptideConsensusSpectrum.getAnnotations(1), peptideConsensusSpectrum);
        Assert.assertEquals(false, peptideConsensusSpectrum.getAnnotations(2).get(0).getOptFragmentAnnotation().isPresent());
        checkAnnotation(IonType.b, 3, 1, waterLoss, peptideConsensusSpectrum.getAnnotations(3), peptideConsensusSpectrum);
        Assert.assertEquals(false, peptideConsensusSpectrum.getAnnotations(4).get(0).getOptFragmentAnnotation().isPresent());
        checkAnnotation(IonType.b, 3, 1, Mass.ZERO, peptideConsensusSpectrum.getAnnotations(5), peptideConsensusSpectrum);
        Assert.assertEquals(false, peptideConsensusSpectrum.getAnnotations(6).get(0).getOptFragmentAnnotation().isPresent());
        checkAnnotation(IonType.y, 3, 1, Mass.ZERO, peptideConsensusSpectrum.getAnnotations(7), peptideConsensusSpectrum);
    }

    public void test3() throws Exception {

        List<PeptidePeakGenerator<PepFragAnnotation>> peakGeneratorList = new ArrayList<PeptidePeakGenerator<PepFragAnnotation>>();
        peakGeneratorList.add(new BackbonePeakGenerator(EnumSet.of(IonType.a, IonType.b, IonType.y), 10));
        Mass waterLoss = Composition.parseComposition("H-2O-1");
        Set<AminoAcid> aa = EnumSet.of(AminoAcid.S, AminoAcid.T, AminoAcid.D, AminoAcid.E);
        Set<IonType> ions = EnumSet.of(IonType.b, IonType.y);
        peakGeneratorList.add(new PeptideNeutralLossPeakGenerator(waterLoss, aa, ions, 5));

        Peptide peptide = Peptide.parse("CERV");
        PeptideSpectrum theoreticalSpectrum = new PeptideFragmenter(peakGeneratorList, PeakList.Precision.DOUBLE).fragment(peptide, 2, new int[]{1});

        Set<UUID> memberIds = new HashSet<UUID>();
        memberIds.add(UUID.randomUUID());
        PeptideConsensusSpectrum consensus = new PeptideConsensusSpectrum(peptide,memberIds);

        PeptideFragmentAnnotator sink = new PeptideFragmentAnnotator(new AbsoluteTolerance(0.5),consensus,theoreticalSpectrum);

        PeptideConsensusSpectrumPeakFilter peakFilter = new PeptideConsensusSpectrumPeakFilter(consensus,0.0,2);
        sink.setSink(peakFilter);

        sink.processPeak(103.50, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//unknown
        sink.processPeak(104.02, 10.0, Collections.singletonList(new PepLibPeakAnnotation(1, 0, 0)));	//b1
        sink.processPeak(104.60, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//unknown
        sink.processPeak(371.15,  5.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//b3-18.011
        sink.processPeak(371.65, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//unknown
        sink.processPeak(389.16, 10.0, Collections.singletonList(new PepLibPeakAnnotation(1, 0, 0)));	//b3
        sink.processPeak(402.63, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//unknown
        sink.processPeak(403.23, 10.0, Collections.singletonList(new PepLibPeakAnnotation(10, 0, 0)));	//y3
        sink.processPeak(457.23, 10.0, Collections.singletonList(new PepLibPeakAnnotation(1, 0, 0)));	//unknown

        sink.end();

        PeptideConsensusSpectrum peptideConsensusSpectrum = sink.getLibSpectrum();

        Assert.assertEquals(9, peptideConsensusSpectrum.size());

        Assert.assertEquals(false, peptideConsensusSpectrum.getAnnotations(0).get(0).getOptFragmentAnnotation().isPresent());
        checkAnnotation(IonType.b, 1, 1, Mass.ZERO, peptideConsensusSpectrum.getAnnotations(1), peptideConsensusSpectrum);
        Assert.assertEquals(false, peptideConsensusSpectrum.getAnnotations(2).get(0).getOptFragmentAnnotation().isPresent());
        checkAnnotation(IonType.b, 3, 1, waterLoss, peptideConsensusSpectrum.getAnnotations(3), peptideConsensusSpectrum);
        Assert.assertEquals(false, peptideConsensusSpectrum.getAnnotations(4).get(0).getOptFragmentAnnotation().isPresent());
        checkAnnotation(IonType.b, 3, 1, Mass.ZERO, peptideConsensusSpectrum.getAnnotations(5), peptideConsensusSpectrum);
        Assert.assertEquals(false, peptideConsensusSpectrum.getAnnotations(6).get(0).getOptFragmentAnnotation().isPresent());
        checkAnnotation(IonType.y, 3, 1, Mass.ZERO, peptideConsensusSpectrum.getAnnotations(7), peptideConsensusSpectrum);
    }

    private void checkAnnotation(IonType expectedIonType, int expectedResidueNumber, int expectedCharge, Mass expectedNeutralLoss, List<PepLibPeakAnnotation> actual, PeptideConsensusSpectrum peptideConsensusSpectrum) {

        Assert.assertEquals(1, actual.size());
        PepFragAnnotation actualAnnotation = actual.get(0).getOptFragmentAnnotation().get();

        Assert.assertEquals(expectedIonType, actualAnnotation.getIonType());
        Assert.assertEquals(peptideConsensusSpectrum.getPeptide().subSequence(expectedIonType, expectedResidueNumber), peptideConsensusSpectrum.getPeptide().subSequence(expectedIonType, expectedResidueNumber));
        Assert.assertEquals(expectedCharge, actualAnnotation.getCharge());
        Assert.assertEquals(expectedNeutralLoss, actualAnnotation.getNeutralLoss());
    }

}
