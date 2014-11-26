package org.expasy.mzjava.proteomics.ms.fragment;

import org.expasy.mzjava.core.mol.Composition;
import org.expasy.mzjava.core.mol.Mass;
import org.expasy.mzjava.core.ms.spectrum.AnnotatedPeak;
import org.expasy.mzjava.core.ms.spectrum.FragmentType;
import org.expasy.mzjava.core.ms.spectrum.IonType;
import org.expasy.mzjava.proteomics.mol.AminoAcid;
import org.expasy.mzjava.proteomics.mol.Peptide;
import org.expasy.mzjava.proteomics.mol.PeptideFragment;
import org.expasy.mzjava.proteomics.ms.spectrum.PepFragAnnotation;
import org.junit.Assert;
import org.junit.Test;

import java.util.EnumSet;
import java.util.List;
import java.util.Set;

/**
 * @author Markus Muller
 * @version 0.0
 */
public class PeptideModifNeutralLossPeakGeneratorTest {
    @Test
    public void testPhosphateLoss() throws Exception {

        Mass phophateLoss = Composition.parseComposition("H-1P-1O-3");
        Set<AminoAcid> aa = EnumSet.of(AminoAcid.S, AminoAcid.T);

        Peptide precursor = Peptide.parse("GGYDS(H1P1O3)PR");
        PeptideFragment fragment = PeptideFragment.parse("S(H1P1O3)PR", FragmentType.REVERSE);

        PeptideModifNeutralLossPeakGenerator peakGenerator =
                new PeptideModifNeutralLossPeakGenerator(phophateLoss, Composition.parseComposition("HPO3"),aa, EnumSet.of(IonType.y), 1);

        List<AnnotatedPeak<PepFragAnnotation>> peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(1, peaks.size());
        Assert.assertEquals(peaks.get(0).getMz(),fragment.calculateMz(IonType.y,1)-Composition.parseComposition("HPO3").getMolecularMass(),0.0000001);

        peakGenerator = new PeptideModifNeutralLossPeakGenerator(phophateLoss, Composition.parseComposition("HPO3"),aa, EnumSet.of(IonType.b), 1);

        peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(0, peaks.size());

        fragment = PeptideFragment.parse("GGYDS(H1P1O3)", FragmentType.FORWARD);

        peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(1, peaks.size());
        Assert.assertEquals(peaks.get(0).getMz(),fragment.calculateMz(IonType.b,1)-Composition.parseComposition("HPO3").getMolecularMass(),0.0000001);

        fragment = PeptideFragment.parse("GGY(H1P1O3)DS", FragmentType.FORWARD);

        peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(1, peaks.size());
        Assert.assertEquals(peaks.get(0).getMz(),fragment.calculateMz(IonType.b,1)-Composition.parseComposition("HPO3").getMolecularMass(),0.0000001);

        fragment = PeptideFragment.parse("GGY(H1P1O3)DS(H1P1O3)", FragmentType.FORWARD);

        peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(1, peaks.size());
        Assert.assertEquals(peaks.get(0).getMz(),fragment.calculateMz(IonType.b,1)-Composition.parseComposition("HPO3").getMolecularMass(),0.0000001);

        fragment = PeptideFragment.parse("GGY(H1P1O3)DS(H2C)", FragmentType.FORWARD);

        peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(1, peaks.size());
        Assert.assertEquals(peaks.get(0).getMz(),fragment.calculateMz(IonType.b,1)-Composition.parseComposition("HPO3").getMolecularMass(),0.0000001);

        fragment = PeptideFragment.parse("GGYDS", FragmentType.FORWARD);

        peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(0, peaks.size());

        fragment = PeptideFragment.parse("GGYDS(H2C)", FragmentType.FORWARD);

        peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(0, peaks.size());



        peakGenerator = new PeptideModifNeutralLossPeakGenerator(phophateLoss, Composition.parseComposition("HPO3"),aa, EnumSet.of(IonType.y), 1);

        fragment = PeptideFragment.parse("GGYDS(H1P1O3)", FragmentType.REVERSE);

        peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(1, peaks.size());
        Assert.assertEquals(peaks.get(0).getMz(),fragment.calculateMz(IonType.y,1)-Composition.parseComposition("HPO3").getMolecularMass(),0.0000001);

        fragment = PeptideFragment.parse("GGY(H1P1O3)DS", FragmentType.REVERSE);

        peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(1, peaks.size());
        Assert.assertEquals(peaks.get(0).getMz(),fragment.calculateMz(IonType.y,1)-Composition.parseComposition("HPO3").getMolecularMass(),0.0000001);

        fragment = PeptideFragment.parse("GGY(H1P1O3)DS(H1P1O3)", FragmentType.REVERSE);

        peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(1, peaks.size());
        Assert.assertEquals(peaks.get(0).getMz(),fragment.calculateMz(IonType.y,1)-Composition.parseComposition("HPO3").getMolecularMass(),0.0000001);

        fragment = PeptideFragment.parse("GGY(H1P1O3)DS(H2C)", FragmentType.REVERSE);

        peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(1, peaks.size());
        Assert.assertEquals(peaks.get(0).getMz(),fragment.calculateMz(IonType.y,1)-Composition.parseComposition("HPO3").getMolecularMass(),0.0000001);

        fragment = PeptideFragment.parse("GGYDS", FragmentType.REVERSE);

        peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(0, peaks.size());

        fragment = PeptideFragment.parse("GGYDS(H2C)", FragmentType.REVERSE);

        peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(0, peaks.size());

    }

    @Test
    public void testStaticMethods(){
        Mass phophateLoss = Composition.parseComposition("H-1P-1O-3");
        Mass phophoricAcidLoss = Composition.parseComposition("H-3P-1O-4");
        Set<AminoAcid> aa = EnumSet.of(AminoAcid.S, AminoAcid.T);

        Peptide precursor = Peptide.parse("GGYDS(H1P1O3)PR");
        PeptideFragment fragment = PeptideFragment.parse("S(H1P1O3)PR", FragmentType.REVERSE);

        PeptideModifNeutralLossPeakGenerator peakGenerator =
                new PeptideModifNeutralLossPeakGenerator(phophateLoss, Composition.parseComposition("HPO3"),aa, EnumSet.of(IonType.y), 1);

        List<AnnotatedPeak<PepFragAnnotation>> peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);

        peakGenerator = PeptideModifNeutralLossPeakGenerator.newPhosphateLossGenerator(EnumSet.of(IonType.y),1);

        List<AnnotatedPeak<PepFragAnnotation>> peaks2 = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(1, peaks.size());
        Assert.assertTrue(peaks.get(0).equals(peaks2.get(0)));

        peakGenerator =
                new PeptideModifNeutralLossPeakGenerator(phophoricAcidLoss, Composition.parseComposition("HPO3"),aa, EnumSet.of(IonType.y), 1);

        peaks = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);

        peakGenerator = PeptideModifNeutralLossPeakGenerator.newPhosphoricAcidLossGenerator(EnumSet.of(IonType.y),1);

        peaks2 = peakGenerator.generatePeaks(precursor, fragment, new int[]{1}, null);
        Assert.assertEquals(1, peaks.size());
        Assert.assertTrue(peaks.get(0).equals(peaks2.get(0)));

    }

    @Test
    public void testGetFragmentTypes() throws Exception {

        Mass phophateLoss = Composition.parseComposition("H-1P-1O-3");
        Set<AminoAcid> aa = EnumSet.of(AminoAcid.S, AminoAcid.T);
        Mass phosphate = Composition.parseComposition("HPO3");

        PeptideModifNeutralLossPeakGenerator peakGenerator = new PeptideModifNeutralLossPeakGenerator(phophateLoss, phosphate, aa, EnumSet.of(IonType.b), 1);
        Assert.assertEquals(EnumSet.of(FragmentType.FORWARD), peakGenerator.getFragmentTypes());

        peakGenerator = new PeptideModifNeutralLossPeakGenerator(phophateLoss, phosphate, aa, EnumSet.of(IonType.y), 1);
        Assert.assertEquals(EnumSet.of(FragmentType.REVERSE), peakGenerator.getFragmentTypes());

        peakGenerator = new PeptideModifNeutralLossPeakGenerator(phophateLoss, phosphate, aa, EnumSet.of(IonType.i), 1);
        Assert.assertEquals(EnumSet.of(FragmentType.MONOMER), peakGenerator.getFragmentTypes());

        peakGenerator = new PeptideModifNeutralLossPeakGenerator(phophateLoss, phosphate, aa, EnumSet.of(IonType.y, IonType.b), 1);
        Assert.assertEquals(EnumSet.of(FragmentType.REVERSE, FragmentType.FORWARD), peakGenerator.getFragmentTypes());
    }
}
