package org.expasy.mzjava.proteomics.ms.fragment;

import com.google.common.collect.Lists;
import org.expasy.mzjava.core.mol.Composition;
import org.expasy.mzjava.core.mol.Mass;
import org.expasy.mzjava.core.ms.peaklist.PeakList;
import org.expasy.mzjava.core.ms.spectrum.IonType;
import org.expasy.mzjava.proteomics.mol.AminoAcid;
import org.expasy.mzjava.proteomics.ms.spectrum.PepFragAnnotation;

import java.util.EnumSet;
import java.util.List;
import java.util.Set;

/**
 * Creates custom made PeptideFragmenter instances
 *
 * @author Markus Muller
 * @version 0.0
 */
public class PeptideFragmenterFactory {

    private PeptideFragmenterFactory() {}

    public static PeptideFragmenter newSequestPeptideFragmenter() {

        Set<IonType> mainIonTypes = EnumSet.of(IonType.b, IonType.y);
        Set<IonType> bIonTypes = EnumSet.of(IonType.b);
        Mass waterLoss = Composition.parseComposition("H-2O-1");
        Mass ammoniumLoss = Composition.parseComposition("H-3N-1");
        Mass COLoss = Composition.parseComposition("C-1O-1");
        List<PeptidePeakGenerator<PepFragAnnotation>> peakGenerators = Lists.newArrayList();
        peakGenerators.add(new BackbonePeakGenerator(mainIonTypes, 50));
        peakGenerators.add(new PeptideNeutralLossPeakGenerator(waterLoss,
                EnumSet.of(AminoAcid.S, AminoAcid.T, AminoAcid.D, AminoAcid.E), mainIonTypes, 10.0));
        peakGenerators.add(new PeptideNeutralLossPeakGenerator(ammoniumLoss,
                EnumSet.of(AminoAcid.Q, AminoAcid.K, AminoAcid.R, AminoAcid.N), mainIonTypes, 10.0));
        peakGenerators.add(new PeptideNeutralLossPeakGenerator(COLoss,
                EnumSet.allOf(AminoAcid.class), bIonTypes, 10.0));

        return new PeptideFragmenter(peakGenerators, PeakList.Precision.DOUBLE);
    }
}
