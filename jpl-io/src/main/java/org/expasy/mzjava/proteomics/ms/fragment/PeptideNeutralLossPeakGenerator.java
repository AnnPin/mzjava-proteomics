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
package org.expasy.mzjava.proteomics.ms.fragment;

import org.expasy.mzjava.core.mol.AAMassCalculator;
import org.expasy.mzjava.core.mol.AminoAcid;
import org.expasy.mzjava.core.mol.Mass;
import org.expasy.mzjava.core.mol.chem.Composition;
import org.expasy.mzjava.core.mol.polymer.pept.Peptide;
import org.expasy.mzjava.core.mol.polymer.pept.PeptideFragment;
import org.expasy.mzjava.core.ms.spectrum.AnnotatedPeak;
import org.expasy.mzjava.core.ms.spectrum.FragmentType;
import org.expasy.mzjava.core.ms.spectrum.IonType;
import org.expasy.mzjava.core.ms.spectrum.annot.PepFragAnnotation;

import java.util.*;

import static com.google.common.base.Preconditions.checkArgument;
import static com.google.common.base.Preconditions.checkNotNull;

/**
 * Generates a neutral loss for a peptide fragment if the fragment contains one or more amino acids in
 * the affectedAA set.
 *
 * @author Oliver Horlacher
 * @version 1.0
 */
public class PeptideNeutralLossPeakGenerator implements PeptidePeakGenerator<PepFragAnnotation> {

    private final Set<AminoAcid> affectedAA;
    private final Mass massShift;
    private final Set<IonType> ionTypes;
    private final double peakIntensity;
    private final Set<FragmentType> fragmentTypes;

    public PeptideNeutralLossPeakGenerator(Mass massShift, Set<AminoAcid> affectedAA, Set<IonType> ionTypes, double peakIntensity) {

        this.affectedAA = affectedAA;
        this.massShift = massShift;
        this.ionTypes = ionTypes;
        this.peakIntensity = peakIntensity;

        fragmentTypes = new HashSet<FragmentType>(ionTypes.size());
        for(IonType ionType : ionTypes) {

            fragmentTypes.add(ionType.getFragmentType());
        }
    }

    public static PeptideNeutralLossPeakGenerator newWaterLossGenerator(Set<IonType> ionTypes, double peakIntensity) {

        return new PeptideNeutralLossPeakGenerator(Composition.parseComposition("H-2O-1"),
                EnumSet.of(AminoAcid.S, AminoAcid.T, AminoAcid.D, AminoAcid.E),
                ionTypes, peakIntensity);
    }

    public static PeptideNeutralLossPeakGenerator newAmmoniaLossGenerator(Set<IonType> ionTypes, double peakIntensity) {

        return new PeptideNeutralLossPeakGenerator(Composition.parseComposition("H-3N-1"),
                EnumSet.of(AminoAcid.Q, AminoAcid.K, AminoAcid.R, AminoAcid.N),
                ionTypes, peakIntensity);
    }

    @Override
    public List<AnnotatedPeak<PepFragAnnotation>> generatePeaks(Peptide precursor, PeptideFragment fragment, int[] charges, List<AnnotatedPeak<PepFragAnnotation>> peaks) {

        checkNotNull(precursor);
        checkNotNull(fragment);
        checkNotNull(charges);
        checkArgument(fragment.size() > 0, "fragment has to have a size that is > 0");
        checkArgument(charges.length > 0, "to generate peaks the charges array has to have at leas one element");

        if(peaks == null) peaks = new ArrayList<AnnotatedPeak<PepFragAnnotation>>();

        int potentialLossCount = 0;
        for(int i = 0; i < fragment.size(); i++) {

            if(affectedAA.contains(fragment.getSymbol(i))){

                potentialLossCount++;
            }
        }

        if(potentialLossCount > 0) {

            for(IonType ionType : ionTypes) {

                if (fragment.getFragmentType() == ionType.getFragmentType()) {

                    for (int charge : charges) {

                        double mz = AAMassCalculator.getInstance().calculateMz(fragment.calculateMass(ionType) + massShift.getMolecularMass(), charge, ionType);
                        PepFragAnnotation annotation = new PepFragAnnotation.Builder(ionType, charge, fragment).setNeutralLoss(massShift).build();

                        AnnotatedPeak<PepFragAnnotation> peak = new AnnotatedPeak<PepFragAnnotation>(mz, peakIntensity, charge, annotation);
                        peaks.add(peak);
                    }
                }
            }
        }

        return peaks;
    }

    @Override
    public Set<FragmentType> getFragmentTypes() {

        return fragmentTypes;
    }
}
