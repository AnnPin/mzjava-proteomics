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
package org.expasy.mzjava.proteomics.ms.fragment;

import org.expasy.mzjava.core.mol.Composition;
import org.expasy.mzjava.core.mol.Mass;
import org.expasy.mzjava.core.ms.spectrum.AnnotatedPeak;
import org.expasy.mzjava.core.ms.spectrum.FragmentType;
import org.expasy.mzjava.core.ms.spectrum.IonType;
import org.expasy.mzjava.proteomics.mol.AAMassCalculator;
import org.expasy.mzjava.proteomics.mol.AminoAcid;
import org.expasy.mzjava.proteomics.mol.Peptide;
import org.expasy.mzjava.proteomics.mol.PeptideFragment;
import org.expasy.mzjava.proteomics.mol.modification.ModAttachment;
import org.expasy.mzjava.proteomics.mol.modification.Modification;
import org.expasy.mzjava.proteomics.mol.modification.ModificationList;
import org.expasy.mzjava.proteomics.ms.spectrum.PepFragAnnotation;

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
public class PeptideModifNeutralLossPeakGenerator implements PeptidePeakGenerator<PepFragAnnotation> {

    private final Set<AminoAcid> affectedAA;
    private final Mass massShift;
    private final Set<IonType> ionTypes;
    private final double peakIntensity;
    private final Set<FragmentType> fragmentTypes;
    private final Mass modification;

    public PeptideModifNeutralLossPeakGenerator(Mass massShift, Mass modification, Set<AminoAcid> affectedAA, Set<IonType> ionTypes, double peakIntensity) {

        this.affectedAA = affectedAA;
        this.massShift = massShift;
        this.ionTypes = ionTypes;
        this.peakIntensity = peakIntensity;
        this.modification = modification;

        fragmentTypes = new HashSet<FragmentType>(ionTypes.size());
        for(IonType ionType : ionTypes) {

            fragmentTypes.add(ionType.getFragmentType());
        }
    }

    public static PeptideModifNeutralLossPeakGenerator newPhosphateLossGenerator(Set<IonType> ionTypes, double peakIntensity) {

        return new PeptideModifNeutralLossPeakGenerator(
                Composition.parseComposition("H-1P-1O-3"),
                Composition.parseComposition("HPO3"),
                EnumSet.of(AminoAcid.S, AminoAcid.T),
                ionTypes, peakIntensity);
    }

    public static PeptideModifNeutralLossPeakGenerator newPhosphoricAcidLossGenerator(Set<IonType> ionTypes, double peakIntensity) {

        return new PeptideModifNeutralLossPeakGenerator(Composition.parseComposition("H-3P-1O-4"),
                Composition.parseComposition("HPO3"),
                EnumSet.of(AminoAcid.S, AminoAcid.T),
                ionTypes, peakIntensity);
    }

    @Override
    public List<AnnotatedPeak<PepFragAnnotation>> generatePeaks(Peptide precursor, PeptideFragment fragment, int[] charges, List<AnnotatedPeak<PepFragAnnotation>> peaks) {

        checkNotNull(precursor);
        checkNotNull(fragment);
        checkNotNull(charges);
        checkArgument(!fragment.isEmpty(), "fragment has to have a size that is > 0");
        checkArgument(charges.length > 0, "to generate peaks the charges array has to have at leas one element");

        if(peaks == null) peaks = new ArrayList<AnnotatedPeak<PepFragAnnotation>>();

        int potentialLossCount = 0;
        int[] modIndexes = fragment.getModificationIndexes(ModAttachment.all);
        for(int i = 0; i < modIndexes.length; i++) {
            ModificationList modList = fragment.getModificationsAt(modIndexes[i],ModAttachment.all);

            for (Modification mod : modList) {
                if (mod.getMass().equals(modification)) {
                    potentialLossCount++;
                }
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
