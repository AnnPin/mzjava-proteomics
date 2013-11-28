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

import com.google.common.base.Optional;
import org.expasy.jpl.core.mol.NumericMass;
import org.expasy.jpl.core.mol.modification.ModAttachment;
import org.expasy.jpl.core.mol.modification.ModificationResolver;
import org.expasy.jpl.core.mol.modification.unimod.UnimodManager;
import org.expasy.jpl.core.mol.modification.unimod.UnimodModificationResolver;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;
import org.expasy.jpl.core.ms.spectrum.IonType;
import org.expasy.jpl.core.ms.spectrum.LibrarySpectrum;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;
import org.expasy.jpl.core.ms.spectrum.annot.LibraryPeakAnnotation;
import org.junit.Assert;
import org.junit.Test;

/**
 * @author ohorlach
 * @version sqrt -1
 */
public class SptxtSpectrumBuilderTest {
    @Test
    public void testSetPeptideSequence() throws Exception {
        SptxtSpectrumBuilder spectrumBuilder = new SptxtSpectrumBuilder();

        spectrumBuilder.setPeptideSequence("PEPTIDE");
        spectrumBuilder.setPeptideSequence("PEPTIDE");

        try {

            spectrumBuilder.setPeptideSequence("FALSE");

        } catch (IllegalStateException e) {
            Assert.assertTrue(e.toString().contains("FALSE"));
            Assert.assertTrue(e.toString().contains("PEPTIDE"));
        }

    }

    @Test
    public void testBuild() throws Exception {
        SptxtSpectrumBuilder spectrumBuilder = new SptxtSpectrumBuilder();

        spectrumBuilder.setPeptideSequence("CAMYELVKVGHNLVGEVIR");
        spectrumBuilder.addMod(ModAttachment.N_TERM, "Acetyl");
        spectrumBuilder.addMod(3, "Phospho");

        spectrumBuilder.addPeak(416.1667,1004.0,"b6-46^2/-0.48,b10-18^3/0.99,b10-17^3/0.66");
        spectrumBuilder.addPeak(515.1667,949.5,"y14-17^3/-0.63,y14-18^3/-0.30,b13-82^3/-0.56");

        ModificationResolver modResolver = new UnimodModificationResolver();
        AnnotationResolver annotationResolver = new SpectraStAnnotationResolver();

        LibrarySpectrum spectrum = spectrumBuilder.build(PeakList.Precision.DOUBLE, modResolver, annotationResolver, false);

        Assert.assertEquals(spectrum.size(),2);
        Peptide peptide = Peptide.parsePeptide("(Acetyl)_CAMY(Phospho)EL");
        FragmentAnnotation fragAnnot1 = new FragmentAnnotation(IonType.b,2,peptide);
        fragAnnot1.setNeutralLoss(new NumericMass(-46.0));
        Assert.assertEquals(spectrum.getAnnotationsAt(0).get(0),new LibraryPeakAnnotation(0,0.0,0.0, Optional.of(fragAnnot1)));

        Assert.assertEquals(spectrum.getMzAt(0),416.1667,0.00001);
        Assert.assertEquals(spectrum.getIntensityAt(1),949.5,0.00001);

        Assert.assertTrue(spectrum.getPeptide().equals(Peptide.parsePeptide("(Acetyl)_CAMY(Phospho)ELVKVGHNLVGEVIR")));
        Assert.assertEquals(spectrum.getPeptide().getModificationsAt(3, ModAttachment.sideChainSet).get(0), UnimodManager.getModification("Phospho").get());
    }

}
