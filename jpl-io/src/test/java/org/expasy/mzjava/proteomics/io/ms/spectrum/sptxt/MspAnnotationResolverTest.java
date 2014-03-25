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
package org.expasy.mzjava.proteomics.io.ms.spectrum.sptxt;

import com.google.common.base.Optional;
import org.expasy.mzjava.core.mol.NumericMass;
import org.expasy.mzjava.core.mol.polymer.pept.Peptide;
import org.expasy.mzjava.core.ms.spectrum.IonType;
import org.expasy.mzjava.core.ms.spectrum.annot.PepLibPeakAnnotation;
import org.expasy.mzjava.core.ms.spectrum.annot.PepFragAnnotation;
import org.junit.Assert;
import org.junit.Test;

import java.util.List;

/**
 * @author Oliver Horlacher
 * @version sqrt -1
 */
public class MspAnnotationResolverTest {

    @Test
    public void testResolveAnnotations1() throws Exception {

        MspAnnotationResolver annotationResolver = new MspAnnotationResolver();

        Peptide peptide = Peptide.parse("AAAAAAGAGPEMVR");
        List<PepLibPeakAnnotation> annotations = annotationResolver.resolveAnnotations("\"b6-43^2/0.48 20/20 0.9\"", peptide);
        Assert.assertEquals(new PepLibPeakAnnotation(0, 0, 0, Optional.of(new PepFragAnnotation.Builder(IonType.b, 2, Peptide.parse("AAAAAA")).setNeutralLoss(new NumericMass(-43)).build())), annotations.get(0));
    }

    @Test
    public void testResolveAnnotations2() throws Exception {

        MspAnnotationResolver annotationResolver = new MspAnnotationResolver();

        Peptide peptide = Peptide.parse("AAAAAAGAGPEMVR");
        List<PepLibPeakAnnotation> annotations = annotationResolver.resolveAnnotations("\"b6-43i^2/1.48 17/18 0.3\"", peptide);
        Assert.assertEquals(new PepLibPeakAnnotation(0, 0, 0, Optional.of(new PepFragAnnotation.Builder(IonType.b, 2, Peptide.parse("AAAAAA")).addC13(1).setNeutralLoss(new NumericMass(-43)).build())), annotations.get(0));
    }
}
