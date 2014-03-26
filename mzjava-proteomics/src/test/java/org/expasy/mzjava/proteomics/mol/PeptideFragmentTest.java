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
package org.expasy.mzjava.proteomics.mol;

import com.google.common.base.Optional;
import org.expasy.mzjava.proteomics.mol.modification.ModAttachment;
import org.expasy.mzjava.proteomics.mol.modification.Modification;
import org.expasy.mzjava.proteomics.mol.modification.ModificationResolver;
import org.expasy.mzjava.core.ms.spectrum.FragmentType;
import org.expasy.mzjava.core.ms.spectrum.IonType;
import org.junit.Assert;
import org.junit.Test;

import java.util.EnumSet;

import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.when;

/**
 * @author Oliver Horlacher
 * @version 1.0
 */
public class PeptideFragmentTest {

    @Test
    public void testForward() throws Exception {

        PeptideFragment fragment = PeptideFragment.parse("C", FragmentType.FORWARD);

        Assert.assertEquals(52.5118683512, fragment.calculateMz(IonType.b, 2), 0.000000001);
    }

    @Test
    public void testReverse() throws Exception {

        PeptideFragment fragment = PeptideFragment.parse("AS", FragmentType.REVERSE);
        Assert.assertEquals(89.04712954869996, fragment.calculateMz(IonType.y, 2), 0.000000001);
    }

    @Test
    public void testParseWithReslover() throws Exception {

        Modification modification = Modification.parseModification("p:HPO3");

        ModificationResolver modResolver = mock(ModificationResolver.class);
        when(modResolver.resolve("p")).thenReturn(Optional.of(modification));

        PeptideFragment fragment = PeptideFragment.parse("PEPS(p)IDE", FragmentType.FORWARD, modResolver);

        Assert.assertEquals(1, fragment.getModificationCount());
        Assert.assertEquals(modification, fragment.getModificationsAt(3, EnumSet.allOf(ModAttachment.class)).get(0));
        Assert.assertEquals(FragmentType.FORWARD, fragment.getFragmentType());
    }
}
