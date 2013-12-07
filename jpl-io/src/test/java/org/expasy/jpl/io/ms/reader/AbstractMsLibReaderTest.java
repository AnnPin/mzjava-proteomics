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

import org.expasy.jpl.core.mol.modification.unimod.UnimodModificationResolver;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;
import org.expasy.jpl.core.ms.spectrasim.peakprocessor.PeakProcessorChain;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.annot.LibraryPeakAnnotation;
import org.junit.Assert;
import org.junit.Test;
import org.mockito.Mockito;

import java.io.File;
import java.io.Reader;
import java.net.URI;

/**
 * @author ohorlach
 * @version sqrt -1
 */
public class AbstractMsLibReaderTest {

    @Test
    public void testParseMods() throws Exception {

        Reader reader = Mockito.mock(Reader.class);
        URI uri = new File("/here/is/file").toURI();
        AbstractMsLibReader msReader = new AbstractMsLibReader(reader, uri, PeakList.Precision.DOUBLE, true, new UnimodModificationResolver(), new PeakProcessorChain<LibraryPeakAnnotation>()) {
            @Override
            public String getPeakRegExp() {

                return "";
            }

            @Override
            public String getPeakNumberToken() {

                return "";
            }
        };

        Peptide peptide = msReader.parsePeptide("IYQYIQSR", "Mods=2/3,Y,Phospho/3,Y,Oxidation");

        Assert.assertEquals(Peptide.parsePeptide("IYQY(Phospho, Oxidation)IQSR"), peptide);
    }
}
