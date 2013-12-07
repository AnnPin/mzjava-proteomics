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


import org.expasy.jpl.core.mol.modification.ModificationResolver;
import org.expasy.jpl.core.mol.modification.unimod.UnimodModificationResolver;
import org.expasy.jpl.core.ms.spectrasim.peakprocessor.PeakProcessorChain;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.annot.LibraryPeakAnnotation;

import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.io.Reader;
import java.net.URI;


/**
 * Reader for {@code sptxt} format containing library of peptide ion
 * fragmentation annotated spectra.
 *
 * @author nikitin
 * @author ohorlach
 *
 * @version 1.0
 */
public final class SptxtReader extends AbstractMsLibReader {

    private static final String PEAK_WITH_ANNOT_REGEXP =
            PEAK_REAL_REAL_REGEXP + "\\s+\"?([^\\s]+).*$";

    public static final String NUMBER_PEAKS_TOKEN = "NumPeaks";

    public SptxtReader(File file, PeakList.Precision precision) throws IOException {

        this(new FileReader(file), file.toURI(), precision, true, new UnimodModificationResolver());
    }

    public SptxtReader(File file, PeakList.Precision precision, boolean fetchAnnotations, ModificationResolver modResolver) throws IOException {

        this(new FileReader(file), file.toURI(), precision, fetchAnnotations, modResolver);
    }

    public SptxtReader(File file, PeakList.Precision precision, boolean fetchAnnotations) throws IOException {

        this(new FileReader(file), file.toURI(), precision, fetchAnnotations, new UnimodModificationResolver());
    }

    public SptxtReader(Reader reader, URI spectraSource, PeakList.Precision precision) throws IOException {

        this(reader, spectraSource, precision, true, new UnimodModificationResolver());
    }

    public SptxtReader(Reader reader, URI spectraSource, PeakList.Precision precision, boolean fetchAnnotations) throws IOException {

        this(reader, spectraSource, precision, fetchAnnotations, new UnimodModificationResolver());
    }

    public SptxtReader(Reader reader, URI spectraSource, PeakList.Precision precision, boolean fetchAnnotations, ModificationResolver modResolver) throws IOException {

        super(reader, spectraSource, precision, fetchAnnotations, modResolver, new PeakProcessorChain<LibraryPeakAnnotation>());
    }

    @Override
    public String getPeakRegExp() {
        return PEAK_WITH_ANNOT_REGEXP;
    }

    @Override
    public String getPeakNumberToken() {
        return NUMBER_PEAKS_TOKEN;
    }
}
