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
package org.expasy.mzjava.proteomics.io.ms.spectrum;


import org.expasy.mzjava.core.ms.spectrasim.peakprocessor.PeakProcessorChain;
import org.expasy.mzjava.core.ms.spectrum.PeakList;
import org.expasy.mzjava.proteomics.ms.spectrum.PepLibPeakAnnotation;
import org.expasy.mzjava.proteomics.io.ms.spectrum.sptxt.SpectraStAnnotationResolver;
import org.expasy.mzjava.proteomics.io.ms.spectrum.sptxt.SpectraStCommentParser;

import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.io.Reader;
import java.net.URI;
import java.util.regex.Pattern;

/**
 * @author Oliver Horlacher
 *
 *  @version sqrt -1
 */
public class SptxtReader extends MsLibReader {

    public SptxtReader(File file, PeakList.Precision precision) throws IOException {

        this(new FileReader(file), file.toURI(), precision, new PeakProcessorChain<PepLibPeakAnnotation>());
    }

    public SptxtReader(File file, PeakList.Precision precision, PeakProcessorChain<PepLibPeakAnnotation> processorChain) throws IOException {

        this(new FileReader(file), file.toURI(), precision, processorChain);
    }

    public SptxtReader(Reader reader, final URI spectraSource, PeakList.Precision precision) throws IOException {

        this(reader, spectraSource, precision, new PeakProcessorChain<PepLibPeakAnnotation>());
    }

    public SptxtReader(Reader reader, final URI spectraSource, PeakList.Precision precision, PeakProcessorChain<PepLibPeakAnnotation> processorChain) throws IOException {

        super(reader, spectraSource, precision,
                new SpectraStCommentParser(), new SpectraStAnnotationResolver(),
                Pattern.compile("(\\d+\\.?\\d*)\\t(\\d+\\.?\\d*)\\t(.*)"),
                processorChain);
    }

}
