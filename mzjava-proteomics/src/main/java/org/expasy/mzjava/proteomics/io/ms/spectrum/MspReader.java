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
package org.expasy.mzjava.proteomics.io.ms.spectrum;

import org.expasy.mzjava.core.ms.peaklist.PeakList;
import org.expasy.mzjava.core.ms.peakprocessor.PeakProcessor;
import org.expasy.mzjava.core.ms.peakprocessor.PeakProcessorChain;
import org.expasy.mzjava.proteomics.io.ms.spectrum.msp.MspAnnotationResolver;
import org.expasy.mzjava.proteomics.io.ms.spectrum.msp.MspCommentParser;
import org.expasy.mzjava.proteomics.io.ms.spectrum.sptxt.AnnotationResolver;
import org.expasy.mzjava.proteomics.io.ms.spectrum.sptxt.SkipAnnotationResolver;
import org.expasy.mzjava.proteomics.ms.spectrum.PepLibPeakAnnotation;

import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.io.Reader;
import java.net.URI;

import static com.google.common.base.Preconditions.checkNotNull;

/**
 * @author Oliver Horlacher
 * @version sqrt -1
 */
public class MspReader extends MsLibReader {

//    public MspReader(File file, PeakList.Precision precision) throws IOException {
//
//        this(new FileReader(file), file.toURI(), precision, new PeakProcessorChain<PepLibPeakAnnotation>(), new MspAnnotationResolver());
//    }
//
//    public MspReader(File file, PeakList.Precision precision, PeakProcessorChain<PepLibPeakAnnotation> processorChain) throws IOException {
//
//        this(new FileReader(file), file.toURI(), precision, processorChain, new MspAnnotationResolver());
//    }
//
//    public MspReader(Reader reader, final URI spectraSource, PeakList.Precision precision) throws IOException {
//
//        this(reader, spectraSource, precision, new PeakProcessorChain<PepLibPeakAnnotation>(), new MspAnnotationResolver());
//    }

    private MspReader(Reader reader, final URI spectraSource, PeakList.Precision precision, PeakProcessorChain<PepLibPeakAnnotation> processorChain, AnnotationResolver annotationResolver) throws IOException {

        super(reader, spectraSource, precision, new MspCommentParser(), annotationResolver,
                processorChain);
    }

    public static SourceBuilder newBuilder(File file) throws IOException {

        return new Builder(new FileReader(file), file.toURI());
    }

    public static SourceBuilder newBuilder(Reader reader, URI source){

        return new Builder(reader, source);
    }

    public static interface SourceBuilder {

        SourceBuilder setPrecision(PeakList.Precision precision);

        EndBuilder ignoreAnnotations();

        AnnotationResolverBuilder configureAnnotations();

        EndBuilder useDefaultAnnotationResolver();

        PeakProcessorBuilder configurePeakProcessors();

        SourceBuilder acceptUnsortedSpectra();
    }

    public static interface PeakProcessorBuilder {

        PeakProcessorBuilder addPeakProcessor(PeakProcessor<PepLibPeakAnnotation, PepLibPeakAnnotation> peakProcessor);

        AnnotationResolverBuilder configureAnnotations();

        AnnotationResolverBuilder setPeakProcessorChain(PeakProcessorChain<PepLibPeakAnnotation> processorChain);

        EndBuilder ignoreAnnotations();
    }

    public static interface AnnotationResolverBuilder {

        EndBuilder ignoreAnnotations();

        EndBuilder setAnnotationResolver(AnnotationResolver annotationResolver);

        EndBuilder useDefaultAnnotationResolver();
    }

    public static interface EndBuilder {

        MspReader build() throws IOException;
    }

    private static class Builder implements SourceBuilder, PeakProcessorBuilder, AnnotationResolverBuilder, EndBuilder {

        private final Reader reader;
        private final URI source;
        private PeakList.Precision precision = PeakList.Precision.DOUBLE;
        private PeakProcessorChain<PepLibPeakAnnotation> processorChain;
        private AnnotationResolver annotationResolver = new SkipAnnotationResolver();
        private boolean acceptUnsortedSpectra = false;

        private Builder(Reader reader, URI source) {

            this.reader = reader;
            this.source = source;
        }

        @Override
        public SourceBuilder acceptUnsortedSpectra() {

            acceptUnsortedSpectra = true;
            return this;
        }

        @Override
        public SourceBuilder setPrecision(PeakList.Precision precision) {

            this.precision = precision;
            return this;
        }

        @Override
        public AnnotationResolverBuilder setPeakProcessorChain(PeakProcessorChain<PepLibPeakAnnotation> processorChain) {

            checkNotNull(processorChain);
            this.processorChain = processorChain;
            return this;
        }

        @Override
        public EndBuilder ignoreAnnotations() {

            return this;
        }

        @Override
        public PeakProcessorBuilder configurePeakProcessors() {

            return this;
        }

        @Override
        public PeakProcessorBuilder addPeakProcessor(PeakProcessor<PepLibPeakAnnotation, PepLibPeakAnnotation> peakProcessor) {

            if(processorChain == null)
                processorChain = new PeakProcessorChain<PepLibPeakAnnotation>();

            processorChain.add(peakProcessor);
            return this;
        }

        @Override
        public AnnotationResolverBuilder configureAnnotations() {

            return this;
        }

        @Override
        public EndBuilder setAnnotationResolver(AnnotationResolver annotationResolver) {

            checkNotNull(annotationResolver);
            this.annotationResolver = annotationResolver;
            return this;
        }

        @Override
        public EndBuilder useDefaultAnnotationResolver() {

            annotationResolver = new MspAnnotationResolver();
            return this;
        }

        @Override
        public MspReader build() throws IOException {

            if(processorChain == null)
                processorChain = new PeakProcessorChain<PepLibPeakAnnotation>();

            MspReader mspReader = new MspReader(reader, source, precision, processorChain, annotationResolver);
            if(acceptUnsortedSpectra)
                mspReader.acceptUnsortedSpectra();

            return mspReader;
        }
    }
}
