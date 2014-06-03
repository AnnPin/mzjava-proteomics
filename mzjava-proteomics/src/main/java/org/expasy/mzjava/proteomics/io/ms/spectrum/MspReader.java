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
 * An IterativeReader that can read nist msp files. See http://peptide.nist.gov/
 *
 * @author Oliver Horlacher
 * @version sqrt -1
 */
public class MspReader extends MsLibReader {

    private MspReader(Reader reader, final URI spectraSource, PeakList.Precision precision, PeakProcessorChain<PepLibPeakAnnotation> processorChain, AnnotationResolver annotationResolver) throws IOException {

        super(reader, spectraSource, precision, new MspCommentParser(), annotationResolver,
                processorChain);
    }

    /**
     * Factory method to create a Builder for creating a MspReader to read an msp file from <code>file</code>
     *
     * @param file the file that is to be read
     * @return the new Builder
     * @throws IOException
     */
    public static SourceBuilder newBuilder(File file) throws IOException {

        return new Builder(new FileReader(file), file.toURI());
    }

    /**
     * Factory method to create a Builder for creating a MspReader to read an msp file from the <code>reader</code>
     *
     * @param reader the reader that is to be read
     * @param source the source of the spectra
     * @return the new Builder
     */
    public static SourceBuilder newBuilder(Reader reader, URI source) {

        return new Builder(reader, source);
    }

    /**
     * Fluent interface for configuring the MspReader,
     */
    public interface SourceBuilder {

        /**
         * Set the precision of the Spectra that the MspReader will read
         *
         * @param precision the precision
         * @return this builder
         */
        SourceBuilder setPrecision(PeakList.Precision precision);

        /**
         * Configure the MspReader to accept msp files that contain unsorted peaks
         *
         * @return this builder
         */
        SourceBuilder acceptUnsortedSpectra();

        /**
         * Configure the MspReader to not read annotations
         *
         * @return this builder
         */
        EndBuilder ignoreAnnotations();

        /**
         * Return the fluent interface that allows the annotation reading to be configured
         *
         * @return this builder
         */
        AnnotationResolverBuilder configureAnnotations();

        /**
         * Configure the MspReader to read annotations using the default MspAnnotationResolver
         *
         * @return this builder
         */
        EndBuilder useDefaultAnnotationResolver();

        /**
         * Return the fluent interface that allows the peak processing that the MspReader performs to
         * be configured.
         *
         * @return this builder
         */
        PeakProcessorBuilder configurePeakProcessors();
    }

    /**
     * Fluent interface to configure the peak processing the the MspReader performs
     */
    public interface PeakProcessorBuilder {

        /**
         * Add a peak processor
         *
         * @param peakProcessor the peak processor to add
         * @return this builder
         */
        PeakProcessorBuilder addPeakProcessor(PeakProcessor<PepLibPeakAnnotation, PepLibPeakAnnotation> peakProcessor);

        /**
         * Finish with configuring the peak processing and configure the annotation reading
         * @return this builder
         */
        AnnotationResolverBuilder configureAnnotations();

        /**
         * Configure the MspReader to read annotations using the default MspAnnotationResolver
         *
         * @return this builder
         */
        EndBuilder useDefaultAnnotationResolver();

        /**
         * Set the processor chain that the MspReader will use to process the read peaks
         *
         * @param processorChain the processor chain
         * @return this builder
         */
        AnnotationResolverBuilder setPeakProcessorChain(PeakProcessorChain<PepLibPeakAnnotation> processorChain);

        /**
         * Configure the MspReader to not read annotations
         *
         * @return this builder
         */
        EndBuilder ignoreAnnotations();
    }

    /**
     * Fluent interface to configure the how the annotations are read
     */
    public interface AnnotationResolverBuilder {


        /**
         * Configure the MspReader to not read annotations
         *
         * @return this builder
         */
        EndBuilder ignoreAnnotations();

        /**
         * Set the AnnotationResolver that is used to parse the peak annotations
         *
         * @param annotationResolver the annotation resolver
         * @return this builder
         */
        EndBuilder setAnnotationResolver(AnnotationResolver annotationResolver);

        /**
         * Configure the MspReader to read annotations using the default MspAnnotationResolver
         *
         * @return this builder
         */
        EndBuilder useDefaultAnnotationResolver();
    }

    /**
     * Fluent interface that ends the configuration of the MspReader
     */
    public interface EndBuilder {

        /**
         * Build the MspReader
         * @return the new MspReader
         * @throws IOException
         */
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

            if (processorChain == null)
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

            if (processorChain == null)
                processorChain = new PeakProcessorChain<PepLibPeakAnnotation>();

            MspReader mspReader = new MspReader(reader, source, precision, processorChain, annotationResolver);
            if (acceptUnsortedSpectra)
                mspReader.acceptUnsortedSpectra();

            return mspReader;
        }
    }
}
