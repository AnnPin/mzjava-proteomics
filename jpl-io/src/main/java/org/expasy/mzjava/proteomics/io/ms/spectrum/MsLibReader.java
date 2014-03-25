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

import org.expasy.mzjava.core.io.ms.spectrum.AbstractMsReader;
import org.expasy.mzjava.proteomics.mol.modification.ModificationResolver;
import org.expasy.mzjava.proteomics.mol.modification.unimod.UnimodModificationResolver;
import org.expasy.mzjava.core.ms.spectrasim.peakprocessor.PeakProcessorChain;
import org.expasy.mzjava.proteomics.ms.spectrum.PepLibPeakAnnotation;
import org.expasy.mzjava.proteomics.ms.spectrum.LibrarySpectrum;
import org.expasy.mzjava.core.ms.peaklist.PeakList;
import org.expasy.mzjava.proteomics.io.ms.spectrum.sptxt.*;

import java.io.IOException;
import java.io.LineNumberReader;
import java.io.Reader;
import java.net.URI;
import java.util.HashMap;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * @author Oliver Horlacher
 * @version sqrt -1
 */
public class MsLibReader extends AbstractMsReader<PepLibPeakAnnotation, LibrarySpectrum> {

    private final Map<String, LibrarySpectrum.Status> statusMap;
    private final SpectraLibCommentParser commentParser;
    private final AnnotationResolver annotationResolver;
    private final Pattern peakPattern;
    private final SptxtSpectrumBuilder spectrumBuilder = new SptxtSpectrumBuilder();
    private final ModificationResolver modResolver = new UnimodModificationResolver();

    public MsLibReader(Reader reader, final URI spectraSource, PeakList.Precision precision,
                       SpectraLibCommentParser commentParser,
                       AnnotationResolver annotationResolver, Pattern peakPattern,
                       PeakProcessorChain<PepLibPeakAnnotation> processorChain) throws IOException {

        super(reader, spectraSource, precision, processorChain);
        this.commentParser = commentParser;
        this.annotationResolver = annotationResolver;
        this.peakPattern = peakPattern;

        LibrarySpectrum.Status[] values = LibrarySpectrum.Status.values();
        statusMap = new HashMap<String, LibrarySpectrum.Status>(values.length);
        for(LibrarySpectrum.Status status : values) {

            statusMap.put(status.toString().toLowerCase(), status);
        }
    }

    @Override
    protected String parseHeader(ParseContext context) throws IOException {

        return "";
    }

    @Override
    protected LibrarySpectrum parseNextEntry(ParseContext context) throws IOException {

        LineNumberReader reader = context.getCurrentReader();

        spectrumBuilder.clear();

        boolean readPeaks = false;

        for (String line = reader.readLine(); line != null; line = reader.readLine()) {

            if (line.length() > 0 && Character.isDigit(line.charAt(0))) {

                readPeaks = handlePeakLine(spectrumBuilder, line);
            } else if (line.length() == 0) {

                break;
            } else if(line.contains(":")){

                final int index = line.indexOf(':');
                handleTagLine(line.substring(0, index), line.substring(index + 2, line.length()), spectrumBuilder);
            } else {

                handleUnknownLine(spectrumBuilder, line);
            }
        }

        if (!readPeaks) return null;

        LibrarySpectrum librarySpectrum = spectrumBuilder.build(precision, modResolver, annotationResolver, acceptUnsortedSpectra);
        librarySpectrum.setSpectrumSource(context.getSource());
        return librarySpectrum;
    }

    /**
     * Handle tag value line.  The tag and value is separated by =
     *
     * @param spectrumBuilder the spectrumBuilder currently being read
     * @param tag the string from the start of the lien to the = character
     * @param value the string from the character after the = to the end of the line
     * @return true if the information in the line was processed, false otherwise
     */
    protected boolean handleTagLine(String tag, String value, SptxtSpectrumBuilder spectrumBuilder) {

        if("PrecursorMZ".equals(tag)) {

            return parsePrecursorMZLine(value, spectrumBuilder);
        } else if("Status".equals(tag)) {

            return parseStatusLine(value, spectrumBuilder);
        } else if("NumPeaks".equals(tag)){

            return parseNumPeaksLine(value, spectrumBuilder);
        } else if("Comment".equals(tag)) {

            return parseCommentLine(value, spectrumBuilder);
        } else if("Name".equals(tag)) {

            return parseNameLine(value, spectrumBuilder);
        }
        return parseUnknownTag(tag, value, spectrumBuilder);
    }

    boolean parseNameLine(String value, SptxtSpectrumBuilder spectrumBuilder) {

        StringBuilder buff = new StringBuilder();

        int bracketCount = 0;
        for(int i = 0; i < value.length(); i++) {

            char c = value.charAt(i);
            if(bracketCount == 0 && Character.isUpperCase(c))
                buff.append(c);
            else if(c == '(')
                bracketCount += 1;
            else if(c == ')')
                bracketCount -= 1;
        }

        spectrumBuilder.setPeptideSequence(buff.toString());
        String chargeString = value.substring(value.lastIndexOf('/') + 1);
        spectrumBuilder.setPrecursorCharge(Integer.parseInt(chargeString));

        return true;
    }

    boolean parseCommentLine(String value, SptxtSpectrumBuilder spectrumBuilder) {

        spectrumBuilder.setComment(value);
        return commentParser.parseComment(value, spectrumBuilder);
    }

    boolean parseNumPeaksLine(String value, SptxtSpectrumBuilder spectrumBuilder) {

        spectrumBuilder.ensureCapacity(Integer.parseInt(value));
        return true;
    }

    boolean parseStatusLine(String value, SptxtSpectrumBuilder spectrumBuilder) {

        LibrarySpectrum.Status status = statusMap.get(value.toLowerCase());
        if(status == null) status = LibrarySpectrum.Status.UNKNOWN;
        spectrumBuilder.setStatus(status);
        return true;
    }

    boolean parsePrecursorMZLine(String value, SptxtSpectrumBuilder spectrum) {

        spectrum.setPrecursorMz(Double.parseDouble(value));
        return true;
    }

    /**
     * Handle peak line, which is any line that starts with a digit
     *
     *
     * @param builder the builder currently being read
     * @param line the line
     * @return true if the information in the line was processed, false otherwise
     */
    protected boolean handlePeakLine(SptxtSpectrumBuilder builder, String line) {

        Matcher matcher = peakPattern.matcher(line);

        if (matcher.matches()) {

            builder.addPeak(Double.parseDouble(matcher.group(1)), Double.parseDouble(matcher.group(2)), matcher.group(3));
        } else {

            throw new IllegalArgumentException(line + " is not a valid peak line");
        }
        return true;
    }

    /**
     * Handle line that is not a comment, begin ion, tag, peak or end ion
     *
     * @param spectrum the spectrum currently being read
     * @param line the line
     * @return true if the information in the line was processed, false otherwise
     */
    @SuppressWarnings("UnusedParameters") //This is meant to be over ridden by subclasses that want to parse tags that the SptxtReader2 does not know about
    protected boolean handleUnknownLine(SptxtSpectrumBuilder spectrum, String line) {

        return false;
    }

    /**
     * Called if there are any tags that are not handled by SptxtReader2
     *
     * This is meant to be over ridden by subclasses that want to
     * parse tags that the SptxtReader2 does not know about
     *
     *
     * @param tag the characters in the line before the first =
     * @param value the characters in the line after the first =
     * @param spectrum the spectrum that is being read
     * @return true of this handled the tag, false otherwise
     */
    @SuppressWarnings("UnusedParameters") //This is meant to be over ridden by subclasses that want to parse tags that the SptxtReader2 does not know about
    protected boolean parseUnknownTag(String tag, String value, SptxtSpectrumBuilder spectrum) {

        return false;
    }
}
