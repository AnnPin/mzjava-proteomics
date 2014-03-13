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
package org.expasy.jpl.io.mol.reader;

import org.expasy.jpl.core.mol.polymer.prot.Protein;
import org.expasy.jpl.io.IterativeReader;
import org.expasy.jpl.io.mol.reader.fasta.HeaderParser;
import org.openide.util.Lookup;

import java.io.*;
import java.lang.ref.SoftReference;
import java.util.ArrayList;
import java.util.List;

/**
 * @author Oliver Horlacher
 * @version sqrt -1
 */
public class FastaReader2 implements IterativeReader<Protein> {

    private final LineReader reader;

    private final List<HeaderParser> headerParsers;
    private HeaderParser currentHeaderParser;

    private final int initialProteinCapacity = 100;
    private final SoftReference<Protein.Builder> builderRef = new SoftReference<Protein.Builder>(new Protein.Builder(initialProteinCapacity));

    public FastaReader2(Reader reader) {

        this.reader = new LineReader(reader);

        headerParsers = new ArrayList<HeaderParser>();

        Lookup lookup = Lookup.getDefault();

        for (HeaderParser headerParser : lookup.lookupAll(HeaderParser.class)) {

            headerParsers.add(headerParser);
        }

        if (headerParsers.size() == 0) {

            throw new IllegalStateException("No HeaderParser implementation class found: org.openide.util.Lookup was not able to work correctly " +
                    "(hint: check that Annotation Compiler Processing is enable)");
        } else {

            currentHeaderParser = headerParsers.get(0);
        }
    }

    public FastaReader2(File file) throws FileNotFoundException {

        this(new FileReader(file));
    }

    public void addHeaderParser(HeaderParser parser) {

        headerParsers.add(parser);
    }

    @Override
    public boolean hasNext() {

        try {

            return reader.peek() != null;
        } catch (IOException e) {

            return false;
        }
    }

    @Override
    public Protein next() throws IOException {

        String header = reader.readLine();

        if(header.length() < 1 || header.charAt(0) != '>')
            throw new IllegalStateException(header + " is not a valid fasta header");

        Protein.Builder builder = builderRef.get();

        if(builder == null)
            builder = new Protein.Builder(initialProteinCapacity);

        parseHeader(header, builder);
        for(String line = reader.peek(); line != null && line.length() > 0 && line.charAt(0) != '>'; line = reader.peek()) {

            builder.appendSequence(line);
            reader.readLine();
        }

        //Skip empty lines
        for(String peek = reader.peek(); peek != null && peek.length() == 0; peek = reader.peek()) {

            reader.readLine();
        }

        Protein protein = builder.build();
        builder.reset();
        return protein;
    }

    @Override
    public void close() throws IOException {

        reader.close();
    }

    protected void parseHeader(String header, Protein.Builder builder) {

        boolean parsed = false;
        if (currentHeaderParser != null) {

            parsed = currentHeaderParser.parseHeader(header, builder);
        }

        if (!parsed) {

            for (HeaderParser parser : headerParsers) {

                if (parser.parseHeader(header, builder)) {

                    currentHeaderParser = parser;
                    break;
                }
            }
        }

        if(builder.getAccessionId() == null)
            builder.setAccessionId(header);
    }

    private static class LineReader {

        private final BufferedReader reader;
        private String last = null;

        private LineReader(Reader reader) {

            if (reader instanceof BufferedReader) {

                this.reader = (BufferedReader)reader;
            } else {

                this.reader = new BufferedReader(reader);
            }
        }

        public String readLine() throws IOException {

            String line;
            if (last == null) {

                line = reader.readLine();
            } else {

                line = last;
                last = null;
            }

            return line;
        }

        public String peek() throws IOException {

            last = readLine();
            return last;
        }

        public void close() throws IOException {

            reader.close();
        }
    }
}
