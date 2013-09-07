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
package org.expasy.jpl.io;


import org.expasy.jpl.commons.app.URIBuilder;

import java.io.*;
import java.net.URI;

import static com.google.common.base.Preconditions.checkNotNull;


/**
 * Generic iterative reader over repetitive occurrences of T objects.
 *
 * @author fnikitin
 *
 * @param <T> the read object type
 */
public abstract class AbstractIterativeReader<T> implements IterativeReader<T> {

    protected Reader reader;

    // a parsed object waiting for a call to T next())
    private T waitingForDelivery;

    // potential next parsing thrown exception goes there
    private IOException exception;

    protected ParseContext context;

    protected AbstractIterativeReader(File file) throws IOException {

        checkNotNull(file);

        init(new FileReader(file), file.toURI());
    }

    protected AbstractIterativeReader(Reader reader, URI source) throws IOException {

        init(reader, source);
    }

    protected void init(Reader reader, URI source) throws IOException {

        checkNotNull(reader);

        this.reader = reader;

        context = new ParseContext(reader, source);
    }

    /**
     * @return the next T-object or null if no more object to read.
     */
    protected abstract T parseNextEntry(ParseContext context) throws IOException;

    /**
     * @return the context
     */
    public ParseContext getContext() {
        return context;
    }

    @Override
    public boolean hasNext() {

        if (context.isEndOfParsing()) {

            return false;
        }

        // if no object awaiting -> parse next entry
        if (waitingForDelivery == null) {

            exception = parseNextEntryAndWaitForDelivery();
        }

        // if no object yet awaiting -> nothing more to parse
        if (waitingForDelivery == null && exception == null) {

            context.setEndOfParsing(true);

            return false;
        }

        return true;
    }

    @Override
    public T next() throws IOException {

        // parse the next entry if not yet done
        if (exception == null && waitingForDelivery == null) {

            exception = parseNextEntryAndWaitForDelivery();
        }

        if (exception != null) {

            // cannot make a new T
            waitingForDelivery = null;

            throw exception;
        }

        // store the next entry
        T tmp = waitingForDelivery;

        // ready for next parsing
        waitingForDelivery = null;

        return tmp;
    }

    @Override
    public void close() throws IOException {

        reader.close();
    }

    /**
     * Get the next entry and store it before next() is called.
     *
     * @throws IOException if entry parse error.
     */
    private IOException parseNextEntryAndWaitForDelivery() {

        try {

            waitingForDelivery = parseNextEntry(context);

            if (waitingForDelivery != null) {

                context.incrementParsedEntryNumber();
            }
        } catch (Exception e) {

            // no need to continue the parsing
            waitingForDelivery = null;

            return new IOException(e.getMessage() +
                    ": cannot parse entry, context=[" + context + "]", e);
        }

        return null;
    }

    public static final class ParseContext {

        private LineNumberReader currentReader;

        private int numberOfEntryParsed;
        private boolean isEOPReached;
        private int columnNumber=-1;

        private final URI source;

        public ParseContext(URI source) {

            checkNotNull(source);

            if (source != null) {

                this.source = source;
            } else {

                this.source = URIBuilder.UNDEFINED_URI;
            }

            isEOPReached = false;
        }

        public ParseContext(Reader reader, URI source) {

            this(source);

            if (reader != null) {

                if (reader instanceof LineNumberReader) {

                    currentReader = (LineNumberReader)reader;
                } else {

                    currentReader = new LineNumberReader(reader);
                }
            }
        }

        public LineNumberReader getCurrentReader() {
            return currentReader;
        }

        public URI getSource() {

            return source;
        }

        // @return the lineNumber or -1 if unavailable
        public final int getLineNumber() {

            if (currentReader == null) {

                return -1;
            }

            return currentReader.getLineNumber()+1;
        }

        public final int getColumnNumber() {

            return columnNumber;
        }

        public void setColumnNumber(int columnNumber) {

            this.columnNumber = columnNumber;
        }

        public int getNumberOfParsedEntry() {
            return numberOfEntryParsed;
        }

        private void incrementParsedEntryNumber() {
            this.numberOfEntryParsed++;
        }

        public boolean isEndOfParsing() {
            return isEOPReached;
        }

        public void setEndOfParsing(boolean bool) {
            isEOPReached = bool;
        }

        public String toString() {
            StringBuilder sb = new StringBuilder();

            sb.append("source=");
            sb.append(source);

            if (getLineNumber() != -1) {
                sb.append(", line=");
                sb.append(getLineNumber());
            }
            if (getColumnNumber() != -1) {

               sb.append(", column=");
               sb.append(getColumnNumber());
            }

            return sb.toString();
        }
    }
}
