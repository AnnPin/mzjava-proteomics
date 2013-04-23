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


import com.google.common.base.Preconditions;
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

    protected ParseContext context;

    protected AbstractIterativeReader(File file) throws IOException {

        init(file);
    }

	private void init(File file) throws IOException {

		Preconditions.checkArgument(file != null, "File cannot be null!");

		//noinspection ConstantConditions
		init(new FileReader(file), file.toURI());
	}

	protected AbstractIterativeReader(Reader reader) throws IOException {

        this(reader, null);
    }

    protected AbstractIterativeReader(Reader reader, URI source) throws IOException {

        init(reader, source);
    }

    private void init(Reader reader, URI source) throws IOException {

        checkNotNull(reader != null);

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
    public boolean hasNext() throws IOException {

        if (context.isEndOfFile()) {

            return false;
        }

        // if no object awaiting -> parse next entry
        if (waitingForDelivery == null) {

            parseNextEntryAndWaitForDelivery();
        }

        // if no object yet awaiting -> nothing more to parse
        if (waitingForDelivery == null) {

            context.setEndOfFile(true);

            return false;
        }

        return true;
    }

    @Override
    public T next() throws IOException {

        // parse the next entry if not yet done
        if (waitingForDelivery == null) {

            parseNextEntryAndWaitForDelivery();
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
    private void parseNextEntryAndWaitForDelivery() throws IOException {

        try {

            waitingForDelivery = parseNextEntry(context);

            if (waitingForDelivery != null) {

                context.incrementParsedEntryNumber();
            }
        } catch (IOException e) {

            // no need to continue the parsing
            waitingForDelivery = null;

            throw new IOException(
                    "cannot parse entry, context=[" + context + "]", e);
        }

    }

    public static final class ParseContext {

        private LineNumberReader currentReader;

        private int numberOfEntryParsed;
        private boolean isEOFReached;

        private final URI source;

        public ParseContext(URI source) {

            checkNotNull(source);

            if (source != null) {

                this.source = source;
            } else {

                this.source = URIBuilder.UNDEFINED_URI;
            }

            isEOFReached = false;
        }

        public ParseContext(Reader reader, URI source) {

            this(source);

            if (reader instanceof LineNumberReader) {

                currentReader = (LineNumberReader)reader;
            } else {

                currentReader = new LineNumberReader(reader);
            }
        }

        public LineNumberReader getCurrentReader() {
            return currentReader;
        }

        public URI getSource() {

            return source;
        }

        /**
         * @return the lineNumber or -1 if unavailable
         */
        public int getLineNumber() {

            if (currentReader == null) {
                return -1;
            }
            return currentReader.getLineNumber();
        }

        /**
         * @return the numberOfEntryParsed
         */
        public int getNumberOfEntryParsed() {
            return numberOfEntryParsed;
        }

        private void incrementParsedEntryNumber() {
            this.numberOfEntryParsed++;
        }

        public boolean isEndOfFile() {
            return isEOFReached;
        }

        public void setEndOfFile(boolean bool) {
            isEOFReached = bool;
        }

        public String toString() {
            StringBuilder sb = new StringBuilder();

            sb.append("source:");
            sb.append(source);
            if (currentReader != null) {
                sb.append(", line:");
                sb.append(currentReader.getLineNumber());
            }

            return sb.toString();
        }
    }
}
