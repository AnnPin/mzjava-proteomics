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

import gnu.trove.list.array.TIntArrayList;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.Spectrum;
import org.expasy.jpl.io.ms.MassSpectrumInfos;

import java.io.IOException;
import java.io.LineNumberReader;
import java.io.Reader;
import java.net.URI;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * @author ohorlache
 * @version 1.0
 */
public abstract class AbstractMgfReader<S extends Spectrum> extends AbstractMsReader<S> {

    private static final Pattern PAT_CHARGE = Pattern.compile("([-+]?)(\\d+)([-+]?)");
    private static final Pattern PAT_COMMENT = Pattern.compile("^[#/!;].*");

    //Set to a non null value by parseHeader
    private int[] defaultCharge;

    protected AbstractMgfReader(Reader reader, final URI spectraSource, PeakList.Precision precision) throws IOException {

        super(reader, spectraSource, precision);
    }

    public String getExtension() {

        return "mgf";
    }

    @Override
    protected String parseHeader(ParseContext context) throws IOException {

        LineNumberReader reader = context.getCurrentReader();
        StringBuilder buff = new StringBuilder();
        final String lineSeparator = System.getProperty("line.separator");

        boolean defaultChargeSet = false;
        final int readAheadLimit = 4096; //Half of the default buffer size
        reader.mark(readAheadLimit);
        String line = reader.readLine();
        while (line != null && (line.length() == 0 || !Character.isDigit(line.charAt(0))) && !line.startsWith("BEGIN IONS")) {

            buff.append(line);
            buff.append(lineSeparator);

            if (line.startsWith("CHARGE=")) {

                TIntArrayList charges = extractCharge(line.substring(7));

                defaultCharge = charges.toArray();
                defaultChargeSet = true;
            }

            reader.mark(readAheadLimit);
            line = reader.readLine();
        }

        if (!defaultChargeSet) defaultCharge = new int[0];

        reader.reset();
        return buff.toString();
    }

    @Override
    protected S parseNextEntry(ParseContext context) throws IOException {

        LineNumberReader reader = context.getCurrentReader();

        S spectrum = newSpectrum(context, precision);
	    spectrum.getPrecursor().setMzAndCharge(0, defaultCharge);
        spectrum.setMsLevel(1);

        boolean readMs1 = true;

        try {

            boolean readPeaks = false;
            for (String line = reader.readLine(); line != null; line = reader.readLine()) {

                if (line.length() > 0 && Character.isDigit(line.charAt(0))) {

                    readPeaks = handlePeakLine(spectrum, line);
                } else if (line.startsWith("BEGIN IONS")) {

                    readMs1 = false;
                    handleBeginIonLine(spectrum, line);
                } else if ((readMs1 && readPeaks && line.length() == 0) || line.startsWith("END IONS")) {

                    handleEndIonLine(spectrum, line);
                    break;
                } else if(line.contains("=")){

                    final int index = line.indexOf('=');
                    handleTagLine(line.substring(0, index), line.substring(index + 1, line.length()), spectrum);
                } else if(matches(line, PAT_COMMENT)){

                    handleComment(spectrum, line);
                } else {

                    handleUnknownLine(spectrum, line);
                }
            }

            if (!readPeaks) spectrum = null;
        } catch (IOException e) {
            throw new IOException(e.getMessage()
                    + ": parsing error @l" + context.getLineNumber(), e);
        }

        return spectrum;
    }

    protected abstract S newSpectrum(ParseContext context, PeakList.Precision precision);

    /**
     * Convenience method to check if a string matches a pattern
     *
     * @param string the string
     * @param pattern the patter
     * @return true if the string matches the patter, false otherwise
     */
    private boolean matches(final String string, final Pattern pattern) {

        Matcher matcher = pattern.matcher(string);
        return matcher.matches();
    }

    /**
     * Handle comment line.  Comment lies start with #, ;, ! or /
     *
     * @param spectrum the spectrum currently being read
     * @param line the line
     * @return true if the information in the line was processed, false otherwise
     */
    protected abstract boolean handleComment(S spectrum, String line);

    /**
     * Handle
     *
     * @param spectrum the spectrum currently being read
     * @param line the line
     * @return true if the information in the line was processed, false otherwise
     */
    protected abstract boolean handleBeginIonLine(S spectrum, String line);

    /**
     * Handle tag value line.  The tag and value is separated by =
     *
     * @param spectrum the spectrum currently being read
     * @param tag the string from the start of the lien to the = character
     * @param value the string from the character after the = to the end of the line
     * @return true if the information in the line was processed, false otherwise
     */
    protected abstract boolean handleTagLine(String tag, String value, S spectrum);

    /**
     * Handle peak line, which is any line that starts with a digit
     *
     * @param spectrum the spectrum currently being read
     * @param line the line
     * @return true if the information in the line was processed, false otherwise
     */
    protected abstract boolean handlePeakLine(S spectrum, String line);

    /**
     * Handle end ion line, which is a line that starts with "BEGIN IONS"
     *
     * @param spectrum the spectrum currently being read
     * @param line the line
     * @return true if the information in the line was processed, false otherwise
     */
    protected abstract boolean handleEndIonLine(S spectrum, String line);

    /**
     * Handle line that is not a comment, begin ion, tag, peak or end ion
     *
     * @param spectrum the spectrum currently being read
     * @param line the line
     * @return true if the information in the line was processed, false otherwise
     */
    protected abstract boolean handleUnknownLine(S spectrum, String line);

    /**
     * Extracts charges from a string. Any substring that matches [+-]\d+[+-] is said to be a charge
     * the sign of the charge is determined by the sign before or after the digit.  If there is a sign
     * before and after the digit the sign after the digit takes precident.
     *
     * @param text the String from which to extract the charges
     * @return TIntArrayList containing the charges
     */
    TIntArrayList extractCharge(String text) {

        TIntArrayList charges = new TIntArrayList();

        Pattern pattern = PAT_CHARGE;

        Matcher matcher = pattern.matcher(text);
        while (matcher.find()) {

            int number = Integer.parseInt(matcher.group(2));
            String sign = matcher.group(3);
            if (sign == null || sign.length() == 0) sign = matcher.group(1);

            if (sign != null && sign.length() == 1 && sign.charAt(0) == '-')
                number = number * -1;

            charges.add(number);
        }
        return charges;
    }

    public MassSpectrumInfos getExperimentInfos() throws IOException {

        return EMPTY_INFOS;
    }

}
