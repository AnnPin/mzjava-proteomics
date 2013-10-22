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
package org.expasy.jpl.io.ms.reader.mgf;

import org.junit.Assert;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.junit.Test;

import java.util.regex.Pattern;

/**
 * @author ohorlach
 * @version 1.0
 */
public class RegexScanNumTitleParserTest {

    @Test
    public void test() throws Exception {

        RegexScanNumTitleParser parser = new RegexScanNumTitleParser(Pattern.compile("Cmpd\\s+(\\d+).*"));

        MsnSpectrum<SpectrumMetaData> spectrum = new MsnSpectrum<SpectrumMetaData>(new SpectrumMetaData());
        boolean parsed = parser.parseTitle("Cmpd 11, +MSn(786.25) 16.0 min", spectrum);

        Assert.assertEquals(true, parsed);
        Assert.assertEquals(11, spectrum.getMetaData().getScanNumbers().get(0).getValue());
    }

    @Test (expected = IllegalArgumentException.class)
    public void testMissingCapture() throws Exception {

        new RegexScanNumTitleParser(Pattern.compile("Cmpd\\s+\\d+.*"));
    }

    @Test (expected = IllegalArgumentException.class)
    public void testTooManyCapture() throws Exception {

        new RegexScanNumTitleParser(Pattern.compile("Cmpd\\s+(\\d+)(.*)"));
    }

    @Test
    public void test2() throws Exception {

        new RegexScanNumTitleParser(Pattern.compile("Cmpd\\s+(\\d+)\\(.*\\)"));
    }

    @Test
    public void testNoMatch() throws Exception {

        RegexScanNumTitleParser parser = new RegexScanNumTitleParser(Pattern.compile("Cmpd\\s+(\\d+).*"));

        MsnSpectrum<SpectrumMetaData> spectrum = new MsnSpectrum<SpectrumMetaData>(new SpectrumMetaData());
        boolean parsed = parser.parseTitle("scan 11, +MSn(786.25) 16.0 min", spectrum);

        Assert.assertEquals(false, parsed);
        Assert.assertEquals(0, spectrum.getMetaData().getScanNumbers().size());
    }
}
