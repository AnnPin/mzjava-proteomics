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

import com.google.common.base.Preconditions;
import com.google.common.base.Predicate;
import org.apache.commons.codec.binary.Base64;
import org.expasy.jpl.core.ms.spectrasim.peakprocessor.filter.ThresholdPeakFilter;
import org.expasy.jpl.core.ms.spectrasim.peakprocessor.transformer.IntensitySqrtTransformer;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;
import org.junit.Assert;
import org.junit.Before;
import org.junit.Test;

import java.io.File;
import java.io.IOException;
import java.text.ParseException;
import java.util.EnumSet;

import static org.junit.Assert.assertEquals;

/**
 * @author nikitin
 * @version 1.0
 */
public class MzxmlReaderTest {

    private MzxmlReader<SpectrumMetaData> reader;

    @Before
    public void setup() throws IOException {
        File file = new File(getClass().getResource("mzxml_test.mzXML").getFile());

        reader = new MzxmlReader<SpectrumMetaData>(file, PeakList.Precision.DOUBLE);
    }

    private static class msLevelFilterPredicate implements Predicate<MsnSpectrum<SpectrumMetaData>> {

        private int msLevel;

        public msLevelFilterPredicate(int msLevel) {

            Preconditions.checkArgument(msLevel > 0);
            this.msLevel = msLevel;
        }

        @Override
        public boolean apply(MsnSpectrum<SpectrumMetaData> spectrum) {

            return spectrum.getMsLevel() == msLevel;
        }
    }

    @Test
    public void testBase64ApacheDecode() throws Exception {

        byte[] expected = new byte[] {67, 45, 21, 85, 63, -107, -69, -96, 67, 52, -22, -85, 63, -84, 111, -36, 67, 90, -43, 86, 63, -89, -1, -66, 67, 98, 0, 0, 63, -74, -120, 87, 67, -123, 111, 126, 67, 31, -121, -56, 67, -122, 119, 20, 64, 47, 17, 28, 67, -116, -123, 17, 64, 16, 33, -46, 67, -115, 17, -128, 64, 117, -118, -41, 67, -115, 122, 68, 65, 38, 47, -34, 67, -114, 120, 79, 66, 41, 116, 72, 67, -106, 117, 86, 63, -112, 65, 23, 67, -105, -120, -59, 64, -24, 82, -54, 67, -103, -125, -108, 65, 25, 125, -43, 67, -101, 106, -85, 63, -104, -128, -68, 67, -99, -101, -89, 64, 31, -49, 89, 67, -94, 16, 31, 64, 7, 3, -46, 67, -94, 100, 112, 65, 98, 124, -99, 67, -92, -16, 74, 65, -70, -41, 43, 67, -90, 109, 103, 65, 17, 111, -115, 67, -89, 107, 68, 66, 6, 14, 104, 67, -88, 117, 86, 63, -64, -13, 115, 67, -88, -6, -35, 64, -79, -54, 120, 67, -87, 121, 79, 65, 12, -62, 96, 67, -84, 38, 35, 64, 86, 71, -106, 67, -80, 97, -21, 65, -111, 4, 99, 67, -79, -118, -85, 63, -85, 71, 43, 67, -75, 10, -85, 63, -75, -87, -99, 67, -71, 117, 86, 63, -121, 26, -127};

        String code = "Qy0VVT+Vu6BDNOqrP6xv3ENa1VY/p/++Q2IAAD+2iFdDhW9+Qx+H" +
                "yEOGdxRALxEcQ4yFEUAQIdJDjRGAQHWK10ONekRBJi/eQ454T0IpdEhDlnVW" +
                "P5BBF0OXiMVA6FLKQ5mDlEEZfdVDm2qrP5iAvEOdm6dAH89ZQ6IQH0AHA9JDomR" +
                "wQWJ8nUOk8EpButcrQ6ZtZ0ERb41Dp2tEQgYOaEOodVY/wPNzQ6j63UCxynhDqXlPQ" +
                "QzCYEOsJiNAVkeWQ7Bh60GRBGNDsYqrP6tHK0O1Cqs/tamdQ7l1Vj+HGoE=";

        Base64 base64 = new Base64();

        // base 64 -> bytes (4 bytes -> 3 bytes) [Base64 holds on 6-bits]
        byte[] bytes = base64.decode(code);

        Assert.assertArrayEquals(expected, bytes);
    }

    @Test
    public void testShortNext() throws ParseException, IOException {
        
        MsnSpectrum<SpectrumMetaData> sp = reader.next();

        assertEquals(421, sp.size());
        assertEquals(1, sp.getMetaData().getScanNumbers().get(0).getValue());

    }

    @Test
    public void testEmptyScan() throws ParseException, IOException {

        MzxmlReader<SpectrumMetaData> reader = new MzxmlReader<SpectrumMetaData>(new File(getClass().getResource("emptyscan.mzXML").getFile()), PeakList.Precision.DOUBLE);

        MsnSpectrum<SpectrumMetaData> sp = reader.next();

        assertEquals(1, sp.getMetaData().getScanNumbers().get(0).getValue());

        assertEquals(600.5, sp.getPrecursor().getMz(), 0.01);

    }

    @Test
    public void testNext() throws ParseException, IOException {

        MsnSpectrum<SpectrumMetaData> sp = reader.next();

        assertEquals(1, sp.getMetaData().getScanNumbers().get(0).getValue());

        assertEquals(120.04, sp.getMetaData().getRetentionTimes().get(0).getTime(), 0.01);

        sp = reader.next();
        reader.hasNext();
        reader.hasNext();
        assertEquals(2, sp.getMetaData().getScanNumbers().get(0).getValue());

        while (reader.hasNext()) {
            sp = reader.next();
        }

        assertEquals(3, sp.getMetaData().getScanNumbers().get(0).getValue());
    }

    @Test
    public void testBuildMS1Next() throws ParseException, IOException {

        msLevelFilterPredicate pred = new msLevelFilterPredicate(1);

        int count = 0;
        while (reader.hasNext()) {

            MsnSpectrum<SpectrumMetaData> scan = reader.next();

            if (pred.apply(scan)) {

                count++;
            }
        }

        assertEquals(2, count);
    }

    @Test
    public void testBuildMS2Next() throws ParseException, IOException {

        msLevelFilterPredicate pred = new msLevelFilterPredicate(2);

        int count = 0;
        while (reader.hasNext()) {

            MsnSpectrum<SpectrumMetaData> scan = reader.next();

            if (pred.apply(scan)) {

                count++;
            }
        }
        assertEquals(1, count);
    }

    @Test
    public void testGetNumOfMaximumIteration() throws IOException {

        Assert.assertEquals(3, reader.getNumOfMaximumIteration());
    }

    @Test
    public void testFixingIssue30() throws Exception {

        File input = new File(getClass().getResource("issue30.mzXML").getFile());
        MzxmlReader<SpectrumMetaData> reader = new MzxmlReader<SpectrumMetaData>(input, PeakList.Precision.DOUBLE_FLOAT);
        int count = 0;

        int[] expectedPeakCount = new int[] {2, 1, 0};

        ThresholdPeakFilter<FragmentAnnotation> filter = new ThresholdPeakFilter<FragmentAnnotation>(0, ThresholdPeakFilter.Inequality.GREATER);

        while (reader.hasNext()) {

            MsnSpectrum<SpectrumMetaData> scan = reader.next();

            scan.apply(filter);

            Assert.assertEquals(expectedPeakCount[count], scan.size());

            count++;
        }

        reader.close();

        Assert.assertEquals(3, count);
    }

    @Test
    public void testAddingFilter() throws Exception {

        File input = new File(getClass().getResource("issue30.mzXML").getFile());

        MzxmlReader<SpectrumMetaData> reader = new MzxmlReader<SpectrumMetaData>(input, PeakList.Precision.DOUBLE_FLOAT);
        reader.addPeakProcessor(new ThresholdPeakFilter<FragmentAnnotation>(0, ThresholdPeakFilter.Inequality.GREATER));

        reader.removeConsistencyChecks(EnumSet.of(AbstractMsReader.ConsistencyCheck.PEAKS_COUNT));

        int count = 0;

        int[] expectedPeakCount = new int[] {2, 1, 0};

        while (reader.hasNext()) {

            MsnSpectrum<SpectrumMetaData> scan = reader.next();

            Assert.assertEquals(expectedPeakCount[count], scan.size());

            count++;
        }

        reader.close();

        Assert.assertEquals(3, count);
    }

    @Test (expected = IllegalStateException.class)
    public void testAddingFilterBadPeakCountCheck() throws Exception {

        File input = new File(getClass().getResource("issue30.mzXML").getFile());

        MzxmlReader<SpectrumMetaData> reader = new MzxmlReader<SpectrumMetaData>(input, PeakList.Precision.DOUBLE_FLOAT);
        reader.addPeakProcessor(new ThresholdPeakFilter<FragmentAnnotation>(0, ThresholdPeakFilter.Inequality.GREATER));

        int count = 0;

        int[] expectedPeakCount = new int[] {2, 1, 0};

        while (reader.hasNext()) {

            MsnSpectrum<SpectrumMetaData> scan = reader.next();

            Assert.assertEquals(expectedPeakCount[count], scan.size());

            count++;
        }

        reader.close();

        Assert.assertEquals(3, count);
    }

    @Test
    public void testAddingProcessor() throws Exception {

        File input = new File(getClass().getResource("issue30.mzXML").getFile());

        MzxmlReader<SpectrumMetaData> reader = new MzxmlReader<SpectrumMetaData>(input, PeakList.Precision.DOUBLE_FLOAT);
        reader.addPeakProcessor(new IntensitySqrtTransformer<FragmentAnnotation>());

        int count = 0;

        int[] expectedPeakCount = new int[] {29591, 29595, 29599};

        while (reader.hasNext()) {

            MsnSpectrum<SpectrumMetaData> scan = reader.next();

            Assert.assertEquals(expectedPeakCount[count], scan.size());

            count++;
        }

        reader.close();

        Assert.assertEquals(3, count);
    }

    /*@Test
    public void testBigFile() throws Exception {

        String filename = "/home/fredji/Desktop/Bogus.mzXML";

        File file = new File(filename);

        reader = new MzxmlJrapReader(file, PeakList.Precision.DOUBLE);

        int count=0;
        while (reader.hasNext()) {

            MsnSpectrum<SpectrumMetaData> spec = reader.next();

            count++;
        }

        System.out.println(count);
    } */
}
