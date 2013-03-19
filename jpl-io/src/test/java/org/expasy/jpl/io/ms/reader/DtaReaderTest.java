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

import com.google.common.base.Function;
import com.google.common.base.Predicate;
import org.expasy.jpl.commons.base.pb.ConsoleProgressBar;
import org.expasy.jpl.commons.pred.ConditionImpl;
import org.expasy.jpl.commons.pred.op.impl.OperatorLowerThan;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.expasy.jpl.core.ms.spectrum.UnsortedPeakListException;
import org.junit.After;
import org.junit.Before;
import org.junit.Test;

import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.text.ParseException;
import java.util.Calendar;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertNotNull;

/**
 * @author nikitin
 * @author ohorlach
 * @version 1.0
 */
public class DtaReaderTest {

    DtaReader reader;
    static String filename;
    static FileReader fr;

    @Before
    public void init() throws IOException {

        filename = getClass().getResource("dta_test.dta").getFile();

        fr = new FileReader(new File(filename));

        reader = new DtaReader(fr, PeakList.Precision.DOUBLE);

        System.out.print(Calendar.getInstance().getTime() + ",  " + filename
                + "\n");
    }

    @After
    public void exit() {
        System.out.print(Calendar.getInstance().getTime() + "\n");
    }

    private static Predicate<MsnSpectrum<SpectrumMetaData>> sizeFilter(int max) {
        // show how to access mslevel from a spectrum
	    Function<MsnSpectrum<SpectrumMetaData>, Integer> spec2size =
                new Function<MsnSpectrum<SpectrumMetaData>, Integer>() {

                    public Integer apply(MsnSpectrum<SpectrumMetaData> object) {
                        return object.size();
                    }

                };

        return new ConditionImpl.Builder<MsnSpectrum<SpectrumMetaData>, Integer>(max)
                .accessor(spec2size).operator(OperatorLowerThan.newInstance())
                .build();

    }

    @Test(expected = IOException.class)
    public void testRead() throws IOException {

        filename = getClass().getResource("dta_badfile.dta").getFile();

        reader = new DtaReader(new File(filename), PeakList.Precision.DOUBLE);

        while (reader.hasNext()) {
            reader.next();
        }
    }

    @Test
    public void testReadWithPB() throws IOException {
        ConsoleProgressBar pb = ConsoleProgressBar.newInstance(0, 59);

        pb.setBarLength(10);

        reader.setProgressBar(pb);

        int count = 0;

        while (reader.hasNext()) {
            reader.next();
            count++;
        }
        assertEquals(59, count);
    }

    @Test
    public void testReadWithPB2() throws IOException {

        ConsoleProgressBar pb = ConsoleProgressBar.indeterminate();

        pb.setBarLength(10);
        pb.setRefreshBarPeriod(10);

        reader.setProgressBar(pb);

        int count = 0;
        while (reader.hasNext()) {
            reader.next();
            count++;
        }
        assertEquals(59, count);
    }

    @SuppressWarnings("unchecked")
    @Test
    public void testReadWithPB3() throws IOException {

        ConsoleProgressBar pb = ConsoleProgressBar.indeterminate();

        pb.setBarLength(10);
        pb.setRefreshBarPeriod(10);

        reader.setProgressBar(pb);

        int count = 0;
        while (reader.hasNext()) {

            reader.next();
            count++;
        }
        assertEquals(59, count);
    }

    @Test
    public void testReadTwice() throws ParseException, IOException {

        MsnSpectrum<SpectrumMetaData> sp = null;

        while (reader.hasNext()) {

            sp = reader.next();
        }

        assertNotNull(sp);
        assertEquals(59, sp.getMetaData().getScanNumbers().get(0).getValue());
    }

//    @Test  todo
//    public void testSpecStats() throws ParseException {
//        reader.parse(file);
//
//        List<MsnSpectrum<SpectrumMetaData>> spectra = reader.iterator().nextToList(10);
//
//        PeakListRunStats stats =
//                PeakListRunStats.newInstance(spectra.iterator(),
//                        new Transformer<MsnSpectrum<SpectrumMetaData>, PeakList>() {
//
//                            public PeakList apply(MsnSpectrum<SpectrumMetaData> scan) {
//                                return scan.getPeakList();
//                            }
//                        });
//
//        Assert.assertEquals(153, stats.getPeakNumberMin());
//        Assert.assertEquals(1905, stats.getPeakNumberMax());
//        Assert.assertEquals(649, stats.getPeakNumberAvg());
//
//    }

    @Test
    public void testReadWithFilter() throws IOException {


        reader.setCondition(sizeFilter(100));

        int count = 0;
        while (reader.hasNext()) {

            reader.next();
            count++;
        }

        assertEquals(12, count);
    }

	@Test
	public void testReadUnsortedPeaks() throws IOException {

		filename = getClass().getResource("dta-unsorted_test.dta").getFile();

		reader = new DtaReader(new File(filename), PeakList.Precision.DOUBLE);
		reader.acceptUnsortedSpectra();

		MsnSpectrum<SpectrumMetaData> spectrum = reader.next();

		assertEquals(346, spectrum.size());
	}

	@Test (expected = UnsortedPeakListException.class)
	public void testReadUnsortedPeaksNotAccepted() throws IOException {

		filename = getClass().getResource("dta-unsorted_test.dta").getFile();

		reader = new DtaReader(new File(filename), PeakList.Precision.DOUBLE);

		reader.next();
	}
}
