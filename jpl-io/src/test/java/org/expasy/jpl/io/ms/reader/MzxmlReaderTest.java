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
import org.expasy.jpl.commons.pred.Condition;
import org.expasy.jpl.commons.pred.ConditionImpl;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.expasy.jpl.io.ms.MassSpectrumInfos;
import org.junit.Assert;
import org.junit.Before;
import org.junit.Test;

import java.io.File;
import java.io.IOException;
import java.text.ParseException;
import java.util.ArrayList;
import java.util.List;

import static org.junit.Assert.assertEquals;

/**
 * @author nikitin
 * @author ohorlach
 * @version 1.0
 */
public class MzxmlReaderTest {

    private MzxmlReader reader;

    @Before
    public void setup() throws IOException {
        File file = new File(getClass().getResource("mzxml_test.mzXML").getFile());

        reader = new MzxmlReader(file, PeakList.Precision.DOUBLE);
    }


    private static Condition<MsnSpectrum<SpectrumMetaData>> msLevelFilter(int level) {
        // show how to access mslevel from a spectrum
        Function<MsnSpectrum<SpectrumMetaData>, Integer> sp2level =
                new Function<MsnSpectrum<SpectrumMetaData>, Integer>() {

                    public Integer apply(MsnSpectrum<SpectrumMetaData> object) {
                        return object.getMsLevel();
                    }

                };

        return new ConditionImpl.Builder<MsnSpectrum<SpectrumMetaData>, Integer>(level).accessor(
                sp2level).build();

    }

    @Test
    public void testShortNext() throws ParseException, IOException {
        
        MsnSpectrum<SpectrumMetaData> sp = reader.next();

        assertEquals(421, sp.size());
        assertEquals(1, sp.getMetaData().getScanNumbers().get(0).getValue());

    }

    @Test
    public void testEmptyScan() throws ParseException, IOException {

        MzxmlReader reader = new MzxmlReader(new File(getClass().getResource("emptyscan.mzXML").getFile()), PeakList.Precision.DOUBLE);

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

        reader.setCondition(msLevelFilter(1));

        int count = 0;
        while (reader.hasNext()) {
            reader.next();
            count++;
        }

        assertEquals(2, count);
    }

    @Test
    public void testBuildMS2Next() throws ParseException, IOException {

        reader.setCondition(msLevelFilter(2));

        int count = 0;
        while (reader.hasNext()) {
            reader.next();
            count++;
        }
        assertEquals(1, count);
    }

    @Test
    public void testBuildMS1() throws ParseException, IOException {

        reader.setCondition(msLevelFilter(1));

        List<MsnSpectrum<SpectrumMetaData>> spectra = new ArrayList<MsnSpectrum<SpectrumMetaData>>();

        int count = 0;
        while (reader.hasNext()) {

            spectra.add(reader.next());
            count++;

            Assert.assertTrue(count <= 2);
        }
        assertEquals(2, spectra.size());
    }

    @Test
    public void testBuildMS2() throws ParseException, IOException {

        reader.setCondition(msLevelFilter(2));

        List<MsnSpectrum<SpectrumMetaData>> spectra = new ArrayList<MsnSpectrum<SpectrumMetaData>>();
        
        int count = 0;
        while (reader.hasNext()) {
            
            spectra.add(reader.next());
            count++;
            
            Assert.assertTrue(count <= 1);
        }

        assertEquals(1, spectra.size());
    }

//    @Test todo
//    public void testSpecStats() throws ParseException {
//        reader.parse(file);
//
//        Iterator<MsnSpectrum<SpectrumMetaData>> it = reader.iterator();
//
//        List<MsnSpectrum<SpectrumMetaData>> spectra = it.nextToList(500);
//
//        PeakListRunStats stats =
//                PeakListRunStats.newInstance(spectra.iterator(),
//                        new Transformer<MsnSpectrum<SpectrumMetaData>, PeakList>() {
//
//                            public PeakList apply(MsnSpectrum<SpectrumMetaData> scan) {
//                                return scan.getPeakList();
//                            }
//                        });
//        System.out.println(spectra);
//        Assert.assertEquals(3, spectra.size());
//        Assert.assertEquals(193, stats.getPeakNumberMin());
//        Assert.assertEquals(1733, stats.getPeakNumberMax());
//        Assert.assertEquals(782, stats.getPeakNumberAvg());
//
//    }

    @Test
    public void testGetExpInfos() throws IOException {

        MassSpectrumInfos infos = reader.getExperimentInfos();

        Assert.assertEquals(true, infos.getValue(MassSpectrumInfos.FILE_NAME).toString().endsWith("mzxml_test.mzXML"));
        Assert.assertEquals("threeSpectra.mzXML", infos.getValue(MassSpectrumInfos.FILE_PARENT));
        Assert.assertEquals(MassSpectrumInfos.ParentType.RAW, infos.getValue(MassSpectrumInfos.FILE_PARENT_TYPE));
        Assert.assertEquals("ThermoFinnigan", infos.getValue(MassSpectrumInfos.MS_MANUFACTURER));
        Assert.assertEquals("unknown", infos.getValue(MassSpectrumInfos.MS_MODEL));
        Assert.assertEquals("ESI", infos.getValue(MassSpectrumInfos.MS_IONISATION));
        Assert.assertEquals("Ion Trap", infos.getValue(MassSpectrumInfos.MS_ANALYSER));
        Assert.assertEquals("EMT", infos.getValue(MassSpectrumInfos.MS_DETECTOR));
        Assert.assertEquals("acquisition", infos.getValue(MassSpectrumInfos.MS_SW_TYPE));
        Assert.assertEquals("ICIS", infos.getValue(MassSpectrumInfos.MS_SW_NAME));
        Assert.assertEquals("0", infos.getValue(MassSpectrumInfos.MS_SW_VERSION));
        Assert.assertEquals("conversion", infos.getValue(MassSpectrumInfos.DATA_PROC_SW_TYPE));
        Assert.assertEquals("dat2xml", infos.getValue(MassSpectrumInfos.DATA_PROC_SW_NAME));
        Assert.assertEquals("0.2", infos.getValue(MassSpectrumInfos.DATA_PROC_SW_VERSION));

        Assert.assertEquals(3, infos.getScanCount());
        Assert.assertFalse(infos.isCentroided());

        Object value = infos.getValue(MassSpectrumInfos.DATA_PROC_CENTROIDED);
        Assert.assertEquals(Boolean.class, value.getClass());
    }

    /*@Test
    public void testBigFile() throws Exception {

        String filename = "/home/fredji/Desktop/Bogus.mzXML";

        File file = new File(filename);

        reader = new MzxmlReader(file, PeakList.Precision.DOUBLE);

        int count=0;
        while (reader.hasNext()) {

            MsnSpectrum<SpectrumMetaData> spec = reader.next();

            count++;
        }

        System.out.println(count);
    } */
}
