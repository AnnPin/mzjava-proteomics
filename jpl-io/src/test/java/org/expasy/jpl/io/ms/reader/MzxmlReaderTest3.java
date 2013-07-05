package org.expasy.jpl.io.ms.reader;

import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.Peak;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;
import org.junit.Assert;
import org.junit.Before;
import org.junit.Test;

import java.io.File;
import java.io.IOException;

/**
 * @author ohorlach
 * @version sqrt -1
 */
public class MzxmlReaderTest3 extends AbstractReaderTest<FragmentAnnotation, SpectrumMetaData, MsnSpectrum<SpectrumMetaData>>{

    private MzxmlReader<SpectrumMetaData> reader;

    @Before
    public void setup() throws IOException {

        File file = new File(getClass().getResource("mzxml_test_2.mzXML").getFile());

        reader = new MzxmlReader<SpectrumMetaData>(file, PeakList.Precision.DOUBLE);
    }

    @Test
    public void testHeader() throws Exception {

        String expectedHeader = "<['http://sashimi.sourceforge.net/schema_revision/mzXML_3.2']::msRun startTime='PT5.328S' endTime='PT3599.61S' scanCount='1398'>\n" +
                "        <['http://sashimi.sourceforge.net/schema_revision/mzXML_3.2']::parentFile fileSha1='c2798b237a59c3a28401e8174db13ea704406f03' fileType='RAWData' fileName='file:///D:/2008/080109 BH PGM TEST/080109 PGM TEST1.D/Analysis.yep'></parentFile>\n" +
                "        <['http://sashimi.sourceforge.net/schema_revision/mzXML_3.2']::msInstrument msInstrumentID='1'>\n" +
                "            <['http://sashimi.sourceforge.net/schema_revision/mzXML_3.2']::msManufacturer category='msManufacturer' value='instrument model'></msManufacturer>\n" +
                "            <['http://sashimi.sourceforge.net/schema_revision/mzXML_3.2']::msModel category='msModel' value='Bruker Daltonics instrument model'></msModel>\n" +
                "        </msInstrument>\n" +
                "        <['http://sashimi.sourceforge.net/schema_revision/mzXML_3.2']::dataProcessing>\n" +
                "            <['http://sashimi.sourceforge.net/schema_revision/mzXML_3.2']::software name='ProteoWizard' type='conversion' version='3.0.3421'></software>\n" +
                "            <['http://sashimi.sourceforge.net/schema_revision/mzXML_3.2']::processingOperation name='Conversion to mzML'></processingOperation>\n" +
                "        </dataProcessing>\n" +
                "        ";

        Assert.assertEquals(expectedHeader, reader.getHeader());
    }

    @Test
    public void test() throws Exception {

        Peak precursor;
        MsnSpectrum<SpectrumMetaData> spectrum;
        SpectrumMetaData metaData;
        double delta = 0.000001;

        spectrum = reader.next();
        spectrum = reader.next();
        spectrum = reader.next();
        spectrum = reader.next();

        Assert.assertFalse(reader.hasNext());

        reader.close();
    }
}
