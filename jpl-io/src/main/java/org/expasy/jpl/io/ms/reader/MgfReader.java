package org.expasy.jpl.io.ms.reader;

import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;

import java.io.File;
import java.io.IOException;
import java.io.Reader;
import java.net.URI;

/**
 * @author fnikitin
 * Date: 6/11/13
 */
public class MgfReader extends MgfReaderGeneric<FragmentAnnotation, SpectrumMetaData, MsnSpectrum<SpectrumMetaData>> {

    public MgfReader(File file, PeakList.Precision precision) throws IOException {
        super(file, precision);
    }

    public MgfReader(Reader reader, URI spectraSource, PeakList.Precision precision) throws IOException {
        super(reader, spectraSource, precision);
    }

    protected MsnSpectrum<SpectrumMetaData> newSpectrum(ParseContext context, PeakList.Precision precision) {

        SpectrumMetaData metaData = new SpectrumMetaData();
        metaData.setSpectrumIndex(context.getNumberOfParsedEntry());
        metaData.setSpectrumSource(context.getSource());

        return new MsnSpectrum<SpectrumMetaData>(metaData, precision);
    }
}
