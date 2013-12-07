package org.expasy.jpl.io.ms.reader;

import org.expasy.jpl.core.ms.spectrasim.peakprocessor.PeakProcessorChain;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;

import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.io.Reader;
import java.net.URI;

/**
 * @author fnikitin
 * @author ohorlache
 */
public class MgfReader extends MgfReaderGeneric<FragmentAnnotation, SpectrumMetaData, MsnSpectrum> {

    public MgfReader(File file, PeakList.Precision precision) throws IOException {

        this(new FileReader(file), file.toURI(), precision);
    }

    public MgfReader(File file, PeakList.Precision precision, PeakProcessorChain<FragmentAnnotation> processorChain) throws IOException {

        this(new FileReader(file), file.toURI(), precision, processorChain);
    }

    public MgfReader(Reader reader, URI spectraSource, PeakList.Precision precision) throws IOException {

        this(reader, spectraSource, precision, new PeakProcessorChain<FragmentAnnotation>());
    }

    public MgfReader(Reader reader, URI spectraSource, PeakList.Precision precision, PeakProcessorChain<FragmentAnnotation> processorChain) throws IOException {

        super(reader, spectraSource, precision, processorChain);
    }

    @Override
    protected MsnSpectrum newSpectrum(ParseContext context, PeakList.Precision precision) {

        SpectrumMetaData metaData = new SpectrumMetaData();
        metaData.setSpectrumIndex(context.getNumberOfParsedEntry());
        metaData.setSpectrumSource(context.getSource());

        return new MsnSpectrum(metaData, precision);
    }


}
