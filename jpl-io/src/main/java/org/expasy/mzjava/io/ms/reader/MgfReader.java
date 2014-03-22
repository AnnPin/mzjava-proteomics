package org.expasy.mzjava.io.ms.reader;

import org.expasy.mzjava.core.ms.lc.RetentionTimeList;
import org.expasy.mzjava.core.ms.spectrasim.peakprocessor.PeakProcessorChain;
import org.expasy.mzjava.core.ms.spectrum.MsnSpectrum;
import org.expasy.mzjava.core.ms.spectrum.PeakList;
import org.expasy.mzjava.core.ms.spectrum.ScanNumberList;
import org.expasy.mzjava.core.ms.spectrum.annot.PeakAnnotation;

import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.io.Reader;
import java.net.URI;

/**
 * @author fnikitin
 * @author Oliver Horlacher
 */
public class MgfReader<A extends PeakAnnotation> extends AbstractMgfReader<A, MsnSpectrum<A>> {

    public MgfReader(File file, PeakList.Precision precision) throws IOException {

        this(new FileReader(file), file.toURI(), precision);
    }

    public MgfReader(File file, PeakList.Precision precision, PeakProcessorChain<A> processorChain) throws IOException {

        super(new FileReader(file), file.toURI(), precision, processorChain);
    }

    public MgfReader(Reader reader, URI spectraSource, PeakList.Precision precision) throws IOException {

        super(reader, spectraSource, precision, new PeakProcessorChain<A>());
    }

    @Override
    protected MsnSpectrum<A> newSpectrum(ParseContext context, PeakList.Precision precision) {

        MsnSpectrum<A> spectrum = new MsnSpectrum<A>(precision);
        spectrum.setSpectrumIndex(context.getNumberOfParsedEntry());
        spectrum.setSpectrumSource(context.getSource());

        return spectrum;
    }

    @Override
    protected void setRetentionTimes(MsnSpectrum spectrum, RetentionTimeList retentionTimeList) {

        spectrum.addRetentionTimes(retentionTimeList);
    }

    @Override
    protected void setScanNumbers(MsnSpectrum spectrum, ScanNumberList scanNumbers) {

        spectrum.addScanNumbers(scanNumbers);
    }

    /**
     * Overridden so that the compiler knows that MsnSpectra are returned by next().
     * If this method is missing the compiler thinks Spectrum are returned
     *
     * @inheritDoc
     */
    @Override
    public MsnSpectrum<A> next() throws IOException {

        return super.next();
    }
}
