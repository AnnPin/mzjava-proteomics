package org.expasy.mzjava.io.ms.reader;

import org.expasy.mzjava.core.ms.lc.RetentionTimeList;
import org.expasy.mzjava.core.ms.spectrasim.peakprocessor.PeakProcessorChain;
import org.expasy.mzjava.core.ms.spectrum.MsnSpectrum;
import org.expasy.mzjava.core.ms.spectrum.PeakList;
import org.expasy.mzjava.core.ms.spectrum.ScanNumberList;
import org.expasy.mzjava.core.ms.spectrum.annot.PeakAnnotation;
import org.expasy.mzjava.io.ms.reader.mgf.TitleParser;
import org.openide.util.Lookup;

import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.io.Reader;
import java.net.URI;
import java.util.ArrayList;
import java.util.List;

/**
 * @author fnikitin
 * @author ohorlache
 */
public class MgfReader<A extends PeakAnnotation> extends MgfReaderGeneric<A, MsnSpectrum<A>> {

    private final List<TitleParser> titleParsers;
    private TitleParser currentTitleParser;

    public MgfReader(File file, PeakList.Precision precision) throws IOException {

        this(new FileReader(file), file.toURI(), precision);
    }

    public MgfReader(File file, PeakList.Precision precision, PeakProcessorChain<A> processorChain) throws IOException {

        this(new FileReader(file), file.toURI(), precision, processorChain);
    }

    public MgfReader(Reader reader, URI spectraSource, PeakList.Precision precision) throws IOException {

        this(reader, spectraSource, precision, new PeakProcessorChain<A>());
    }

    public MgfReader(Reader reader, URI spectraSource, PeakList.Precision precision, PeakProcessorChain<A> processorChain) throws IOException {

        super(reader, spectraSource, precision, processorChain);

        titleParsers = new ArrayList<TitleParser>();

        Lookup lookup = Lookup.getDefault();

        for(TitleParser titleParser : lookup.lookupAll(TitleParser.class)) {

            addTitleParser(titleParser);
        }

        if (titleParsers.size() == 0) {

            throw new IllegalStateException("No TitleParser implementation class found: org.openide.util.Lookup has not" +
                    " properly worked (hint: check that Annotation Compiler Processing is enable)");

        } else {

            currentTitleParser = titleParsers.get(0);
        }
    }

    @Override
    protected MsnSpectrum<A> newSpectrum(ParseContext context, PeakList.Precision precision) {

        MsnSpectrum<A> spectrum = new MsnSpectrum<A>(precision);
        spectrum.setSpectrumIndex(context.getNumberOfParsedEntry());
        spectrum.setSpectrumSource(context.getSource());

        return spectrum;
    }

    @Override
    protected boolean parseTitleTag(String value, MsnSpectrum spectrum) {

        boolean parsed = currentTitleParser.parseTitle(value, spectrum);

        if (!parsed) {

            for (TitleParser titleParser : titleParsers) {

                if (titleParser.parseTitle(value, spectrum)) {

                    currentTitleParser = titleParser;
                    break;
                }
            }
        }

        spectrum.setComment(value);

        return parsed;
    }

    @Override
    protected void setRetentionTimes(MsnSpectrum spectrum, RetentionTimeList retentionTimeList) {

        spectrum.addRetentionTimes(retentionTimeList);
    }

    @Override
    protected void setScanNumbers(MsnSpectrum spectrum, ScanNumberList scanNumbers) {

        spectrum.addScanNumbers(scanNumbers);
    }

    public void addTitleParser(TitleParser parser) {

        titleParsers.add(parser);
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
