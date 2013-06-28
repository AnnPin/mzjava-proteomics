package org.expasy.jpl.io.ms.reader;

import com.google.common.base.Optional;
import org.expasy.jpl.commons.utils.RegexConstants;
import org.expasy.jpl.core.ms.lc.RetentionTime;
import org.expasy.jpl.core.ms.lc.RetentionTimeDiscrete;
import org.expasy.jpl.core.ms.lc.TimeUnit;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.Peak;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;
import org.expasy.jpl.io.MaxIterationCountAware;
import org.expasy.jpl.io.ms.jrap.Base64;
import org.expasy.jpl.io.ms.jrap.Bytes;
import org.expasy.jpl.io.ms.reader.xml.XMLEventUtils;

import javax.xml.stream.XMLEventReader;
import javax.xml.stream.XMLInputFactory;
import javax.xml.stream.XMLStreamException;
import javax.xml.stream.events.Characters;
import javax.xml.stream.events.StartElement;
import javax.xml.stream.events.XMLEvent;
import java.io.*;
import java.net.URI;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.zip.DataFormatException;

/**
 * @author fnikitin
 * Date: 6/24/13
 */
public class MzxmlReader<M extends SpectrumMetaData> extends AbstractMsReader<FragmentAnnotation, M, MsnSpectrum<M>> implements MaxIterationCountAware {

    private static final Pattern DURATION_PATTERN = Pattern.compile("PT(" + RegexConstants.REAL + ")([SM])");

    private XMLEventReader reader;
    private int expectedScanNumber;

    protected MzxmlReader(File file, PeakList.Precision precision) throws IOException {

        super(file, precision);
    }

    @Override
    protected void init(Reader reader, URI source) throws IOException {

        XMLInputFactory xmlif = XMLInputFactory.newInstance();
        xmlif.setProperty("javax.xml.stream.isCoalescing", Boolean.TRUE);

        try {

            LineNumberReader lnr = new LineNumberReader(reader);

            this.reader = xmlif.createXMLEventReader(lnr);

            context = new ParseContext(lnr, source);

        } catch (XMLStreamException e) {

            throw new IOException(e);
        }
    }

    @Override
    protected String parseHeader(ParseContext context) throws IOException {

        Writer writer = new StringWriter();

        try {

            Optional<StartElement> optStartRun = XMLEventUtils.seekStartElement(reader, "msRun");

            if (optStartRun.isPresent()) {

                StartElement startRun = optStartRun.get();

                expectedScanNumber = Integer.parseInt(getMandatoryAttribute(startRun, "scanCount"));

                startRun.writeAsEncodedUnicode(writer);

                XMLEventUtils.writeAllUntilStartElement(reader, "scan", writer);

                writer.close();

                return writer.toString();
            } else {

                throw new XMLStreamException("missing msRun start element!");
            }
        } catch (XMLStreamException e) {

            throw new IOException("error while seeking msRun from parseHeader()!", e);
        }
    }

    @Override
    public int getNumOfMaximumIteration() {

        return expectedScanNumber;
    }

    @Override
    protected MsnSpectrum<M> parseNextEntry(ParseContext context) throws IOException {

        M metadata = newSpectrumMetaData();

        metadata.setSpectrumIndex(context.getNumberOfParsedEntry());
        metadata.setSpectrumSource(context.getSource());

        try {

            // parse <scan>
            Optional<StartElement> optionalStartScan = XMLEventUtils.seekStartElement(reader, "scan");

            if (!optionalStartScan.isPresent()) {

                context.setEndOfParsing(true);

                // no more spectrum to read
                return null;
            }

            StartElement startScan = optionalStartScan.get();

            // create new spectrum + set infos from scan attributes
            MsnSpectrum<M> spectrum = newSpectrum(metadata, startScan);

            if (spectrum.getMsLevel() > 1) {

                // parse <precursorMz>
                Optional<StartElement> optPrecMzStartElement = XMLEventUtils.nextStartElementIf(reader, "precursorMz");

                if (optPrecMzStartElement.isPresent()) {

                    // create new Precursor and set spectrum
                    setNewSpectrumPrecursor(spectrum, optPrecMzStartElement.get());
                }
            }

            // parse <peaks>
            StartElement startPeaks =
                    getMandatoryXMLEvent(XMLEventUtils.nextStartElementIf(reader, "peaks"), "missing <peaks> xml element!");

            // decode, [decompress] and add peaks to spectrum
            handlePeaks(spectrum, Integer.parseInt(getMandatoryAttribute(startScan, "peaksCount")), startPeaks);

            return spectrum;

        } catch (XMLStreamException e) {

            throw new IOException(e);
        }
    }

    /**
     * @return a new M that extends SpectrumMetaData
     */
    protected M newSpectrumMetaData() {

        //noinspection unchecked
        return (M) new SpectrumMetaData();
    }

    /**
     * Create a spectrum
     *
     * @param metadata the spectrum metadata
     * @param scanElement the container providing data to spectrum
     * @return a new instance of MsnSpectrum<M>
     */
    protected MsnSpectrum<M> newSpectrum(M metadata, StartElement scanElement) throws XMLStreamException {

        MsnSpectrum<M> spectrum = new MsnSpectrum<M>(metadata, precision);

        metadata.addScanNumber(Integer.parseInt(getMandatoryAttribute(scanElement, "num")));
        spectrum.setMsLevel(Integer.parseInt(getMandatoryAttribute(scanElement, "msLevel")));

        Optional<String> optRetentionTime = XMLEventUtils.getOptionalAttribute(scanElement, "retentionTime");

        if (optRetentionTime.isPresent()) {

            RetentionTime rt = mzXMLDuration2retentionTime(optRetentionTime.get());
            metadata.addRetentionTime(rt);
        }

        return spectrum;
    }

    private void setNewSpectrumPrecursor(MsnSpectrum<M> spectrum, StartElement precMzStartElement) throws XMLStreamException {

        // get mandatory precursor intensity
        double precursorIntensity = Double.parseDouble(getMandatoryAttribute(precMzStartElement, "precursorIntensity"));

        // get mandatory precursor mz
        double precursorMz = Double.parseDouble(getMandatoryXMLEvent(XMLEventUtils.nextCharacters(reader),
                "missing precursor mz value!").getData());

        // get optional charge
        Optional<String> optPrecursorCharge = XMLEventUtils.getOptionalAttribute(precMzStartElement, "precursorCharge");

        Peak precursor;
        if (optPrecursorCharge.isPresent()) {

            int precursorCharge = Integer.parseInt(optPrecursorCharge.get());

            precursor = new Peak(precursorMz, precursorIntensity, precursorCharge);
        } else {

            precursor = new Peak(precursorMz, precursorIntensity);
        }

        // get optional activation method
        Optional<String> optActivationMethod = XMLEventUtils.getOptionalAttribute(precMzStartElement,"activationMethod");

        if (optActivationMethod.isPresent()) {

            spectrum.getMetaData().setFragMethod(optActivationMethod.get());
        }

        spectrum.setPrecursor(precursor);
    }

    private void handlePeaks(MsnSpectrum<M> spectrum, int expectedPeakCount, StartElement startPeaks) throws XMLStreamException {

        // parse attributes
        int bitPrecision = Integer.parseInt(getMandatoryAttribute(startPeaks, "precision"));
        String pairOrder = getMandatoryAttribute(startPeaks, "pairOrder");

        // parse characters
        Characters peaksCharacters =
                getMandatoryXMLEvent(XMLEventUtils.seekNextCharacters(reader), "missing <peaks> base64 data!");

        if (pairOrder.equals("m/z-int")) {

            int bytePrecision = bitPrecision / 8;

            // decode [and uncompress] Base64 string peaks to bytes
            byte[] peaksBytes = decodePeaksCharacters(startPeaks, peaksCharacters, bytePrecision,
                    expectedPeakCount);

            // add peaks to spectrum
            addmMzIntPairOrderEncodedPeaks(spectrum, peaksBytes, expectedPeakCount, bytePrecision);
        }
        else
            throw newXMLStreamException(startPeaks, "decode only m/z-int pairOrder peaks!");
    }

    private byte[] decodePeaksCharacters(StartElement startPeaks, Characters peaksCharacters,
                                       int bytePrecision, int expectedPeakCount) throws XMLStreamException {

        Optional<String> optCompressedLen = XMLEventUtils.getOptionalAttribute(startPeaks, "compressedLen");

        int compressedLen = (optCompressedLen.isPresent()) ? Integer.parseInt(optCompressedLen.get()) : 0;

        String peaksBase64Data = peaksCharacters.getData();

        // Decode peaks base64 char data to bytes
        byte[] peaksBytes = Base64.decode(peaksBase64Data);

        // Uncompression (optional)
        if (compressedLen > 0) {

            // 2 values per peak, precision/8 bytes per value
            int uncompressedLen = (expectedPeakCount * bytePrecision * 2);

            try {
                peaksBytes = Bytes.uncompress(peaksBytes, compressedLen, uncompressedLen);
            } catch (DataFormatException e) {

                throw newXMLStreamException(startPeaks, "Cannot uncompress peaks!");
            }
        }

        // m/z + int
        int expectedByteCount = expectedPeakCount * bytePrecision * 2;

        if (peaksBytes.length != expectedByteCount) {

            throw newXMLStreamException(peaksCharacters, "peak bytes expected="+expectedByteCount+", actual="+peaksBytes.length
                    +", actual base64 peaks="+peaksBase64Data+": error while parsing <peaks> characters!");
        }

        return peaksBytes;
    }

    protected void addmMzIntPairOrderEncodedPeaks(MsnSpectrum<M> spectrum, byte[] peaksBytes,
                                      int expectedPeakCount, int bytePrecision) {

        double[][] mzsAndIntensities = Bytes.byteQuadsToMzIntDoubles(peaksBytes, expectedPeakCount, bytePrecision);

        if (mzsAndIntensities != null) {

            addPeaksToSpectrum(spectrum, mzsAndIntensities[0], mzsAndIntensities[1]);
        }
    }

    private static RetentionTime mzXMLDuration2retentionTime(
            final String duration) {

        Matcher matcher = DURATION_PATTERN.matcher(duration);
        double retentionTime = 0;
        char retentionTimeUnit = 'S';

        if (matcher.matches()) {
            retentionTime = Double.parseDouble(matcher.group(1));
            retentionTimeUnit = matcher.group(2).charAt(0);
        }

        return new RetentionTimeDiscrete(retentionTime, (retentionTimeUnit == 'S') ? TimeUnit.SECOND : TimeUnit.MINUTE);
    }

    private String getMandatoryAttribute(StartElement startElement, String attributeName) throws XMLStreamException {

        Optional<String> optAttribute = XMLEventUtils.getOptionalAttribute(startElement, attributeName);

        if (optAttribute.isPresent()) {

            return optAttribute.get();
        }

        throw newXMLStreamException(startElement,"mandatory attribute "+attributeName+" is missing from start element "+startElement.getName().getLocalPart()+"!");
    }

    private <E extends XMLEvent> E getMandatoryXMLEvent(Optional<E> mandatoryEvent, String message) throws XMLStreamException {

        if (mandatoryEvent.isPresent()) {

            return mandatoryEvent.get();
        }

        throw newXMLStreamException(mandatoryEvent.get(), message + ": XMLEvent is missing!");
    }

    private XMLStreamException newXMLStreamException(XMLEvent event, String message) {

        context.setColumnNumber(event.getLocation().getColumnNumber());

        return new XMLStreamException(message);
    }
}
