package org.expasy.jpl.io.ms.reader;

import com.google.common.base.Optional;
import org.apache.commons.codec.binary.Base64;
import org.apache.commons.logging.Log;
import org.apache.commons.logging.LogFactory;
import org.expasy.jpl.commons.utils.BytesUtils;
import org.expasy.jpl.commons.utils.PrimitiveArrayUtils;
import org.expasy.jpl.commons.utils.RegexConstants;
import org.expasy.jpl.core.ms.lc.RetentionTime;
import org.expasy.jpl.core.ms.lc.RetentionTimeDiscrete;
import org.expasy.jpl.core.ms.lc.TimeUnit;
import org.expasy.jpl.core.ms.spectrasim.peakprocessor.PeakProcessorChain;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.Peak;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;
import org.expasy.jpl.io.MaxIterationCountAware;
import org.expasy.jpl.io.ms.reader.xml.XMLEventUtils;

import javax.xml.stream.XMLEventReader;
import javax.xml.stream.XMLInputFactory;
import javax.xml.stream.XMLStreamException;
import javax.xml.stream.events.Characters;
import javax.xml.stream.events.StartElement;
import javax.xml.stream.events.XMLEvent;
import java.io.*;
import java.net.URI;
import java.util.Arrays;
import java.util.EnumSet;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.zip.DataFormatException;

import static com.google.common.base.Preconditions.checkNotNull;
import static java.lang.StrictMath.abs;

/**
 * @author fnikitin
 * Date: 6/24/13
 */
public class MzxmlReader extends AbstractMsReader<FragmentAnnotation, MsnSpectrum> implements MaxIterationCountAware {

    private static final Log log = LogFactory.getLog(MzxmlReader.class);

    private static final Pattern DURATION_PATTERN = Pattern.compile("PT(" + RegexConstants.REAL + ")([SM])");

    private static final float DEFAULT_DELTA = 0.001f;

    public enum ConsistencyCheck {

        PEAKS_COUNT,
        LOWEST_MZ,
        HIGHEST_MZ,
        MOST_INTENSE_PEAK,
        TOTAL_ION_CURRENT
    }

    private XMLEventReader xmlEventReader;
    private int expectedScanNumber;
    private float delta;
    private double[] mzInts;
    private final Base64 base64;
    private Optional<MsnSpectrum> lastPrecursorSpectrum;
    private Optional<MsnSpectrum> previousSpectrum;
    private final Set<ConsistencyCheck> consistencyChecks;

    // global for consistency checks
    private StartElement startScan;

    public MzxmlReader(File file, PeakList.Precision precision) throws IOException {

        this(new FileReader(file), file.toURI(), precision);
    }

    public MzxmlReader(File file, PeakList.Precision precision, PeakProcessorChain<FragmentAnnotation> processorChain) throws IOException {

        this(new FileReader(file), file.toURI(), precision, processorChain);
    }

    private MzxmlReader(Reader reader, URI source, PeakList.Precision precision) throws IOException {

        this(reader, source, precision, new PeakProcessorChain<FragmentAnnotation>());
    }
    private MzxmlReader(Reader reader, URI source, PeakList.Precision precision, PeakProcessorChain<FragmentAnnotation> processorChain) throws IOException {

        super(reader, source, precision, processorChain);

        mzInts = new double[200];
        base64 = new Base64();

        lastPrecursorSpectrum = previousSpectrum = Optional.absent();
        delta = DEFAULT_DELTA;

        consistencyChecks = EnumSet.allOf(ConsistencyCheck.class);
    }

    /**
     * Create an instance of MzxmlReader that strictly checks that the decoded spectrum is consistent with xml <scan> attributes
     * (see also addConsistencyChecks()/removeConsistencyChecks() method)
     *
     * @param file      the mzxml file to read
     * @param precision the peak precision
     * @return MzxmlReader object
     * @throws IOException
     */
    public static MzxmlReader newStrictReader(File file, PeakList.Precision precision) throws IOException {

        return new MzxmlReader(file, precision);
    }

    /**
     * Create an instance of MzxmlReader that strictly checks that the decoded spectrum is consistent with xml <scan> attributes
     * (see also addConsistencyChecks()/removeConsistencyChecks() method)
     *
     * @param file      the mzxml file to read
     * @param precision the peak precision
     * @param processorChain PeakProcessorChain to process the peaks while reading
     * @return MzxmlReader object
     * @throws IOException
     */
    public static MzxmlReader newStrictReader(File file, PeakList.Precision precision, PeakProcessorChain<FragmentAnnotation> processorChain) throws IOException {

        return new MzxmlReader(file, precision, processorChain);
    }

    /**
     * Create an instance of MzxmlReader that does not check for inconsistencies
     *
     * @param file      the mzxml file to read
     * @param precision the peak precision
     * @return MzxmlReader object
     * @throws IOException
     */
    public static MzxmlReader newTolerantReader(File file, PeakList.Precision precision) throws IOException {

        MzxmlReader reader = new MzxmlReader(file, precision);

        reader.removeConsistencyChecks(EnumSet.allOf(ConsistencyCheck.class));

        return reader;
    }

    public void removeConsistencyChecks(Set<ConsistencyCheck> ccs) {

        checkNotNull(ccs);
        consistencyChecks.removeAll(ccs);
    }

    public void addConsistencyChecks(Set<ConsistencyCheck> ccs) {

        checkNotNull(ccs);
        consistencyChecks.addAll(ccs);
    }

    @Override
    protected void init(Reader reader, URI source) throws IOException {

        XMLInputFactory xmlif = XMLInputFactory.newInstance();
        xmlif.setProperty("javax.xml.stream.isCoalescing", Boolean.TRUE);

        try {

            LineNumberReader lnr = new LineNumberReader(reader);

            this.xmlEventReader = xmlif.createXMLEventReader(lnr);
            this.reader = lnr;
            context = new ParseContext(lnr, source);
        } catch (XMLStreamException e) {

            throw new IOException(e);
        }
    }

    public void setDelta(float delta) {

        this.delta = delta;
    }

    @Override
    public void close() throws IOException {

        try {

            xmlEventReader.close();
        } catch (XMLStreamException e) {

            throw new IOException(e);
        }
    }

    @Override
    protected String parseHeader(ParseContext context) throws IOException {

        Writer writer = new StringWriter();

        try {

            Optional<StartElement> optStartRun = XMLEventUtils.seekStartElement(xmlEventReader, "msRun");

            if (optStartRun.isPresent()) {

                StartElement startRun = optStartRun.get();
                context.setColumnNumber(startRun.getLocation().getColumnNumber());

                expectedScanNumber = Integer.parseInt(XMLEventUtils.getMandatoryAttribute(startRun, "scanCount"));

                startRun.writeAsEncodedUnicode(writer);

                XMLEventUtils.writeAllUntilStartElement(xmlEventReader, "scan", writer);

                writer.close();

                return writer.toString();
            }

            throw new XMLStreamException("missing msRun start element!");

        } catch (XMLStreamException e) {

            throw new IOException("error while seeking msRun from parseHeader()!", e);
        }
    }

    @Override
    public int getNumOfMaximumIteration() {

        return expectedScanNumber;
    }

    @Override
    public MsnSpectrum next() throws IOException {

        MsnSpectrum spectrum = super.next();

        consistencyChecks(spectrum);

        return spectrum;
    }

    @Override
    protected MsnSpectrum parseNextEntry(ParseContext context) throws IOException {

        SpectrumMetaData metadata = new SpectrumMetaData();

        metadata.setSpectrumIndex(context.getNumberOfParsedEntry());
        metadata.setSpectrumSource(context.getSource());

        try {

            // parse <scan>
            Optional<StartElement> optionalStartScan = XMLEventUtils.seekStartElement(xmlEventReader, "scan");

            if (!optionalStartScan.isPresent()) {

                context.setEndOfParsing(true);

                // no more spectrum to read
                return null;
            }

            startScan = optionalStartScan.get();

            // create new spectrum + set infos from scan attributes
            MsnSpectrum spectrum = newSpectrum(metadata, startScan);

            // parse <precursorMz>
            Optional<StartElement> optPrecMzStartElement = XMLEventUtils.nextStartElementIf(xmlEventReader, "precursorMz");

            if (optPrecMzStartElement.isPresent()) {

                // create new Precursor and set spectrum
                setNewSpectrumPrecursor(spectrum, optPrecMzStartElement.get());
            }

            // parse <peaks>
            StartElement startPeaks =
                    XMLEventUtils.getMandatoryXMLEvent(XMLEventUtils.nextStartElementIf(xmlEventReader, "peaks"), "missing <peaks> xml element!");

            // decode, [decompress] and add peaks to spectrum
            int peaksCount = Integer.parseInt(XMLEventUtils.getMandatoryAttribute(startScan, "peaksCount"));
            if (peaksCount > 0) {
                handlePeaks(spectrum, peaksCount, startPeaks);
            }

            // if previous spectrum is the precursor of the current one
            if (previousSpectrum.isPresent() && spectrum.getMsLevel() > previousSpectrum.get().getMsLevel()) {

                lastPrecursorSpectrum = Optional.of(previousSpectrum.get());
            }

            if (lastPrecursorSpectrum.isPresent()) {

                metadata.setParentScanNumber(lastPrecursorSpectrum.get().getMetaData().getScanNumbers().getFirst());
            }

            previousSpectrum = Optional.of(spectrum);

            return spectrum;

        } catch (XMLStreamException e) {

            throw new IOException(e);
        }
    }

    /**
     * Check for all spectrum consistencies
     *
     * @param spectrum the spectrum on which checks are done
     *
     * @throws IllegalStateException if xml stream error
     * @throws ConsistencyCheckException if a check reveals inconsistencies else warn the logger
     */
    protected void consistencyChecks(MsnSpectrum spectrum) {

        try {

            checkExpectedTIC(spectrum);
            checkExpectedPeakCounts(spectrum);
            checkExpectedLowestMz(spectrum);
            checkExpectedHighestMz(spectrum);
            checkExpectedMostIntensePeak(spectrum);
        } catch (XMLStreamException e) {

            throw new IllegalStateException(e);
        } catch (ConsistencyCheckException e) {

            if (!consistencyChecks.contains(e.getConsistencyCheck()))

                log.info(e.getShortMessage());
            else {

                throw e;
            }
        }
    }

    private void checkExpectedTIC(MsnSpectrum spectrum) throws XMLStreamException, ConsistencyCheckException {

        checkNotNull(startScan);

        double obs = spectrum.getTotalIonCurrent();

        Optional<String> opt = XMLEventUtils.getOptionalAttribute(startScan, "totIonCurrent");

        if (opt.isPresent()) {

            double exp = Double.parseDouble(opt.get());

            if (abs(obs - exp) > delta)
                throw new ConsistencyCheckException(ConsistencyCheck.TOTAL_ION_CURRENT, "The total ion current of scan " +
                        XMLEventUtils.getMandatoryAttribute(startScan, "num") + " (" + obs + ") is not equals to attribute 'totIonCurrent' (" + exp + ")!");
                        //"To disable this consistency check call reader.removeConsistencyChecks(EnumSet.of(ConsistencyCheck.TOTAL_ION_CURRENT))");
        }
    }

    private void checkExpectedPeakCounts(MsnSpectrum spectrum) throws XMLStreamException, ConsistencyCheckException {

        checkNotNull(startScan);

        int obs = spectrum.size();

        Optional<String> opt = XMLEventUtils.getOptionalAttribute(startScan, "peaksCount");

        if (opt.isPresent()) {

            double exp = Double.parseDouble(opt.get());

            if (obs != exp)
                throw new ConsistencyCheckException(ConsistencyCheck.PEAKS_COUNT, "The peaks count of scan " +
                        XMLEventUtils.getMandatoryAttribute(startScan, "num") + " (" + obs + ") is not equals to attribute 'peaksCount' (" + exp + ")!");
                        //"To disable this consistency check call reader.removeConsistencyChecks(EnumSet.of(ConsistencyCheck.PEAKS_COUNT))");
        }
    }

    private void checkExpectedLowestMz(MsnSpectrum spectrum) throws XMLStreamException, ConsistencyCheckException {

        checkNotNull(startScan);

        if (spectrum.size() > 0) {

            double obs = spectrum.getMz(0);

            Optional<String> opt = XMLEventUtils.getOptionalAttribute(startScan, "lowMz");

            if (opt.isPresent()) {

                double exp = Double.parseDouble(opt.get());

                if (abs(obs - exp) > delta)

                    throw new ConsistencyCheckException(ConsistencyCheck.LOWEST_MZ, "The first m/z peak of scan " +
                            XMLEventUtils.getMandatoryAttribute(startScan, "num") + " (" + obs + ") is not equals to attribute 'lowMz' (" + exp + ")!");
                            //"To disable this consistency check call reader.removeConsistencyChecks(EnumSet.of(ConsistencyCheck.LOWEST_MZ))");
            }
        }
    }

    private void checkExpectedHighestMz(MsnSpectrum spectrum) throws XMLStreamException, ConsistencyCheckException {

        checkNotNull(startScan);

        if (spectrum.size() > 0) {

            double obs = spectrum.getMz(spectrum.size() - 1);

            Optional<String> opt = XMLEventUtils.getOptionalAttribute(startScan, "highMz");

            if (opt.isPresent()) {

                double exp = Double.parseDouble(opt.get());

                if (abs(obs - exp) > delta)
                    throw new ConsistencyCheckException(ConsistencyCheck.HIGHEST_MZ, "The last m/z peak of scan " +
                            XMLEventUtils.getMandatoryAttribute(startScan, "num") + " (" + obs + ") is not equals to attribute 'highMz' (" + exp + ")!");
                            //"To disable this consistency check call reader.removeConsistencyChecks(EnumSet.of(ConsistencyCheck.HIGHEST_MZ))");
            }
        }
    }

    private void checkExpectedMostIntensePeak(MsnSpectrum spectrum) throws XMLStreamException, ConsistencyCheckException {

        checkNotNull(startScan);

        if (spectrum.size() > 0) {

            int mii = spectrum.getMostIntenseIndex();

            if (mii >= 0) {

                double obsMz = spectrum.getMz(mii);
                double obsIntensity = spectrum.getIntensity(mii);

                Optional<String> optMz = XMLEventUtils.getOptionalAttribute(startScan, "basePeakMz");
                Optional<String> optIntensity = XMLEventUtils.getOptionalAttribute(startScan, "basePeakIntensity");

                if (optMz.isPresent()) {

                    double expMz = Double.parseDouble(optMz.get());
                    if (abs(obsMz - expMz) > DEFAULT_DELTA)
                        throw new ConsistencyCheckException(ConsistencyCheck.MOST_INTENSE_PEAK, "The most intense peak m/z of scan " +
                                XMLEventUtils.getMandatoryAttribute(startScan, "num") + " (" + obsMz + ") is not equals to attribute 'basePeakMz' (" + expMz + ")!");
                                //"To disable this consistency check call reader.removeConsistencyChecks(EnumSet.of(ConsistencyCheck.MOST_INTENSE_PEAK))");

                    if (abs(obsMz - expMz) > delta)
                        throw new ConsistencyCheckException(ConsistencyCheck.MOST_INTENSE_PEAK, "The most intense peak of scan " +
                                XMLEventUtils.getMandatoryAttribute(startScan, "num") + " (m/z=" + obsMz + ") != 'basePeakMz' (m/z=" + expMz + " +/-" + delta + ")!");
                }

                if (optIntensity.isPresent()) {
                    double expIntensity = Double.parseDouble(optIntensity.get());

                    if (abs(obsIntensity - expIntensity) > DEFAULT_DELTA)
                        throw new ConsistencyCheckException(ConsistencyCheck.MOST_INTENSE_PEAK, "The most intense peak intensity of scan " +
                                XMLEventUtils.getMandatoryAttribute(startScan, "num") + " (" + obsIntensity + ") is not equals to attribute 'basePeakIntensity' (" + expIntensity + ")!");
                                //"To disable this consistency check call reader.removeConsistencyChecks(EnumSet.of(ConsistencyCheck.CONS))");

                    if (abs(obsIntensity - expIntensity) > delta)
                        throw new ConsistencyCheckException(ConsistencyCheck.MOST_INTENSE_PEAK, "The most intense peak of scan " +
                                XMLEventUtils.getMandatoryAttribute(startScan, "num") + " (intensity=" + obsIntensity + ") != 'basePeakIntensity' (intensity=" + expIntensity + " +/-" + delta + ")!");

                }
            }
        }

    }

    /**
     * Create a spectrum
     *
     * @param metadata    the spectrum metadata
     * @param scanElement the container providing data to spectrum
     * @return a new instance of MsnSpectrum<M>
     */
    protected MsnSpectrum newSpectrum(SpectrumMetaData metadata, StartElement scanElement) throws XMLStreamException {

        MsnSpectrum spectrum = new MsnSpectrum(metadata, precision);
        context.setColumnNumber(scanElement.getLocation().getColumnNumber());

        metadata.addScanNumber(Integer.parseInt(XMLEventUtils.getMandatoryAttribute(scanElement, "num")));
        spectrum.setMsLevel(Integer.parseInt(XMLEventUtils.getMandatoryAttribute(scanElement, "msLevel")));

        Optional<String> optRetentionTime = XMLEventUtils.getOptionalAttribute(scanElement, "retentionTime");

        if (optRetentionTime.isPresent()) {

            RetentionTime rt = mzXMLDuration2retentionTime(optRetentionTime.get());
            metadata.addRetentionTime(rt);
        }

        return spectrum;
    }

    private void setNewSpectrumPrecursor(MsnSpectrum spectrum, StartElement precMzStartElement) throws XMLStreamException {

        // get mandatory precursor intensity
        double precursorIntensity = Double.parseDouble(XMLEventUtils.getMandatoryAttribute(precMzStartElement, "precursorIntensity"));

        // get mandatory precursor mz
        double precursorMz = Double.parseDouble(XMLEventUtils.getMandatoryXMLEvent(XMLEventUtils.nextCharacters(xmlEventReader),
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
        Optional<String> optActivationMethod = XMLEventUtils.getOptionalAttribute(precMzStartElement, "activationMethod");

        if (optActivationMethod.isPresent()) {

            spectrum.getMetaData().setFragMethod(optActivationMethod.get());
        }

        spectrum.setPrecursor(precursor);
    }

    private void handlePeaks(MsnSpectrum spectrum, int expectedPeakCount, StartElement startPeaks) throws XMLStreamException {

        // parse precision for mzs and intensities primitives
        int bitPrecision = Integer.parseInt(XMLEventUtils.getMandatoryAttribute(startPeaks, "precision"));

        if (bitPrecision != 32 && bitPrecision != 64)
            throw newXMLStreamException(startPeaks, bitPrecision + ": illegal peaks precision!");

        // parse metadata about peak pair order
        String pairOrder = XMLEventUtils.getMandatoryAttribute(startPeaks, "pairOrder", "contentType");

        // decode only m/z-int peak pair order by now
        if (pairOrder.equals("m/z-int")) {

            // parse base64 peak content
            Characters peaksCharacters =
                    XMLEventUtils.getMandatoryXMLEvent(XMLEventUtils.seekNextCharacters(xmlEventReader), "missing <peaks> base64 data!");

            int bytePrecision = bitPrecision / 8;

            // decode [and uncompress] Base64 string peaks to bytes
            byte[] peaksBytes = decodePeaksCharacters(startPeaks, peaksCharacters, bytePrecision, expectedPeakCount);

            // 1st grow if needed (instanciate a bigger array)
            if (mzInts.length < expectedPeakCount * 2)
                mzInts = PrimitiveArrayUtils.grow(mzInts, expectedPeakCount * 2 - mzInts.length);

            // 2nd fill with 0
            Arrays.fill(mzInts, 0);

            // convert bytes to doubles and load mzInts array
            if (bytePrecision == 4)
                BytesUtils.quadsToDoubles(peaksBytes, mzInts);
            else
                BytesUtils.octetsToDoubles(peaksBytes, mzInts);

            // add peaks to spectrum
            addPeaksToSpectrum(spectrum, mzInts, expectedPeakCount);
        } else throw newXMLStreamException(startPeaks, pairOrder + ": cannot decode peaks pair order (only m/z-int)!");
    }

    private void addPeaksToSpectrum(MsnSpectrum spectrum, double[] mzIntensities, int peakCount) {

        checkNotNull(spectrum);

        for (int i = 0; i < peakCount * 2; i += 2) {

            spectrum.add(mzIntensities[i], mzIntensities[i + 1]);
        }
    }

    private byte[] decodePeaksCharacters(StartElement startPeaks, Characters peaksCharacters,
                                         int bytePrecision, int expectedPeakCount) throws XMLStreamException {

        Optional<String> optCompressedLen = XMLEventUtils.getOptionalAttribute(startPeaks, "compressedLen");

        int compressedLen = (optCompressedLen.isPresent()) ? Integer.parseInt(optCompressedLen.get()) : 0;

        String peaksBase64Data = peaksCharacters.getData();

        // Decode peaks base64 char data to bytes
        byte[] peaksBytes = base64.decode(peaksBase64Data);

        // Uncompression (optional)
        if (compressedLen > 0) {

            // 2 values per peak, precision/8 bytes per value
            int uncompressedLen = (expectedPeakCount * bytePrecision * 2);

            try {
                peaksBytes = BytesUtils.uncompress(peaksBytes, compressedLen, uncompressedLen);
            } catch (DataFormatException e) {

                throw newXMLStreamException(startPeaks, "Cannot uncompress peaks!");
            }
        }

        // m/z + int
        int expectedByteCount = expectedPeakCount * bytePrecision * 2;

        if (peaksBytes.length != expectedByteCount) {

            throw newXMLStreamException(peaksCharacters, "peak bytes expected=" + expectedByteCount + ", actual=" + peaksBytes.length
                    + ", actual base64 peaks=" + peaksBase64Data + ": error while parsing <peaks> characters!");
        }

        return peaksBytes;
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

    private XMLStreamException newXMLStreamException(XMLEvent event, String message) {

        context.setColumnNumber(event.getLocation().getColumnNumber());

        return new XMLStreamException(message);
    }

    public static class ConsistencyCheckException extends RuntimeException {

        private ConsistencyCheck consistencyCheck;
        private String shortMessage;

        ConsistencyCheckException(ConsistencyCheck consistencyCheck, String message) {

            super(message + "\n<Call method removeConsistencyChecks(EnumSet.of(ConsistencyCheck."
                    + consistencyCheck + ")) to disable this consistency check exception (logger will warn for potential inconsistencies)>");

            this.consistencyCheck = consistencyCheck;
            shortMessage = message;
        }

        private ConsistencyCheck getConsistencyCheck() {

            return consistencyCheck;
        }

        private String getShortMessage() {

            return shortMessage;
        }

    }
}
