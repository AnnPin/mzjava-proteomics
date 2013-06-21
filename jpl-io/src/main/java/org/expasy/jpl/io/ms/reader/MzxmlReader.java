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


import org.expasy.jpl.commons.utils.RegexConstants;
import org.expasy.jpl.core.ms.lc.RetentionTime;
import org.expasy.jpl.core.ms.lc.RetentionTimeDiscrete;
import org.expasy.jpl.core.ms.lc.TimeUnit;
import org.expasy.jpl.core.ms.spectrum.*;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;
import org.expasy.jpl.io.MaxIterationCountAware;
import org.expasy.jpl.io.ms.MassSpectrumInfos;
import org.expasy.jpl.io.ms.jrap.*;

import java.io.File;
import java.io.IOException;
import java.util.regex.Matcher;
import java.util.regex.Pattern;


/**
 * A simple mzXML reader based on jrap
 * (http://sashimi.sourceforge.net/software_glossolalia.html#RAP).
 *
 * @author nikitin
 * @version 1.0
 */
public final class MzxmlReader extends AbstractMsReader<FragmentAnnotation, SpectrumMetaData, MsnSpectrum<SpectrumMetaData>> implements MaxIterationCountAware {

    /*
      * XML Duration Data Type is used to specify a time interval.
      *
      * The time interval is specified in the following form "PnYnMnDTnHnMnS"
      * where:
      *
      * P indicates the period (required) nY indicates the number of years nM
      * indicates the number of months nD indicates the number of days T
      * indicates the start of a time section (required if you are going to
      * specify hours, minutes, or seconds) nH indicates the number of hours nM
      * indicates the number of minutes nS indicates the number of seconds
      */
    /**
     * simplified pattern for mzXML retention time
     */
    private static final Pattern DURATION_PATTERN =
            Pattern.compile("PT(" + RegexConstants.REAL + ")([SM])");

    private File file;
    private ExtMSXMLParser jrapParser;
    private int lastSpectrum;
	private MassSpectrumInfos infos;

    public MzxmlReader(File file, PeakList.Precision precision) throws IOException {

        super(file, precision);

        this.file = file;

        init();
    }

    private void init() throws IOException {

	    // override the context
        context = new ParseContext(file.toURI());

        jrapParser = new ExtMSXMLParser(file.getAbsolutePath());
    }

    private static RetentionTime mzXMLDuration2retentionTime(
            final String duration) {

        if (duration == null) {
            throw new IllegalStateException("undefined retention time.");
        }

        final Matcher matcher = DURATION_PATTERN.matcher(duration);
        double retentionTime = 0;
        char retentionTimeUnit = 'S';

        if (matcher.matches()) {
            retentionTime = Double.parseDouble(matcher.group(1));
            retentionTimeUnit = matcher.group(2).charAt(0);
        }

        return new RetentionTimeDiscrete(retentionTime, (retentionTimeUnit == 'S') ? TimeUnit.SECOND : TimeUnit.MINUTE);
    }

	@Override
	protected String parseHeader(ParseContext context) throws IOException {

		return "";
	}

    private static String ParentType2String(int type) {
        switch (type) {
            case ParentFile.TYPE_RAW:
                return "RAWData";
            case ParentFile.TYPE_PROCESSED:
                return "processedData";
            default:
                throw new IllegalArgumentException(type + ": bad parent type");
        }
    }

    private MassSpectrumInfos parseExperimentInfos() {

        MassSpectrumInfos.Builder infosBuilder =
                new MassSpectrumInfos.Builder();

        infosBuilder.filename(file.getAbsolutePath());

        /** header infos */
        MZXMLFileInfo infos = jrapParser.getHeaderInfo();

        if (infos != null) {

            // data processing
            DataProcessingInfo dp = infos.getDataProcessing();

            if (dp != null) {
                SoftwareInfo[] softs = dp.getSoftwareUsed();

                if (softs != null && softs.length > 0) {
                    SoftwareInfo dpSoftInfos = softs[0];

                    infosBuilder.centroided(String.valueOf(dp.getCentroided()));

                    if (dpSoftInfos != null) {
                        infosBuilder.dpSoftName(dpSoftInfos.name).dpSoftType(
                                dpSoftInfos.type)
                                .dpSoftVersion(dpSoftInfos.version);
                    }
                }
            }

            // instrument infos
            MSInstrumentInfo instrInfos = infos.getInstrumentInfo();
            if (instrInfos != null) {
                SoftwareInfo msSoftInfos = instrInfos.getSoftwareInfo();

                infosBuilder.analyser(instrInfos.getMassAnalyzer()).detector(
                        instrInfos.getDetector()).ionisation(
                        instrInfos.getIonization()).manufacturer(
                        instrInfos.getManufacturer())
                        .msModel(instrInfos.getModel());

                if (msSoftInfos != null) {
                    infosBuilder.msSoftName(msSoftInfos.name).msSoftType(
                            msSoftInfos.type).msSoftVersion(msSoftInfos.version);
                }
            }

            ParentFile parent = infos.getParentFiles()[0];
            infosBuilder.fileParent(parent.getURI()).fileParentType(
                    ParentType2String(parent.getType()));
        }

        if (jrapParser.getScanCount() > 0) {
            infosBuilder.scanCount(String.valueOf(jrapParser.getScanCount()));
        }

        return infosBuilder.build();
    }

    @Override
    protected MsnSpectrum<SpectrumMetaData> parseNextEntry(ParseContext context) throws IOException {

        int spectraIndex = context.getNumberOfEntryParsed();

        // no more spectra
        if (spectraIndex > jrapParser.getScanCount()
                || context.getNumberOfEntryParsed() >= jrapParser.getScanCount()) {
            return null;
        }

        // get the next scan
        ExtScan s = jrapParser.rap(spectraIndex + 1);

        MsnSpectrum<SpectrumMetaData> spectrum;
        SpectrumMetaData metaData = new SpectrumMetaData();
        metaData.setSpectrumIndex(spectraIndex);
        metaData.setSpectrumSource(context.getSource());

        // make peak list
        if (s.getPeaksCount() == 0) {

            spectrum = new MsnSpectrum<SpectrumMetaData>(metaData, precision);
            spectrum.setMsLevel(s.getMsLevel());
        } else {

            spectrum = new MsnSpectrum<SpectrumMetaData>(metaData, s.getPeaksCount(), precision);
            spectrum.setMsLevel(s.getMsLevel());

            double[][] mzsAndIntensities = s.getDoubleMassIntensityList();

            if (mzsAndIntensities != null) {

	            addPeaksToSpectrum(spectrum, mzsAndIntensities[0], mzsAndIntensities[1]);
            }

            // the following is true when same peak has already been inserted reducing the peak list
            /*if (s.getPeaksCount() != spectrum.size()) {

                System.err.println("parsed peaks count="
                        + spectrum.size() + ", expected=" + s.getPeaksCount());
            } */
        }

        metaData.addScanNumber(s.getNum());

        // set RT
        String rtString = s.getRetentionTime();
        RetentionTime rt;

        // make RT adn set scan if defined
        if (rtString != null) {
            rt = mzXMLDuration2retentionTime(rtString);
            metaData.addRetentionTime(rt);
        }

        if (s.getMsLevel() >= 2) {
            int charge = (s.getPrecursorCharge() < 0) ? 0 : s.getPrecursorCharge();

            double precIntensity = s.getPrecursorIntensity();

            Peak precursor = spectrum.getPrecursor();
            precursor.setMzAndCharge(s.getPrecursorMz(), charge);

            if (precIntensity != -1) {
                precursor.setIntensity(precIntensity);
            }
            metaData.setFragMethod(s.getActivationMethod());

            // get the scan number
            int scanNumber = s.getNum();

            if (scanNumber > 1
                    && s.getMsLevel() > jrapParser.rap(scanNumber - 1).getMsLevel()) {
                lastSpectrum = jrapParser.rap(scanNumber - 1).getNum();
            }

            metaData.setParentScanNumber(new ScanNumberDiscrete(lastSpectrum));
        }

        // set base base peak intensity if defined
        if (s.getBasePeakIntensity() > 0) {
            metaData.setBasePeakIntensity(s.getBasePeakIntensity());
        }
        // set base base peak mz if defined
        if (s.getBasePeakMz() > 0) {
            metaData.setBasePeakMz(s.getBasePeakMz());
        }

        return spectrum;
    }

    public MassSpectrumInfos getExperimentInfos() {

        if (infos == null) {

	        infos = parseExperimentInfos();
        }

        return infos;
    }

    @Override
    public int getNumOfMaximumIteration() {

        return jrapParser.getScanCount();
    }
}
