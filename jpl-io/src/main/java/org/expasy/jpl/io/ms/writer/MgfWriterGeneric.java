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
package org.expasy.jpl.io.ms.writer;

import org.expasy.jpl.commons.utils.NumberFormatFactory;
import org.expasy.jpl.core.ms.lc.RetentionTime;
import org.expasy.jpl.core.ms.lc.RetentionTimeDiscrete;
import org.expasy.jpl.core.ms.spectrum.*;
import org.expasy.jpl.core.ms.spectrum.annot.PeakAnnotation;

import java.io.IOException;
import java.io.Writer;
import java.text.NumberFormat;
import java.util.List;

import static com.google.common.base.Preconditions.checkNotNull;

/**
 * Default generic MGF writer.
 *
 * @author ohorlach
 * @author nikitin
 *
 * @version sqrt -1
 */
public class MgfWriterGeneric<M extends SpectrumMetaData> {

    private static NumberFormat RT_NUMBER_FORMAT = NumberFormatFactory.valueOf(2);

    private NumberFormat mzFormat;
    private NumberFormat intensityFormat;

    private final Writer writer;

    public MgfWriterGeneric(Writer writer, PeakList.Precision precision) {

        setMzFormat(PeakListPrecisionFormat.getMzFormat(precision));
        setIntensityFormat(PeakListPrecisionFormat.getIntensityFormat(precision));

        checkNotNull(writer);

        this.writer = writer;
    }

    public void setMzFormat(NumberFormat mzFormat) {

        this.mzFormat = mzFormat;
    }

    public void setIntensityFormat(NumberFormat intensityFormat) {

        this.intensityFormat = intensityFormat;
    }

    protected String formatMz(double mz) {

        return mzFormat.format(mz);
    }

    protected String formatIntensity(double intensity) {

        return intensityFormat.format(intensity);
    }

    public void write(Spectrum<? extends PeakAnnotation, M> spectrum) throws IOException {

        write(spectrum, spectrum.getMetaData());
    }

    public void write(PeakList peakList, M metaData) throws IOException {

        if (peakList.getMsLevel() >= 2) {

            writer.write("BEGIN IONS\n");
        }

        writeHeader(peakList, metaData, writer);
        writePeaks(peakList, writer);

        if (peakList.getMsLevel() >= 2) {

            writer.write("END IONS\n");
        }

        writer.write("\n");
    }

    private void writeHeader(PeakList peakList, M metaData, Writer writer) throws IOException {

        if (peakList.getMsLevel() == 1) {

            writeMs1Header(peakList, metaData, writer);
        } else {

            writeMs2Header(peakList, metaData, writer);
        }
    }

    protected void writeMs1Header(PeakList peakList, M metaData, Writer writer) throws IOException {

        writeCharge(peakList, metaData, writer);
    }

    protected void writeMs2Header(PeakList peakList, M metaData, Writer writer) throws IOException {

        writeTitle(peakList, metaData, writer);
        writePepmass(peakList, writer);
        writeCharge(peakList, metaData, writer);
        writeScans(peakList, metaData, writer);
        writeRtInSeconds(peakList, metaData, writer);
    }

    protected void writeTitle(PeakList peakList, M metaData, Writer writer) throws IOException {

        if (metaData.getComment().length() > 0) {
            writer.write("TITLE=");
            writer.write(metaData.getComment());
            writer.write("\n");
        } else {
            writer.write("TITLE=id:");
            writer.write(peakList.getId().toString());
            writer.write("\n");
        }
    }

    protected void writePepmass(PeakList peakList, Writer writer) throws IOException {

        Peak precursor = peakList.getPrecursor();

        writer.write("PEPMASS=");
        writer.write(formatMz(precursor.getMz()));
        writer.write("\t");
        writer.write(formatIntensity(precursor.getIntensity()));
        writer.write("\n");
    }

    protected void writeScans(PeakList peakList, M metaData, Writer writer) throws IOException {

        if (!metaData.getScanNumbers().isEmpty()) {

            List<ScanNumber> scanNumList = metaData.getScanNumbers();
            writer.write("SCANS=");
            boolean first = true;
            for (ScanNumber sn : scanNumList) {

                if (first) {

                    first = false;
                } else {

                    writer.write(",");
                }
                if (sn instanceof ScanNumberDiscrete) {

                    writer.write(Integer.toString(sn.getValue()));
                } else if (sn instanceof ScanNumberInterval) {

                    writer.write(Integer.toString(sn.getMinScanNumber()));
                    writer.write('-');
                    writer.write(Integer.toString(sn.getMaxScanNumber()));
                }
            }
            writer.write('\n');
        }
    }

    protected void writeRtInSeconds(PeakList peakList, M metaData, Writer writer) throws IOException {

        List<RetentionTime> retentionTimeList = metaData.getRetentionTimes();
        if (!retentionTimeList.isEmpty()) {

            writer.write("RTINSECONDS=");
            boolean first = true;
            for (RetentionTime rt : retentionTimeList) {

                if (first) {

                    first = false;
                } else {

                    writer.write(",");
                }

                if (rt instanceof RetentionTimeDiscrete) {

                    writer.write(RT_NUMBER_FORMAT.format(rt.getTime()));
                } else {

                    writer.write(RT_NUMBER_FORMAT.format(rt.getMinRetentionTime()));
                    writer.write('-');
                    writer.write(RT_NUMBER_FORMAT.format(rt.getMaxRetentionTime()));
                }
            }
            writer.write('\n');
        }
    }

    protected void writePeaks(PeakList peakList, Writer writer) throws IOException {

        for (int i = 0; i < peakList.size(); i++) {

            writePeak(peakList, i, writer);
        }
    }

    protected void writePeak(PeakList peakList, int peakIndex, Writer writer) throws IOException {

        this.writer.write(formatMz(peakList.getMzAt(peakIndex)));

        if (peakList.getTotalIonCurrent() > 0) {
            writer.write("\t");
            writer.write(formatIntensity(peakList.getIntensityAt(peakIndex)));
        }
        this.writer.write("\n");
    }

    protected void writeCharge(PeakList peakList, M metaData, Writer writer) throws IOException {

        int[] charges = peakList.getPrecursor().getChargeList();

        if (charges.length > 0) {

            writer.write("CHARGE=");

            boolean first = true;
            for (int charge : charges) {

                if (first) {

                    first = false;
                } else {

                    writer.write(", ");
                }
                writer.write(String.valueOf(Math.abs(charge)));

                if (charge > 0) {
                    writer.write('+');
                } else if (charge < 0) {

                    writer.write('-');
                }
            }
            writer.write('\n');
        }
    }

    public void writeComment(String comment) throws IOException {

        writer.write("COM=");
        writer.write(comment);
        writer.write("\n");
    }

    public void close() throws IOException {

        writer.close();
    }
}
