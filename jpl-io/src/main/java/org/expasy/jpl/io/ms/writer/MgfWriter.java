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

import java.io.File;
import java.io.FileWriter;
import java.io.IOException;
import java.io.Writer;
import java.text.NumberFormat;
import java.util.List;


/**
 * MGF Writer
 *
 * @author nikitin
 * @author ohorlach
 *
 * @version 1.0
 *
 */
public class MgfWriter extends AbstractMgfWriter<SpectrumMetaData> {

	private static NumberFormat RT_NUMBER_FORMAT = NumberFormatFactory.valueOf(2);

    public MgfWriter(Writer writer, PeakList.Precision precision) {

        super(writer, precision);
    }

    public MgfWriter(File file, boolean append, PeakList.Precision precision) throws IOException {

        this(new FileWriter(file, append), precision);
    }

    protected void writeScans(PeakList peakList, SpectrumMetaData metaData, Writer writer) throws IOException {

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

    protected void writeRtInSeconds(PeakList peakList, SpectrumMetaData metaData, Writer writer) throws IOException {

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

                    //writer.write(String.valueOf(rt.getTime()));
                    writer.write(RT_NUMBER_FORMAT.format(rt.getTime()));
                } else {

                    //writer.write(String.valueOf(rt.getMinRetentionTime()));
	                writer.write(RT_NUMBER_FORMAT.format(rt.getMinRetentionTime()));
	                writer.write('-');
                    //writer.write(String.valueOf(rt.getMaxRetentionTime()));
	                writer.write(RT_NUMBER_FORMAT.format(rt.getMaxRetentionTime()));
                }
            }
            writer.write('\n');
        }
    }
}
