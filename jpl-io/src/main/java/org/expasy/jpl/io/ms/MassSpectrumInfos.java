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
package org.expasy.jpl.io.ms;


import com.google.common.base.Function;
import org.expasy.jpl.commons.builder.BuilderException;

import java.io.Serializable;
import java.util.Map;
import java.util.Properties;


/**
 * In this object we store, the main informations about Mass Spectrometry
 * experiment.
 *
 * <p>
 * All fields are fixed and typed.
 * </p>
 *
 * <pre>
 * // get any string typed field
 * infos.getValue(MassSpectrumInfos.MS_MANUFACTURER);
 *
 * // other non string field are accessible like above
 * int count = infos.getValue(MassSpectrumInfos.SCAN_COUNT));
 *
 * // or from specific method
 * count = infos.getScanCount());
 * </pre>
 *
 * @author nikitin
 *
 * @version 1.0
 *
 */
public final class MassSpectrumInfos implements Serializable {

    private static final long serialVersionUID = 1L;

    /*private static final DataTableFactory ANNOT_FACTORY;
    private static final DataTableFactory.TypeManager TYPED_FIELD_MANAGER =
            DataTableFactory.TypeManager.getInstance();
    */
    public enum ParentType {
        RAW,
        PROCESSED
    }

    // Field names based on mzXML
    public static final String FILE_NAME = "Filename";
    public static final String SCAN_COUNT = "ScanCount";
    public static final String FILE_PARENT = "ParentFile";
    public static final String FILE_PARENT_TYPE = "ParentFileType";

    public static final String MS_MANUFACTURER = "Manufacturer";
    public static final String MS_MODEL = "Model";
    public static final String MS_IONISATION = "Ionisation";
    public static final String MS_ANALYSER = "MassAnalyser";
    public static final String MS_DETECTOR = "Detector";
    public static final String MS_SW_TYPE = "MSSoftType";
    public static final String MS_SW_NAME = "MSSoftName";
    public static final String MS_SW_VERSION = "MSSoftVersion";
    public static final String DATA_PROC_CENTROIDED = "Centroided";
    public static final String DATA_PROC_SW_TYPE = "DPSoftType";
    public static final String DATA_PROC_SW_NAME = "DPSoftName";
    public static final String DATA_PROC_SW_VERSION = "DPSoftVersion";

    private Properties props;

    public static class Builder {

        private final Properties props = new Properties();

        public Builder() {
            props.clear();
        }

        public Builder filename(String filename) {
            props.setProperty(FILE_NAME, filename);
            return this;
        }

        public Builder scanCount(String scanCount) {
            props.setProperty(SCAN_COUNT, scanCount);
            return this;
        }

        public Builder fileParent(String fileParent) {
            props.setProperty(FILE_PARENT, fileParent);
            return this;
        }

        public Builder fileParentType(String fileType) {
            props.setProperty(FILE_PARENT_TYPE, fileType);
            return this;
        }

        public Builder manufacturer(String manufacturer) {
            props.setProperty(MS_MANUFACTURER, manufacturer);
            return this;
        }

        public Builder msModel(String msModel) {
            props.setProperty(MS_MODEL, msModel);
            return this;
        }

        public Builder ionisation(String ionisation) {
            props.setProperty(MS_IONISATION, ionisation);
            return this;
        }

        public Builder analyser(String analyser) {
            props.setProperty(MS_ANALYSER, analyser);
            return this;
        }

        public Builder detector(String detector) {
            props.setProperty(MS_DETECTOR, detector);
            return this;
        }

        public Builder msSoftType(String type) {
            props.setProperty(MS_SW_TYPE, type);
            return this;
        }

        public Builder msSoftName(String name) {
            props.setProperty(MS_SW_NAME, name);
            return this;
        }

        public Builder msSoftVersion(String version) {
            props.setProperty(MS_SW_VERSION, version);
            return this;
        }

        public Builder centroided(String centroided) {
            if (centroided.equals("1")) {
                props.setProperty(DATA_PROC_CENTROIDED, "true");
            } else if (centroided.equals("0")) {
                props.setProperty(DATA_PROC_CENTROIDED, "false");
            } else {
                props.setProperty(DATA_PROC_CENTROIDED, centroided);
            }
            return this;
        }

        public Builder dpSoftType(String type) {
            props.setProperty(DATA_PROC_SW_TYPE, type);
            return this;
        }

        public Builder dpSoftName(String name) {
            props.setProperty(DATA_PROC_SW_NAME, name);
            return this;
        }

        public Builder dpSoftVersion(String version) {
            props.setProperty(DATA_PROC_SW_VERSION, version);
            return this;
        }

        public MassSpectrumInfos build() throws BuilderException {

            return new MassSpectrumInfos(this);
        }
    }

    public MassSpectrumInfos(Builder builder) {

        props = builder.props;
    }

    public String getValue(String key) {

        if (!props.containsKey(key)) {
            return "";
        }
        return props.getProperty(key);
    }

    public int getScanCount() {

        return Integer.parseInt(getValue(SCAN_COUNT));
    }

    public boolean isCentroided() {

        return Boolean.parseBoolean(getValue(DATA_PROC_CENTROIDED));
    }

    @Override
    public String toString() {
        return "MassSpectrumInfos{" +
                "props=" + props +
                '}';
    }
}
