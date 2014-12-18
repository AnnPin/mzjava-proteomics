/**
 * Copyright (c) 2010, SIB. All rights reserved.
 *
 * SIB (Swiss Institute of Bioinformatics) - http://www.isb-sib.ch Host -
 * http://mzjava.expasy.org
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
package org.expasy.mzjava.proteomics.ms.ident;

import com.google.common.base.Optional;
import org.expasy.mzjava.core.mol.MassCalculator;
import org.expasy.mzjava.core.ms.spectrum.*;

/**
 * @author Oliver Horlacher
 * @version 1.0
 */
public class SpectrumIdentifier {

    private String spectrum = null;
    private String name = "";
    private final ScanNumberList scanNumbers = new ScanNumberList();
    private final RetentionTimeList retentionTimes = new RetentionTimeList();
    private double precursorNeutralMass = 0;
    private double precursorIntensity = 0;
    private double precursorMz = 0;
    private int assumedCharge = 0;
    private int index = -1;

    public Optional<String> getSpectrumFile() {
        return spectrumFile;
    }

    public void setSpectrumFile(String spectrumFile) {
        this.spectrumFile = Optional.fromNullable(spectrumFile);
    }

    private Optional<String> spectrumFile;


    public String getSpectrum() {
        return spectrum;
    }

    public void setSpectrum(String spectrum) {
        this.spectrum = spectrum;
    }

    public ScanNumberList getScanNumbers() {

        return scanNumbers;
    }

    public void addScanNumbers(ScanNumberList scanNumbers) {

        this.scanNumbers.addAll(scanNumbers);
    }

    public void addScanNumber(ScanNumber scanNumber) {

        this.scanNumbers.add(scanNumber);
    }

    public void addScanNumber(int scanNumber) {

        this.scanNumbers.add(scanNumber);
    }

    public void addRetentionTime(double time, TimeUnit timeUnit) {

        retentionTimes.add(new RetentionTimeDiscrete(time, timeUnit));
    }

    public void addRetentionTime(RetentionTime retentionTime) {

        retentionTimes.add(retentionTime);
    }

    public RetentionTimeList getRetentionTimes() {

        return retentionTimes;
    }

    public double getPrecursorNeutralMass() {

        return precursorNeutralMass;
    }

    //review don't calculate
    public void setPrecursorNeutralMass(double precursorNeutralMass) {

        this.precursorNeutralMass = precursorNeutralMass;
        if (assumedCharge>0) {
            precursorMz = precursorNeutralMass/assumedCharge + MassCalculator.PROTON_MASS;
        }
    }

    public double getPrecursorMz() {

        return precursorMz;
    }

    public void setPrecursorMz(double precursorMz) {

        this.precursorMz = precursorMz;
        if (assumedCharge>0) {
            precursorNeutralMass = (precursorMz - MassCalculator.PROTON_MASS)*assumedCharge ;
        }
    }

    public int getAssumedCharge() {

        return assumedCharge;
    }

    public void setAssumedCharge(int assumedCharge) {

        this.assumedCharge = assumedCharge;
    }

    public int getIndex() {

        return index;
    }

    public void setIndex(int index) {

        this.index = index;
    }

    public double getPrecursorIntensity() {
        return precursorIntensity;
    }

    public void setPrecursorIntensity(double precursorIntensity) {
        this.precursorIntensity = precursorIntensity;
    }

    public String getName() {
        return name;
    }

    public void setName(String name) {
        this.name = name;
    }

    @Override
    public String toString() {

        final StringBuilder sb = new StringBuilder();
        sb.append("SpectrumIdentifier");
        sb.append("{spectrum='").append(spectrum).append('\'');
        sb.append(", scanNumber=").append(scanNumbers);
        sb.append(", retentionTimes=").append(retentionTimes);
        sb.append(", precursorNeutralMass=").append(precursorNeutralMass);
        sb.append(", assumedCharge=").append(assumedCharge);
        sb.append(", index=").append(index);
        sb.append('}');
        return sb.toString();
    }

    @Override
    public boolean equals(Object o) {

        if (this == o) return true;
        if (!(o instanceof SpectrumIdentifier)) return false;

        SpectrumIdentifier that = (SpectrumIdentifier) o;

        return assumedCharge == that.assumedCharge &&
                index == that.index &&
                Double.compare(that.precursorNeutralMass, precursorNeutralMass) == 0 &&
                !(scanNumbers != null ? !scanNumbers.equals(that.scanNumbers) : that.scanNumbers != null) &&
                !(spectrum != null ? !spectrum.equals(that.spectrum) : that.spectrum != null);
    }

    @Override
    public int hashCode() {

        int result;
        long temp;
        result = spectrum != null ? spectrum.hashCode() : 0;
        result = 31 * result + (scanNumbers != null ? scanNumbers.hashCode() : 0);
        temp = precursorNeutralMass != +0.0d ? Double.doubleToLongBits(precursorNeutralMass) : 0L;
        result = 31 * result + (int) (temp ^ (temp >>> 32));
        result = 31 * result + assumedCharge;
        result = 31 * result + index;
        return result;
    }

    public void addRetentionTime(RetentionTimeList retentionTimes) {

        for (RetentionTime retentionTime : retentionTimes) {

            this.retentionTimes.add(retentionTime);
        }
    }

    public void addScanNumber(ScanNumberList scanNumbers) {

        for(ScanNumber scanNumber : scanNumbers) {

            this.scanNumbers.add(scanNumber);
        }
    }
}
