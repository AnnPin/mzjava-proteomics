/*******************************************************************************
 * --------------------------------------------------------------------------- *
 * File: * @(#) Scan.java * Author: * Robert M. Hubley
 * rhubley@systemsbiology.org
 * ***************************************************
 * *************************** * * * This software is provided ``AS IS'' and any
 * express or implied * * warranties, including, but not limited to, the implied
 * warranties of * * merchantability and fitness for a particular purpose, are
 * disclaimed. * * In no event shall the authors or the Institute for Systems
 * Biology * * liable for any direct, indirect, incidental, special, exemplary,
 * or * * consequential damages (including, but not limited to, procurement of *
 * * substitute goods or services; loss of use, data, or profits; or * *
 * business interruption) however caused and on any theory of liability, * *
 * whether in contract, strict liability, or tort (including negligence * * or
 * otherwise) arising in any way out of the use of this software, even * * if
 * advised of the possibility of such damage. * * *
 * *****************************
 * *************************************************
 * 
 * ChangeLog
 * 
 * $Log: Scan.java,v $ Revision 1.1.1.1 2003/04/09 00:02:54 ppatrick Initial
 * import.
 * 
 * 10-05-2004 added javadocs, M. Vogelzang
 * 
 * 1.2 Added getDoubleRetentionTime method M. Vogelzang
 * 
 * 
 ******************************************************************************/
package org.expasy.jpl.io.ms.jrap;




/**
 * A simple class to hold the contents of a scan from a MSXML file.
 * 
 * This is a start. For those who want to get more fancy you should only have to
 * modify the SAX2ScanHandler to replace this.
 * 
 */
public class Scan {
	
	protected ScanHeader header;
	
	/**
	 * A 2-dimensional array, element 0 contains a list of masses of peaks,
	 * element 1 contains a list of intensities of peaks.
	 */
	protected float[][] massIntensityList;
	
	protected double[][] doubleMassIntensityList;
	
	/**
	 * Default constructor, initializes an clear Scan. A typical application
	 * probably only wants to use MSXMLParser.rap() to create Scan objects.
	 */
	public Scan() {
		header = new ScanHeader();
	}
	
	//
	// Setter methods
	//
	
	/**
	 * Set the number of this scan in the file.
	 */
	public void setNum(int newValue) {
		header.num = newValue;
	}
	
	/**
	 * Set the MS level of this scan
	 * 
	 * @param newValue the new MS level of this scan
	 */
	public void setMsLevel(int newValue) {
		header.msLevel = newValue;
	}
	
	/**
	 * Set the number of peaks in this scan.
	 * 
	 * @param newValue the new number of peaks in this scan.
	 */
	public void setPeaksCount(int newValue) {
		header.peaksCount = newValue;
	}
	
	/**
	 * Set the polarity of this scan
	 * 
	 * @param newValue the new polarity of this scan
	 */
	public void setPolarity(String newValue) {
		header.polarity = newValue;
	}
	
	/**
	 * Set the type of this scan
	 * 
	 * @param newValue the new type of this scan
	 */
	public void setScanType(String newValue) {
		header.scanType = newValue;
	}
	
	/**
	 * Set if this scan was centroided or not
	 * 
	 * @param newValue 0 if this scan was not centroided, 1 if it was
	 */
	public void setCentroided(int newValue) {
		header.centroided = newValue;
	}
	
	/**
	 * Set if this scan was deisotoped or not
	 * 
	 * @param newValue 0 if this scan was not deisotoped, 1 if it was
	 */
	public void setDeisotoped(int newValue) {
		header.deisotoped = newValue;
	}
	
	/**
	 * Set if this scan was charge deconvoluted or not
	 * 
	 * @param newValue 0 if this scan was not charge deconvoluted, 1 if it was
	 */
	public void setChargeDeconvoluted(int newValue) {
		header.chargeDeconvoluted = newValue;
	}
	
	/**
	 * Set the retention time at which this scan was acquired
	 * 
	 * @param newValue the new value for the retention time.
	 */
	public void setRetentionTime(String newValue) {
		header.retentionTime = newValue;
	}
	
	public void setStartMz(float newValue) {
		header.startMz = newValue;
	}
	
	public void setEndMz(float newValue) {
		header.endMz = newValue;
	}
	
	public void setLowMz(float newValue) {
		header.lowMz = newValue;
	}
	
	public void setHighMz(float newValue) {
		header.highMz = newValue;
	}
	
	/**
	 * Set the base peak m/z value for this scan
	 * 
	 * @param newValue the new value to set
	 */
	public void setBasePeakMz(float newValue) {
		header.basePeakMz = newValue;
	}
	
	/**
	 * Set the intensity of the base peak
	 * 
	 * @param newValue the new value to set
	 */
	public void setBasePeakIntensity(float newValue) {
		header.basePeakIntensity = newValue;
	}
	
	/**
	 * Set the total ion current of this scan
	 * 
	 * @param newValue the new value to set
	 */
	public void setTotIonCurrent(float newValue) {
		header.totIonCurrent = newValue;
	}
	
	/**
	 * Set the precursor m/z value for this scan
	 * 
	 * @param newValue the new value to set.
	 */
	public void setPrecursorMz(double newValue) {
		header.precursorMz = newValue;
	}
	
	/**
	 * Set the scan number in which the precursor of this scan was acquired
	 * 
	 * @param newValue the new value to set
	 */
	public void setPrecursorScanNum(int newValue) {
		header.precursorScanNum = newValue;
	}
	
	/**
	 * Set the charge of the precursor of this scan
	 * 
	 * @param newValue the new value to set.
	 */
	public void setPrecursorCharge(int newValue) {
		header.precursorCharge = newValue;
	}
	
	/**
	 * Set the collision energy used in this scan.
	 * 
	 * @param newValue the new value to set.
	 */
	public void setCollisionEnergy(float newValue) {
		header.collisionEnergy = newValue;
	}
	
	/**
	 * Set the ionisation energy used in this scan.
	 * 
	 * @param newValue the new value to set
	 */
	public void setIonisationEnergy(float newValue) {
		header.ionisationEnergy = newValue;
	}
	
	public void setPrecision(int newValue) {
		header.precision = newValue;
	}
	
	public void setPeakList(float[][] newValue) {
		throw new UnsupportedOperationException(
		    "peakList is abandoned, use setMassIntensityList");
	}
	
	public void setMassIntensityList(float[][] newValue) {
		massIntensityList = newValue;
	}
	
	public void setDoubleMassIntensityList(double[][] newValue) {
		doubleMassIntensityList = newValue;
	}
	
	//
	// Getter methods
	//
	
	/**
	 * @return the number of this scan in the mzXML file
	 */
	public int getNum() {
		return (header.num);
	}
	
	/**
	 * 
	 * @return the MS level of this scan
	 */
	public int getMsLevel() {
		return (header.msLevel);
	}
	
	/**
	 * 
	 * @return the number of peaks in this Scan
	 */
	public int getPeaksCount() {
		return (header.peaksCount);
	}
	
	/**
	 * 
	 * @return the polarity of this scan
	 */
	public String getPolarity() {
		return (header.polarity);
	}
	
	/**
	 * 
	 * @return the type of this scan
	 */
	public String getScanType() {
		return (header.scanType);
	}
	
	/**
	 * 
	 * @return 1 if the scan was centroided, 0 if it was not
	 */
	public int getCentroided() {
		return (header.centroided);
	}
	
	/**
	 * 
	 * @return 1 if the scan was deisotoped, 0 if it was not
	 */
	public int getDeisotoped() {
		return (header.deisotoped);
	}
	
	/**
	 * 
	 * @return 1 if the scan was charge deconvoluted, 0 if it was not
	 */
	public int getChargeDeconvoluted() {
		return (header.chargeDeconvoluted);
	}
	
	/**
	 * 
	 * @return the retention time at which this scan was acquired.
	 */
	public String getRetentionTime() {
		return (header.retentionTime);
	}
	
	public float getStartMz() {
		return (header.startMz);
	}
	
	public float getEndMz() {
		return (header.endMz);
	}
	
	public float getLowMz() {
		return (header.lowMz);
	}
	
	public float getHighMz() {
		return (header.highMz);
	}
	
	public float getBasePeakMz() {
		return (header.basePeakMz);
	}
	
	public float getBasePeakIntensity() {
		return (header.basePeakIntensity);
	}
	
	public float getTotIonCurrent() {
		return (header.totIonCurrent);
	}
	
	public double getPrecursorMz() {
		return (header.precursorMz);
	}
	
	public int getPrecursorScanNum() {
		return (header.precursorScanNum);
	}
	
	public int getPrecursorCharge() {
		return (header.precursorCharge);
	}
	
	public float getCollisionEnergy() {
		return (header.collisionEnergy);
	}
	
	public float getIonisationEnergy() {
		return (header.ionisationEnergy);
	}
	
	public int getPrecision() {
		return (header.precision);
	}
	
	public float[][] getPeakList() {
		// return (peakList);
		throw new UnsupportedOperationException(
		    "getPeakList is not supported anymore. Use getMassTimeList.");
	}
	
	/**
	 * Return the peaks in this scan as two lists: one of mass values and one of
	 * intensity values. <BR>
	 * Peak 0 mass = list[0][0], peak 0 intensity = list[1][0] <BR>
	 * Peak 1 mass = list[0][1], peak 1 intensity = list[1][1] <BR>
	 * Peak 2 mass = list[0][2], peak 2 intensity = list[1][2] <BR>
	 * etc.
	 * 
	 * @return The list of mass values and intensity values.
	 */
	
	public float[][] getMassIntensityList() {
		return massIntensityList;
	}
	
	public double[][] getDoubleMassIntensityList() {
		return doubleMassIntensityList;
	}
	
	/**
	 * String respresentation of a Scan object.
	 * 
	 * Note: This is most likely not an optimal way to build the string.
	 * Hopefully this method will only be used for testing.
	 */
	public String toString() {
		StringBuffer tmpStrBuffer = new StringBuffer(1000);
		tmpStrBuffer.append("SCAN\n");
		tmpStrBuffer.append("====\n");
		tmpStrBuffer.append("num = ").append(header.num).append("\n");
		tmpStrBuffer.append("msLevel = ").append(header.msLevel).append("\n");
		tmpStrBuffer.append("peaksCount = ").append(header.peaksCount).append("\n");
		tmpStrBuffer.append("polarity = ").append(header.polarity).append("\n");
		tmpStrBuffer.append("scanType = ").append(header.scanType).append("\n");
		tmpStrBuffer.append("centroided = ").append(header.centroided).append("\n");
		tmpStrBuffer.append("deisotoped = ").append(header.deisotoped).append("\n");
		tmpStrBuffer.append("chargeDeconvoluted = ").append(header.chargeDeconvoluted).append("\n");
		tmpStrBuffer.append("retentionTime = ").append(header.retentionTime).append("\n");
		tmpStrBuffer.append("startMz = ").append(header.startMz).append("\n");
		tmpStrBuffer.append("endMz = ").append(header.endMz).append("\n");
		tmpStrBuffer.append("lowMz = ").append(header.lowMz).append("\n");
		tmpStrBuffer.append("highMz = ").append(header.highMz).append("\n");
		tmpStrBuffer.append("basePeakMz = ").append(header.basePeakMz).append("\n");
		tmpStrBuffer.append("basePeakIntensity = ").append(header.basePeakIntensity).append("\n");
		tmpStrBuffer.append("totIonCurrent = ").append(header.totIonCurrent).append("\n");
		tmpStrBuffer.append("precursorMz = ").append(header.precursorMz).append("\n");
		tmpStrBuffer.append("precursorScanNum = ").append(header.precursorScanNum).append("\n");
		tmpStrBuffer.append("precursorCharge = ").append(header.precursorCharge).append("\n");
		tmpStrBuffer.append("collisionEnergy = ").append(header.collisionEnergy).append("\n");
		tmpStrBuffer.append("ionisationEnergy = ").append(header.ionisationEnergy).append("\n");
		tmpStrBuffer.append("precision = ").append(header.precision).append("\n");
		tmpStrBuffer.append("peaks:\n");
		
		if (header.peaksCount > 0) {
			for (int i = 0; i < massIntensityList[0].length; i++) {
				tmpStrBuffer.append("    mass=").append(massIntensityList[0][i]).append(" intensity=").append(massIntensityList[1][i]).append("\n");
			}
		} else {
			tmpStrBuffer.append("0");
		}
		return (tmpStrBuffer.toString());
	}
	
	public double getDoubleRetentionTime() {
		return header.getDoubleRetentionTime();
	}
	
	/**
	 * @return Returns the ScanHeader.
	 */
	public ScanHeader getHeader() {
		return header;
	}
	
	/**
	 * @param header The ScanHeader to set.
	 */
	public void setHeader(ScanHeader header) {
		this.header = header;
	}
	
}
