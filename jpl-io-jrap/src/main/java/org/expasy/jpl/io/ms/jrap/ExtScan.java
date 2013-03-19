package org.expasy.jpl.io.ms.jrap;


public class ExtScan extends Scan {
	
	protected ExtScanHeader header;
	
	public ExtScan() {
		super();
		header = new ExtScanHeader();
	}
	
	/**
	 * Set the intensity of the precursor of this scan
	 * 
	 * @param newValue the new value to set.
	 */
	public void setPrecursorIntensity(double newValue) {
		header.precursorIntensity = newValue;
	}
	
	public double getPrecursorIntensity() {
		return (header.precursorIntensity);
	}
	
	public String getActivationMethod() {
		return (header.activationMethod);
	}
	
	public void setActivationMethod(String activationMethod) {
		header.activationMethod = activationMethod;
	}
}
