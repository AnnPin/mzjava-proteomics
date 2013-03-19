package org.expasy.jpl.io.ms.jrap;


public class ExtScanHeader extends ScanHeader {
	
	protected double precursorIntensity = -1;
	protected String activationMethod = null;
	
	/**
	 * @return Returns the precursorCharge.
	 */
	public double getPrecursorIntensity() {
		return precursorIntensity;
	}
	
	/**
	 * @param precursorCharge The precursorCharge to set.
	 */
	public void setPrecursorIntensity(double precursorIntensity) {
		this.precursorIntensity = precursorIntensity;
	}
	
	/**
	 * Activation or fragmentation method: ETD, ECD, CID, etc
	 * 
	 * @return
	 */
	public String getActivationMethod() {
		return activationMethod;
	}
	
	public void setActivationMethod(String activationMethod) {
		this.activationMethod = activationMethod;
	}
}
