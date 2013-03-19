package org.expasy.jpl.io.ms.jrap;


import org.xml.sax.Attributes;


public class SaxUtils {
	
	public static int getIntAttribute(Attributes attrs, String name) {
		int result;
		
		if (attrs.getValue(name) == null) // attribute not present
			return -1;
		
		try {
			result = Integer.parseInt(attrs.getValue(name));
		} catch (NumberFormatException e) {
			result = -1;
		}
		return (result);
	}
	
	public static float getFloatAttribute(Attributes attrs, String name) {
		float result;
		
		if (attrs.getValue(name) == null) // attribute not present
			return -1;
		
		try {
			result = Float.parseFloat(attrs.getValue(name));
		} catch (NumberFormatException e) {
			result = -1;
		} catch (NullPointerException e1) {
			result = -1;
		}
		return (result);
	}
	
	public static double getDoubleAttribute(Attributes attrs, String name) {
		double result;
		
		if (attrs.getValue(name) == null) // attribute not present
			return -1;
		
		try {
			result = Double.parseDouble(attrs.getValue(name));
		} catch (NumberFormatException e) {
			result = -1;
		} catch (NullPointerException e1) {
			result = -1;
		}
		return (result);
	}
	
}
