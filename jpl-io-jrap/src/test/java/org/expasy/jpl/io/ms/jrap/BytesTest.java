package org.expasy.jpl.io.ms.jrap;

import org.junit.Assert;
import org.junit.Test;

public class BytesTest {
	
	@Test
	public void decodePL() throws Exception {

		String code = "Qy0VVT+Vu6BDNOqrP6xv3ENa1VY/p/++Q2IAAD+2iFdDhW9+Qx+H" +
				"yEOGdxRALxEcQ4yFEUAQIdJDjRGAQHWK10ONekRBJi/eQ454T0IpdEhDlnVW" +
				"P5BBF0OXiMVA6FLKQ5mDlEEZfdVDm2qrP5iAvEOdm6dAH89ZQ6IQH0AHA9JDomR" +
				"wQWJ8nUOk8EpButcrQ6ZtZ0ERb41Dp2tEQgYOaEOodVY/wPNzQ6j63UCxynhDqXlPQ" +
				"QzCYEOsJiNAVkeWQ7Bh60GRBGNDsYqrP6tHK0O1Cqs/tamdQ7l1Vj+HGoE=";
		int peakNumber = 28;
		
		Assert.assertEquals(300, code.length());

		// base 64 -> bytes (4 bytes -> 3 bytes) [Base64 holds on 6-bits]
		byte[] bytes = Base64.decode(code);

		Assert.assertEquals(224, bytes.length);
		
		float[][] massIntensityList =
			Bytes.byteQuadsToMzIntFloats(bytes, peakNumber, 4);

		Assert.assertEquals(173.08333, massIntensityList[0][0], 0.00001);
		Assert.assertEquals(1.1697884, massIntensityList[1][0], 0.00001);
		Assert.assertEquals(180.91667, massIntensityList[0][1], 0.00001);
		Assert.assertEquals(1.3471637, massIntensityList[1][1], 0.00001);
		Assert.assertEquals(218.83334, massIntensityList[0][2], 0.00001);
		Assert.assertEquals(1.3124921, massIntensityList[1][2], 0.00001);
		Assert.assertEquals(226.0, massIntensityList[0][3], 0.00001);
		Assert.assertEquals(1.4260358, massIntensityList[1][3], 0.00001);
		Assert.assertEquals(266.87103, massIntensityList[0][4], 0.00001);
		Assert.assertEquals(159.5304, massIntensityList[1][4], 0.00001);
		Assert.assertEquals(268.9303, massIntensityList[0][5], 0.00001);
		Assert.assertEquals(2.7354193, massIntensityList[1][5], 0.00001);
		Assert.assertEquals(281.03958, massIntensityList[0][6], 0.00001);
		Assert.assertEquals(2.2520642, massIntensityList[1][6], 0.00001);
		Assert.assertEquals(282.13672, massIntensityList[0][7], 0.00001);
		Assert.assertEquals(3.836599, massIntensityList[1][7], 0.00001);
		Assert.assertEquals(282.9552, massIntensityList[0][8], 0.00001);
		Assert.assertEquals(10.386686, massIntensityList[1][8], 0.00001);
		Assert.assertEquals(284.9399, massIntensityList[0][9], 0.0001);
		Assert.assertEquals(42.363556, massIntensityList[1][9], 0.00001);
		Assert.assertEquals(300.9167, massIntensityList[0][10], 0.0001);
		Assert.assertEquals(1.1269864, massIntensityList[1][10], 0.00001);
	}
	
	@Test
	public void decodeAndUncompressBytes() throws Exception {
		
		// OR20070924_S_mix7_02.mzXML
		// <scan num="15"
		//  peaksCount="32"
		// <peaks
		//  compressionType="zlib"
	    //  compressedLen="267"
		String code = "eJwBAAH//kOaby1Eb9CEQ5pwYkQaAnZDoDj3RA" +
				"0GHEOgqp5EKTdHQ6g5PkP9P+RDr9e7RA0L5EPCm5ZD/916" +
				"Q+wblkPtCnlD9deHRESfh0QAgM9D+ppzRBHzVEQDCxdELrBb" +
				"RA3cj0QvJ+tEAUaMRDEBZUR3dg5ETcdMRA64tkRN/3VEFdN8RGU" +
				"5bUQHuTZEdXyeRAkhIESFoblEA3BKRIYdK0P0UXlEiHzkRCISIkSKqU" +
				"9EF25nRJBJt0QXsUBEkVkhRAAzKUSXDJtEA9MtRJ4ymEQZlutEo3H3RBpa" +
				"METCKf9EJBbrRMaM40Qm5DdEyDlmRAfO3ETPZr1EGagTRNW0SkQyyWyB3WZt";
		
		int peakNumber = 32;
		int compressedLen = 267;
		
		System.out.println(code.length()+" chars ...");

		// base 64 -> bytes
		byte[] bytes = Base64.decode(code);
		
		System.out.println("=> "+bytes.length+" bytes");
		System.out.println("=> "+peakNumber+" peaks");
		
		int precision = 32;
		
		// 2 values per peak, precision/8 bytes per value
		int uncompressedLen = (peakNumber * precision/4);
		System.out.println("=> uncompressed len: "+uncompressedLen);
		
		// decompression
		bytes = Bytes.uncompress(bytes, compressedLen, uncompressedLen);
		
		float[][] massIntensityList =
			Bytes.byteQuadsToMzIntFloats(bytes, peakNumber, 4);
		
		for (int i=0 ; i<peakNumber ; i++) {
			System.out.println("mz: "+massIntensityList[0][i]+", int: "+massIntensityList[1][i]);
		}
		
	}
	
	@Test
	public void testMethodByteQuadsToMzIntsWithSimplePrecision() throws Exception {
		//1.  create 5 peaks
		/*
		 mz: 1553.31, int: 656.35
		 mz: 1588.40, int: 667.56
		 mz: 1601.79, int: 543.23
		 mz: 1659.21, int: 614.62
		 mz: 1709.63, int: 715.14
		*/
		int peakNumber = 5;
		int precision = 4; // bytes
		float[] floats = new float[peakNumber*2];
		floats[0] = 1553.31f; floats[1] = 656.35f;
		floats[2] = 1588.40f; floats[3] = 667.56f;
		floats[4] = 1601.79f; floats[5] = 543.23f;
		floats[6] = 1659.21f; floats[7] = 614.62f;
		floats[8] = 1709.63f; floats[9] = 715.14f;
		
		// 2. make the array of bytes
		byte[] bytes = new byte[peakNumber*precision*2];
		
		for (int i=0 ; i<floats.length ; i++) {
			byte[] tmp = Bytes.floatToQuadlet(floats[i]);
			
			bytes[4*i] = tmp[0];
			bytes[4*i+1] = tmp[1];
			bytes[4*i+2] = tmp[2];
			bytes[4*i+3] = tmp[3];
		}
		
		float[][] massIntensityList =
			Bytes.byteQuadsToMzIntFloats(bytes, peakNumber, precision);
		
		for (int i=0 ; i<peakNumber ; i++) {
			System.out.println("mz: "+massIntensityList[0][i]+", int: "+massIntensityList[1][i]);
		}
		
		Assert.assertEquals(715.14, massIntensityList[1][peakNumber-1], 0.01);
	}
	
	@Test
	public void testMethodByteQuadsToMzIntsWithDoublePrecision() throws Exception {
		// create 5 peaks
		/*
		 mz: 1553.31, int: 656.35
		 mz: 1588.40, int: 667.56
		 mz: 1601.79, int: 543.23
		 mz: 1659.21, int: 614.62
		 mz: 1709.63, int: 715.14
		*/
		int peakNumber = 5;
		int precision = 8; // bytes
		double[] doubles = new double[peakNumber*2];
		doubles[0] = 1553.31;
		doubles[1] = 656.35;
		doubles[2] = 1588.40;
		doubles[3] = 667.56;
		doubles[4] = 1601.79;
		doubles[5] = 543.23;
		doubles[6] = 1659.21;
		doubles[7] = 614.62;
		doubles[8] = 1709.63;
		doubles[9] = 715.14;
		
		// 2. make the array of bytes
		byte[] bytes = new byte[peakNumber*precision*2];
		
		for (int i=0 ; i<doubles.length ; i++) {
			byte[] tmp = Bytes.doubleToOctlet(doubles[i]);
			
			bytes[8*i] = tmp[0];
			bytes[8*i+1] = tmp[1];
			bytes[8*i+2] = tmp[2];
			bytes[8*i+3] = tmp[3];
			bytes[8*i+4] = tmp[4];
			bytes[8*i+5] = tmp[5];
			bytes[8*i+6] = tmp[6];
			bytes[8*i+7] = tmp[7];
		}
		
		float[][] massIntensityList =
			Bytes.byteQuadsToMzIntFloats(bytes, peakNumber, precision);
		
		for (int i=0 ; i<peakNumber ; i++) {
			System.out.println("mz: "+massIntensityList[0][i]+", int: "+massIntensityList[1][i]);
		}
		Assert.assertEquals(715.14, massIntensityList[1][peakNumber-1], 0.01);
	}
	
	@Test
	public void testByteFloatConversion() {
		byte b1 = (byte)68;
		byte b2 = (byte)50;
		byte b3 = (byte)-56;
		byte b4 = (byte)-10;
		
		float f = Bytes.quadletToFloat(new byte[]{b1, b2, b3, b4});
		Assert.assertEquals(715.14, f, 0.01);
		
		byte[]ba = Bytes.floatToQuadlet(f);
		
		for (byte b : ba) {
			System.out.println(b);
		}
	}
	
	@Test
	public void testByteDoubleConversion() {
		byte b1 = (byte)64;
		byte b2 = (byte)-122;
		byte b3 = (byte)89;
		byte b4 = (byte)30;
		byte b5 = (byte)-72;
		byte b6 = (byte)81;
		byte b7 = (byte)-21;
		byte b8 = (byte)123;
		
		double d = Bytes.octletToDouble(new byte[]{b1, b2, b3, b4, b5, b6, b7, b8});
		Assert.assertEquals(715.14, d, 0.01);
		
		byte[]ba = Bytes.doubleToOctlet(715.14);
		
		for (byte b : ba) {
			System.out.println(b);
		}
	}
	
	@Test
	public void testFloat() {
		byte[]ba = Bytes.floatToQuadlet(1553.31f);
		
		for (byte b : ba) {
			System.out.println(b);
		}
		
		float f = Bytes.quadletToFloat(ba);
		
		System.out.println(f);
	}	
	
}
