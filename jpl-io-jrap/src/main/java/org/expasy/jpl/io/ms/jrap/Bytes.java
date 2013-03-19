package org.expasy.jpl.io.ms.jrap;


import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.util.zip.DataFormatException;
import java.util.zip.Deflater;
import java.util.zip.Inflater;


/**
 * @author Jimmy Eng
 * @author nikitin
 */
public class Bytes {
	
	/*
	 * Jimmy Eng The values are stored as network byte order (big endian) before
	 * base64 encoding.
	 * http://groups.google.com/group/spctools-discuss/browse_thread
	 * /thread/eb6b46d853946f32
	 */

	// http://www.devx.com/tips/Tip/34353
	// 2-byte number
	public static int SHORT_little_endian_TO_big_endian(int i) {
		return ((i >> 8) & 0xff) + ((i << 8) & 0xff00);
	}
	
	// http://www.devx.com/tips/Tip/34353
	// 4-byte number
	public static int INT_little_endian_TO_big_endian(int i) {
		return ((i & 0xff) << 24) + ((i & 0xff00) << 8) + ((i & 0xff0000) >> 8)
		    + ((i >> 24) & 0xff);
	}
	
	public static float quadletToFloat(byte... bytes) {
		
		// byte1 byte2 byte3 byte4 -> integer (4 bytes) -> float
		int intBits = 0;
		for (int i = 0; i < 4; i++) {
			intBits |= (((int) bytes[i]) & 0xff);
			if (i < 3) {
				intBits <<= 8;
			}
		}
		return Float.intBitsToFloat(intBits);
	}
	
	public static double octletToDouble(byte... bytes) {
		
		// byte1 byte2 byte3 byte4 byte5 byte6 byte7 byte8-> long (8 bytes) ->
		// double
		long longBits = 0L;
		for (int i = 0; i < 8; i++) {
			longBits |= (((long) bytes[i]) & 0xff);
			if (i < 7) {
				longBits <<= 8;
			}
		}
		return Double.longBitsToDouble(longBits);
	}
	
	public static byte[] floatToQuadlet(float real) {
		
		int intBits = Float.floatToIntBits(real);
		
		byte[] ba = new byte[4];
		
		for (int i = ba.length - 1; i >= 0; i--) {
			ba[i] = (byte) (intBits & 0xff);
			intBits >>= 8;
		}
		
		return ba;
	}
	
	public static byte[] doubleToOctlet(double real) {
		
		long longBits = Double.doubleToLongBits(real);
		
		byte[] ba = new byte[8];
		
		for (int i = ba.length - 1; i >= 0; i--) {
			ba[i] = (byte) (longBits & 0xff);
			longBits >>= 8;
		}
		
		return ba;
	}
	
	/**
	 * This method convert chunks of bytes into couples of floats.
	 * 
	 * @param bytes byte-codes spectrum
	 * @param precision mz and intensity precision in bytes
	 * @return
	 */
	public static float[][] byteQuadsToMzIntFloats(byte[] bytes,
	    int peakNumber, int precision) {

		// number of couple mz-int ()
		int mzIntNumber = bytes.length / (precision * 2);
		
		if (mzIntNumber != peakNumber) {
			throw new IllegalArgumentException("bad number of peaks: expected "
			    + peakNumber + ", found " + mzIntNumber);
		}
		
		float[][] tmpMassIntensityList = new float[2][mzIntNumber];
		int peakIndex = 0;
		int fieldIndex = 0;
		
		if (precision <= 0)
			System.err.println("FLOATBYTES <= 0!!!");
		
		/* TODO: do not understand why they do not read the last float ???? */
		// for (int i = 0; i < bytes.length - floatBytes; i += precision)
		
		for (int i = 0; i < bytes.length; i += precision) {
			float result = 0;
			
			if (precision == 4) {
				result =
				    quadletToFloat(bytes[i], bytes[i + 1], bytes[i + 2],
				        bytes[i + 3]);
			} else {
				result =
				    (float) octletToDouble(bytes[i], bytes[i + 1],
				        bytes[i + 2], bytes[i + 3], bytes[i + 4], bytes[i + 5],
				        bytes[i + 6], bytes[i + 7]);
			}
			
			// BUG FIXED: for a precision higher than 4 bytes all the other
			// bytes will be ignored
			// Question: is in the double(8 bytes)'s 4 first bytes part lives
			// float ?
			// It seems to be the case in the standard IEEE 754
			// http://fr.wikipedia.org/wiki/IEEE_754
			//
			// Must be in IEEE 754 encoding!
			// QUID of big endian vs little endian data management ?
			tmpMassIntensityList[fieldIndex++][peakIndex] = result;
			
			if (fieldIndex == 2) {
				fieldIndex = 0;
				peakIndex++;
			}
		}
		
		bytes = null;
		
		return tmpMassIntensityList;
	}
	
	public static double[][] byteQuadsToMzIntDoubles(byte[] bytes,
	    int peakNumber, int precision) {
		// number of couple mz-int ()
		int mzIntNumber = bytes.length / (precision * 2);
		
		if (mzIntNumber != peakNumber) {
			throw new IllegalArgumentException("bad number of peaks: expected "
			    + peakNumber + ", found " + mzIntNumber);
		}
		
		double[][] tmpMassIntensityList = new double[2][mzIntNumber];
		int peakIndex = 0;
		int fieldIndex = 0;
		
		if (precision <= 0)
			System.err.println("FLOATBYTES <= 0!!!");
		
		/* TODO: do not understand why they do not read the last float ???? */
		// for (int i = 0; i < bytes.length - floatBytes; i += precision)
		
		for (int i = 0; i < bytes.length; i += precision) {
			double result = 0;
			
			if (precision == 4) {
				result =
				    quadletToFloat(bytes[i], bytes[i + 1], bytes[i + 2],
				        bytes[i + 3]);
			} else {
				result =
				    octletToDouble(bytes[i], bytes[i + 1], bytes[i + 2],
				        bytes[i + 3], bytes[i + 4], bytes[i + 5], bytes[i + 6],
				        bytes[i + 7]);
			}
			
			// BUG FIXED: for a precision higher than 4 bytes all the other
			// bytes will be ignored
			// Question: is in the double(8 bytes)'s 4 first bytes part lives
			// float ?
			// It seems to be the case in the standard IEEE 754
			// http://fr.wikipedia.org/wiki/IEEE_754
			//
			// Must be in IEEE 754 encoding!
			// QUID of big endian vs little endian data management ?
			tmpMassIntensityList[fieldIndex++][peakIndex] = result;
			
			if (fieldIndex == 2) {
				fieldIndex = 0;
				peakIndex++;
			}
		}
		
		bytes = null;
		
		return tmpMassIntensityList;
	}
	
	public static byte[] mzIntDoublesToBytes(double[][] peaks, int precision) {
		
		// peak num x 32/64bits x 2 / 8
		ByteBuffer buffer =
		    ByteBuffer.allocate(peaks[0].length * precision / 4);
		
		for (int i = 0; i < peaks[0].length; i++) {
			double mz = peaks[0][i];
			double intensity = peaks[1][i];
			
			if (precision == 32) {
				buffer.putInt(Float.floatToRawIntBits((float) mz));
				buffer.putInt(Float.floatToRawIntBits((float) intensity));
			} else if (precision == 64) {
				buffer.putLong(Double.doubleToRawLongBits(mz));
				buffer.putLong(Double.doubleToRawLongBits(intensity));
			}
		}
		return buffer.array();
	}

	public static byte[] mzIntFloatsToBytes(float[][] peaks) {

		// peak num x 32/64bits x 2 / 8
		ByteBuffer buffer =
				ByteBuffer.allocate(peaks[0].length * 32 / 4);

		for (int i = 0; i < peaks[0].length; i++) {
			double mz = peaks[0][i];
			double intensity = peaks[1][i];

			buffer.putInt(Float.floatToRawIntBits((float) mz));
			buffer.putInt(Float.floatToRawIntBits((float) intensity));

		}
		return buffer.array();
	}
	
	// zlib uncompression
	// from an example at
	// http://java.sun.com/developer/technicalArticles/Programming/compression/
	// see ramp.c
	public static byte[] uncompress(byte[] bytes, int compressedLen,
	    int uncompressedLen) throws DataFormatException {
		
		// Decompress the bytes
		Inflater decompresser = new Inflater();
		decompresser.setInput(bytes, 0, compressedLen);
		byte[] result = new byte[uncompressedLen];
		decompresser.inflate(result);
		decompresser.end();
		
		return result;
	}
	
	public static byte[] compress(byte[] input) throws DataFormatException {
		
		byte[] buf = new byte[input.length * 4];
		
		// Compress the bytes
		Deflater compresser = new Deflater();
		compresser.setInput(input);
		compresser.finish();
		int compressedDataLength = compresser.deflate(buf);
		
		byte[] output = new byte[compressedDataLength];
		
		System.arraycopy(buf, 0, output, 0, compressedDataLength);
		
		return output;
	}
	
	public static byte[] compress2(byte[] input) throws DataFormatException {
		
		/*
		 * To create an object of Deflater, use
		 * 
		 * Deflater() Constructor of Deflater class.
		 * 
		 * This will create a new compressor with default compression level.
		 */

		Deflater deflater = new Deflater();
		
		/*
		 * Set the input of compressor using,
		 * 
		 * setInput(byte[] b) method of Deflater class.
		 */

		deflater.setInput(input);
		
		/*
		 * We are done with the input, so say finish using
		 * 
		 * void finish() method of Deflater class.
		 * 
		 * It ends the compression with the current contents of the input.
		 */
		deflater.finish();
		
		/*
		 * At this point, we are done with the input. Now we will have to create
		 * another byte array which can hold the compressed bytes.
		 */

		ByteArrayOutputStream bos = new ByteArrayOutputStream(input.length);
		
		byte[] buffer = new byte[1024];
		
		/*
		 * Use
		 * 
		 * boolean finished() method of Deflater class to determine whether end
		 * of compressed data output stream reached.
		 */
		while (!deflater.finished()) {
			/*
			 * use int deflate(byte[] buffer) method to fill the buffer with the
			 * compressed data.
			 * 
			 * This method returns actual number of bytes compressed.
			 */

			int bytesCompressed = deflater.deflate(buffer);
			bos.write(buffer, 0, bytesCompressed);
		}
		
		try {
			// close the output stream
			bos.close();
		} catch (IOException ioe) {
			System.out.println("Error while closing the stream : " + ioe);
		}
		
		// get the compressed byte array from output stream
		byte[] compressedArray = bos.toByteArray();
		
		System.out.println("Byte array has been compressed!");
		System.out.println("Size of original array is:" + input.length);
		System.out.println("Size of compressed array is:"
		    + compressedArray.length);
		
		return compressedArray;
	}
}
