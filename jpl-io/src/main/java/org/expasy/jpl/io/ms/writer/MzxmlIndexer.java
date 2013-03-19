package org.expasy.jpl.io.ms.writer;


import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.RandomAccessFile;
import java.nio.ByteBuffer;
import java.nio.channels.FileChannel;
import java.security.DigestInputStream;
import java.security.DigestOutputStream;
import java.security.MessageDigest;
import java.util.*;
import java.util.regex.Matcher;
import java.util.regex.Pattern;


/**
 * (Re)Compute the correct scan indices in mzXML files.
 * 
 * @author nikitin
 * 
 * @version 1.0
 * 
 */
public class MzxmlIndexer {

	public void write(String inFilename, String outFilename) throws Exception {

		Pattern startScanPattern = Pattern.compile("<scan num=\"(\\d+)\"");
		Pattern endMsRunPattern = Pattern.compile("</msRun>");
		
		// input file
		RandomAccessFile rin =
		    new RandomAccessFile(inFilename, "rw");
		
		File outFile = new File(outFilename);

		if (outFile.exists()) {

			outFile.delete();
		}
		
		// output file
		RandomAccessFile rout = new RandomAccessFile(outFile, "rw");
		
		// copy to out channel
		FileChannel channel = rin.getChannel();
		
		String line = null;
		
		Map<Integer, Long> offsets = new HashMap<Integer, Long>();
		long lastLineOffset = 0;
		while ((line = rin.readLine()) != null) {
			Matcher startScanMatcher = startScanPattern.matcher(line);
			Matcher endMsRunMatcher = endMsRunPattern.matcher(line);
			
			if (startScanMatcher.find()) {
				offsets.put(Integer.parseInt(startScanMatcher.group(1)),
				    lastLineOffset);
			} else if (endMsRunMatcher.find()) {
				break;
			}
			
			lastLineOffset = rin.getFilePointer();
		}
		
		long indexOffset = rin.getFilePointer();
		
		// copy 1st part mzxml file (scans)
		channel.transferTo(0, indexOffset, rout.getChannel());
		
		// create bytes for scan indices
		byte[] indexBytes = makeScanIndices(offsets, indexOffset);
		
		// write scan indices from indexOffset
		rout.getChannel().write(ByteBuffer.wrap(indexBytes), indexOffset);
		
		long sha1Offset = indexOffset + indexBytes.length;
		
		/*
		 * MappedByteBuffer map = rout.getChannel().map(MapMode.READ_ONLY, 0,
		 * indexOffset); byte[] scanBytes = map.array();
		 * 
		 * long sha1Offset = indexOffset + indexBytes.length; byte[] entireBytes
		 * = new byte[(int) sha1Offset];
		 * 
		 * System.arraycopy(scanBytes, 0, entireBytes, 0, (int) indexOffset);
		 * System.arraycopy(indexBytes, (int) indexOffset, entireBytes, 0,
		 * indexBytes.length);
		 */
		String sha1 = // generateSha1(entireBytes);
		    "29688c4392a9a81c83e0d18b5779d6aaf6089d3f";
		
		StringBuilder sb = new StringBuilder(sha1);
		
		sb.append("</sha1>\n</mzXML>\n");
		
		rout.getChannel().write(ByteBuffer.wrap(sb.toString().getBytes()),
		    sha1Offset);
	}
	
	/**
	 * Generate the byte offsets of each scan.
	 * 
	 * @param offsets the scan offsets.
	 * @param indexOffset the index offset.
	 * @return the end of mzXML document from <index name="scan"> element in
	 *         bytes.
	 */
	private static byte[] makeScanIndices(Map<Integer, Long> offsets,
	    long indexOffset) {
		StringBuilder sb = new StringBuilder();
		
		sb.append("<index name=\"scan\">\n");
		
		List<Integer> scanIds = new ArrayList<Integer>(offsets.keySet());
		Collections.sort(scanIds);
		
		for (Integer scanId : scanIds) {
			sb.append("  <offset id=\"");
			sb.append(scanId);
			sb.append("\">");
			sb.append(offsets.get(scanId));
			sb.append("</offset>\n");
		}
		
		sb.append("  </index>\n");
		
		sb.append("  <indexOffset>");
		sb.append(indexOffset);
		sb.append("</indexOffset>\n");
		
		// TODO generate sha1 next
		sb.append("  <sha1>");
		
		return sb.toString().getBytes();
	}
	
	private static String generateSha1(byte[] input) throws Exception {
		
		System.out.println("input byte length: " + input.length);
		MessageDigest hash = MessageDigest.getInstance("SHA1");
		
		ByteArrayInputStream byteArrayInputStream =
		    new ByteArrayInputStream(input);
		
		DigestInputStream digestInputStream =
		    new DigestInputStream(byteArrayInputStream, hash);
		
		ByteArrayOutputStream byteArrayOutputStream =
		    new ByteArrayOutputStream();
		
		int ch;
		
		while ((ch = digestInputStream.read()) >= 0) {
			System.out.println((char) ch);
			byteArrayOutputStream.write(ch);
		}
		
		byte[] newInput = byteArrayOutputStream.toByteArray();
		
		System.out.println("in digest : "
		    + new String(digestInputStream.getMessageDigest().digest()));
		
		byteArrayOutputStream = new ByteArrayOutputStream();
		DigestOutputStream digestOutputStream =
		    new DigestOutputStream(byteArrayOutputStream, hash);
		digestOutputStream.write(newInput);
		digestOutputStream.close();
		
		String sha1 =
		    new String(digestOutputStream.getMessageDigest().digest());
		
		System.out.println("out digest: " + sha1);
		
		return sha1;
	}
}
