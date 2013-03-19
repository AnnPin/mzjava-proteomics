package org.expasy.jpl.io.mol.reader;

import org.biojava3.core.sequence.ProteinSequence;
import org.expasy.jpl.commons.utils.RegexConstants;
import org.expasy.jpl.io.AbstractIterativeReader;
import org.expasy.jpl.io.mol.reader.fasta.HeaderParser;
import org.openide.util.Lookup;

import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.io.Reader;
import java.net.URI;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Scanner;

/**
 * @author: fnikitin
 * Date: 10/5/12
 */
public class FastaReader extends AbstractIterativeReader<ProteinSequence> {

	private static final String ENTRY_DELIMITOR = "("+ RegexConstants.LINE_DELIMITOR + ")>";

	private Scanner scanner;

	private String lastBlock;

	private final List<HeaderParser> headerParsers;
	private HeaderParser currentHeaderParser;

	public FastaReader(File file) throws IOException {

		this(new FileReader(file), file.toURI());
	}

	public FastaReader(Reader reader, URI source) throws IOException {

		super(reader, source);

		headerParsers = new ArrayList<HeaderParser>();

		Lookup lookup = Lookup.getDefault();

		for (HeaderParser headerParser : lookup.lookupAll(HeaderParser.class)) {

			addHeaderParser(headerParser);
		}

        if (headerParsers.size() == 0) {

            //System.err.println("No HeaderParser implementation class found: org.openide.util.Lookup was not able to work correctly " +
            //        "(hint: check that Annotation Compiler Processing is enable)");

            throw new IllegalStateException("No HeaderParser implementation class found: org.openide.util.Lookup was not able to work correctly " +
		            "(hint: check that Annotation Compiler Processing is enable)");
        } else {

            currentHeaderParser = headerParsers.get(0);
        }

		scanner = new Scanner(context.getCurrentReader());
		scanner.useDelimiter(ENTRY_DELIMITOR);
	}

	public void addHeaderParser(HeaderParser parser) {

		headerParsers.add(parser);
	}

	protected List<HeaderParser> getHeaderParsers() {

		return headerParsers;
	}

	@Override
	protected ProteinSequence parseNextEntry(ParseContext context) throws IOException {

		// loop while the next entry does not match the filter
		while (scanner.hasNext()) {
			lastBlock = scanner.next();

			if (lastBlock.charAt(0) == '>') {
				lastBlock = lastBlock.substring(1);
			}
			ProteinSequence entry = parseBlock(lastBlock);

			if (entry != null) {
				return entry;
			}
		}
		return null;
	}

	/**
	 * Get header and sequence from the given param string depending on the
	 * fasta header parsing mode and the fasta header formats set.
	 *
	 * @param fastaBlock the fasta entry string
	 * @return an instance of {@ProteinSequence}
	 */
	private ProteinSequence parseBlock(String fastaBlock) {

		List<String> fastaLines = Arrays.asList(fastaBlock.split(RegexConstants.LINE_DELIMITOR));

		List<String> currentSequence = fastaLines.subList(1, fastaLines.size());

		ProteinSequence protein = new ProteinSequence(list2Line(currentSequence));

        if (currentHeaderParser != null)
		    parseHeader(fastaLines.get(0), protein);

		return protein;
	}

	protected boolean parseHeader(String header, ProteinSequence protein) {

		boolean parsed = currentHeaderParser.parseHeader(header, protein);

		if (!parsed) {

			for (HeaderParser parser : headerParsers) {

				if (parser.parseHeader(header, protein)) {

					currentHeaderParser = parser;
					break;
				}
			}
		}

		return parsed;
	}

	private static String list2Line(List<String> list) {

		StringBuffer sb = new StringBuffer();

		for (String line : list) {
			sb.append(line);
		}
		return sb.toString();
	}
}
