package org.expasy.jpl.io.mol.reader;

import org.expasy.jpl.commons.utils.RegexConstants;
import org.expasy.jpl.core.mol.polymer.prot.Protein;
import org.expasy.jpl.io.AbstractIterativeReader;
import org.expasy.jpl.io.mol.reader.fasta.FastaHeaderParser;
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
 * @author fnikitin
 */
public class FastaReader extends AbstractIterativeReader<Protein> {

	private static final String ENTRY_DELIMITOR = "("+ RegexConstants.LINE_DELIMITOR + ")>";

	private final Scanner scanner;

    private final List<FastaHeaderParser> headerParsers;
	private FastaHeaderParser currentHeaderParser;

	public FastaReader(File file) throws IOException {

		this(new FileReader(file));
	}

	public FastaReader(Reader reader) throws IOException {

		super(reader, URI.create("fasta"));

		headerParsers = new ArrayList<FastaHeaderParser>();

		Lookup lookup = Lookup.getDefault();

		for (FastaHeaderParser headerParser : lookup.lookupAll(FastaHeaderParser.class)) {

			addHeaderParser(headerParser);
		}

        if (headerParsers.size() == 0) {

            throw new IllegalStateException("No HeaderParser implementation class found: org.openide.util.Lookup was not able to work correctly " +
		            "(hint: check that Annotation Compiler Processing is enable)");
        } else {

            currentHeaderParser = headerParsers.get(0);
        }

		scanner = new Scanner(context.getCurrentReader());
		scanner.useDelimiter(ENTRY_DELIMITOR);
	}

	public void addHeaderParser(FastaHeaderParser parser) {

		headerParsers.add(parser);
	}

	@Override
	protected Protein parseNextEntry(ParseContext context) throws IOException {

		// loop while the next entry does not match the filter
		while (scanner.hasNext()) {
            String lastBlock = scanner.next();

			if (lastBlock.charAt(0) == '>') {
				lastBlock = lastBlock.substring(1);
			}
			Protein entry = parseBlock(lastBlock);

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
	 * @return an instance of ProteinSequence
	 */
	private Protein parseBlock(String fastaBlock) {

		List<String> fastaLines = Arrays.asList(fastaBlock.split(RegexConstants.LINE_DELIMITOR));

		List<String> currentSequence = fastaLines.subList(1, fastaLines.size());

		Protein.Builder builder = new Protein.Builder(list2Line(currentSequence));

        if (currentHeaderParser != null)
		    parseHeader(fastaLines.get(0), builder);

		return builder.build();
	}

	protected boolean parseHeader(String header, Protein.Builder builder) {

		boolean parsed = currentHeaderParser.parseHeader(header, builder);

		if (!parsed) {

			for (FastaHeaderParser parser : headerParsers) {

				if (parser.parseHeader(header, builder)) {

					currentHeaderParser = parser;
					break;
				}
			}
		}

        if(builder.getAccessionId() == null)
            builder.setAccessionId(header);

		return parsed;
	}

	private static String list2Line(List<String> list) {

		StringBuilder sb = new StringBuilder();

		for (String line : list) {
			sb.append(line);
		}
		return sb.toString();
	}
}
