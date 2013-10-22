package org.expasy.jpl.io.ms.reader;


import com.google.common.collect.Sets;
import org.expasy.jpl.core.ms.spectrasim.peakprocessor.PeakProcessor;
import org.expasy.jpl.core.ms.spectrasim.peakprocessor.PeakProcessorChain;
import org.expasy.jpl.core.ms.spectrum.MetaData;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.Spectrum;
import org.expasy.jpl.core.ms.spectrum.UnsortedPeakListException;
import org.expasy.jpl.core.ms.spectrum.annot.PeakAnnotation;
import org.expasy.jpl.io.AbstractIterativeReader;

import java.io.File;
import java.io.IOException;
import java.io.Reader;
import java.net.URI;
import java.util.List;
import java.util.Set;

import static com.google.common.base.Preconditions.checkNotNull;

public abstract class AbstractMsReader<A extends PeakAnnotation, M extends MetaData, S extends Spectrum<A, M>> extends AbstractIterativeReader<S> {

    public enum ConsistencyCheck {

        PEAKS_COUNT,
        LOWEST_MZ,
        HIGHEST_MZ,
        MOST_INTENSE_PEAK,
        TOTAL_ION_CURRENT
    }

	protected PeakList.Precision precision;
    protected boolean acceptUnsortedSpectra;
	private String header;
    private Set<ConsistencyCheck> consistentyChecks;
    private PeakProcessorChain<A> processorChain;

	protected AbstractMsReader(File file, PeakList.Precision precision) throws IOException {

		super(file);

		init(precision);
	}

	protected AbstractMsReader(Reader reader, URI source, PeakList.Precision precision) throws IOException {

		super(reader, source);

		init(precision);
	}

	private void init(PeakList.Precision precision) throws IOException {

		this.precision = precision;
		header = parseHeader(context);

        consistentyChecks = Sets.newHashSet();
        processorChain = new PeakProcessorChain<A>();
    }

    public void removeConsistencyChecks(Set<ConsistencyCheck> ccs) {

        checkNotNull(ccs);

        for (ConsistencyCheck cc : ccs) {

            consistentyChecks.remove(cc);
        }
    }

    public void addConsistencyChecks(Set<ConsistencyCheck> ccs) {

        checkNotNull(ccs);

        for (ConsistencyCheck cc : ccs) {

            consistentyChecks.add(cc);
        }
    }

    public void addPeakProcessor(PeakProcessor<A, A> peakProcessor) {

        checkNotNull(peakProcessor);

        processorChain.add(peakProcessor);
    }

    @Override
    public S next() throws IOException {

        S spectrum = super.next();

        if (!processorChain.isEmpty()) spectrum.apply(processorChain);

        if (consistentyChecks.size() > 0) consistencyChecks(spectrum, consistentyChecks);

        return spectrum;
    }

    protected void consistencyChecks(S spectrum, Set<ConsistencyCheck> consistentyChecks) {

        // do nothing
    }

	public void acceptUnsortedSpectra() {

		acceptUnsortedSpectra = true;
	}

	/**
	 * This is called on reader initialization.  Subclasses should parse any information that occurs
	 * before the first spectrum.  The information can returned as a string
	 *
	 * @param context the parser context
	 * @return the data that is before the first spectrum
	 * @throws IOException
	 */
	protected abstract String parseHeader(ParseContext context) throws IOException;

	@SuppressWarnings("UnusedDeclaration")
    public String getHeader() {

		return header;
	}

	/**
	 * Potentially non-order add peaks to spectrum.
	 *
	 * @param spectrum                 the spectrum to add peaks into.
	 * @param mzs                      the peak's m/zs.
	 * @param intensities              the peak's intensities.
	 * @throws org.expasy.jpl.core.ms.spectrum.UnsortedPeakListException if reader is not allowed to add unsorted peaklists.
	 */
	protected void addPeaksToSpectrum(Spectrum<A, M> spectrum, double[] mzs, double[] intensities) {

		checkNotNull(spectrum);

		if (!acceptUnsortedSpectra) {

			// catch lower-level runtime exception to rethrow appropriate higher-level runtime exception
			try {

				spectrum.addSorted(mzs, intensities, mzs.length);
			} catch (UnsortedPeakListException e) {

				throw new UnsortedPeakListException(context+": cannot read unsorted spectrum!", e);
			}
		} else {

			// add peaks separately (potentially unordered)
			for (int i = 0; i < mzs.length; i++) {

				spectrum.add(mzs[i], intensities[i]);
			}
		}
	}

	/**
	 * Potentially non-order add peak to spectrum.
	 *
	 * @param spectrum    the spectrum to add peak into.
	 * @param mz          the peak's m/z.
	 * @param intensity   the peak's intensity.
	 * @return the index at which the peak was added
	 * @throws org.expasy.jpl.core.ms.spectrum.UnsortedPeakListException if reader is not allowed to add unsorted peaklists.
	 */
	protected int addPeakToSpectrum(Spectrum<A, M> spectrum, double mz, double intensity) {

		checkNotNull(spectrum);

		if (!acceptUnsortedSpectra) {

			if (spectrum.size() == 0 || mz >= spectrum.getMzAt(spectrum.size()-1) ) {

				return spectrum.add(mz, intensity);
			} else {

				throw new UnsortedPeakListException(context + ": cannot read unsorted spectrum!", spectrum.size() - 1);
			}
		} else {

			return spectrum.add(mz, intensity);
		}

	}

	/**
	 * Potentially non-order add annotated peak to spectrum.
	 *
	 * @param spectrum    the spectrum to add peak into.
	 * @param mz          the peak's m/z.
	 * @param intensity   the peak's intensity.
	 * @param annots      the peak's annotations.
	 * @return the index at which the peak was added
	 * @throws org.expasy.jpl.core.ms.spectrum.UnsortedPeakListException if reader is not allowed to add unsorted peaklists.
	 */
	protected int addPeakToSpectrum(Spectrum<A, M> spectrum, double mz, double intensity, List<A> annots) {

		checkNotNull(spectrum);

		if (!acceptUnsortedSpectra) {

			if (spectrum.size() == 0 || mz >= spectrum.getMzAt(spectrum.size() - 1)) {

				return spectrum.add(mz, intensity, annots);
			} else {

				throw new UnsortedPeakListException(context + ": cannot read unsorted spectrum!", spectrum.size() - 1);
			}
		} else {

			return spectrum.add(mz, intensity, annots);
		}

	}

}
