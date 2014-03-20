package org.expasy.mzjava.io.ms.reader;


import org.expasy.mzjava.core.ms.spectrasim.peakprocessor.PeakProcessorChain;
import org.expasy.mzjava.core.ms.spectrum.PeakList;
import org.expasy.mzjava.core.ms.spectrum.Spectrum;
import org.expasy.mzjava.core.ms.spectrum.UnsortedPeakListException;
import org.expasy.mzjava.core.ms.spectrum.annot.PeakAnnotation;
import org.expasy.mzjava.core.io.AbstractIterativeReader;

import java.io.IOException;
import java.io.Reader;
import java.net.URI;
import java.util.List;

import static com.google.common.base.Preconditions.checkNotNull;

public abstract class AbstractMsReader<A extends PeakAnnotation, S extends Spectrum<A>> extends AbstractIterativeReader<S> {

	protected final PeakList.Precision precision;
    protected boolean acceptUnsortedSpectra;
	private final String header;
    private final PeakProcessorChain<A> processorChain;

	protected AbstractMsReader(Reader reader, URI source, PeakList.Precision precision, PeakProcessorChain<A> processorChain) throws IOException {

		super(reader, source);

        this.precision = precision;
        header = parseHeader(context);

        this.processorChain = processorChain;
    }

    @Override
    public S next() throws IOException {

        S spectrum = super.next();

        if (!processorChain.isEmpty()) spectrum.apply(processorChain);

        return spectrum;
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
	 * @throws org.expasy.mzjava.core.ms.spectrum.UnsortedPeakListException if reader is not allowed to add unsorted peaklists.
	 */
	protected void addPeaksToSpectrum(Spectrum<A> spectrum, double[] mzs, double[] intensities) {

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
	 * @throws org.expasy.mzjava.core.ms.spectrum.UnsortedPeakListException if reader is not allowed to add unsorted peaklists.
	 */
	protected int addPeakToSpectrum(Spectrum<A> spectrum, double mz, double intensity) {

		checkNotNull(spectrum);

		if (!acceptUnsortedSpectra) {

			if (spectrum.size() == 0 || mz >= spectrum.getMz(spectrum.size() - 1) ) {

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
	 * @throws org.expasy.mzjava.core.ms.spectrum.UnsortedPeakListException if reader is not allowed to add unsorted peaklists.
	 */
	protected int addPeakToSpectrum(Spectrum<A> spectrum, double mz, double intensity, List<A> annots) {

		checkNotNull(spectrum);

		if (!acceptUnsortedSpectra) {

			if (spectrum.size() == 0 || mz >= spectrum.getMz(spectrum.size() - 1)) {

				return spectrum.add(mz, intensity, annots);
			} else {

				throw new UnsortedPeakListException(context + ": cannot read unsorted spectrum!", spectrum.size() - 1);
			}
		} else {

			return spectrum.add(mz, intensity, annots);
		}

	}

}
