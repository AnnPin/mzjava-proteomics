package org.expasy.jpl.io.ms.reader;


import org.expasy.jpl.core.ms.spectrum.*;
import org.expasy.jpl.core.ms.spectrum.annot.LibraryPeakAnnotation;
import org.expasy.jpl.io.AbstractIterativeReader;
import org.expasy.jpl.io.ms.MassSpectrumInfos;

import java.io.File;
import java.io.IOException;
import java.io.Reader;
import java.net.URI;
import java.util.List;

import static com.google.common.base.Preconditions.checkNotNull;

public abstract class AbstractMsReader<S extends Spectrum> extends AbstractIterativeReader<S> {

	protected static final MassSpectrumInfos EMPTY_INFOS = new MassSpectrumInfos.Builder().build();

	protected PeakList.Precision precision;
	private boolean acceptUnsortedSpectra;
	private String header;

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
	}

	public void acceptUnsortedSpectra() {

		acceptUnsortedSpectra = true;
	}

    // @return the informations on the MS experiment.
    public abstract MassSpectrumInfos getExperimentInfos() throws IOException;

	/**
	 * This is called on reader initialization.  Subclasses should parse any information that occurs
	 * before the first spectrum.  The information can returned as a string
	 *
	 * @param context the parser context
	 * @return the data that is before the first spectrum
	 * @throws IOException
	 */
	protected abstract String parseHeader(ParseContext context) throws IOException;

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
	protected void addPeaksToSpectrum(MsnSpectrum<SpectrumMetaData> spectrum, double[] mzs, double[] intensities) {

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
	protected int addPeakToSpectrum(MsnSpectrum<SpectrumMetaData> spectrum, double mz, double intensity) {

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
	protected int addPeakToSpectrum(LibrarySpectrum spectrum, double mz, double intensity, List<? extends LibraryPeakAnnotation> annots) {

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
