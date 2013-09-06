package org.expasy.jpl.io.ms.reader;


import com.google.common.base.Optional;
import com.google.common.io.Files;
import org.expasy.jpl.core.ms.spectrum.LibrarySpectrum;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.expasy.jpl.io.IterativeReader;

import java.io.File;
import java.io.IOException;


/**
 * This class is a MS reader factory that provides new instance of MsReaders.
 *
 * @author nikitin
 * 
 * @version 1.0
 * 
 */
public class MsReaderFactory {

	public static Optional<IterativeReader<MsnSpectrum<SpectrumMetaData>>> newMsnSpectraReader(File file, PeakList.Precision precision) throws IOException {

		String extension = Files.getFileExtension(file.getName()).toLowerCase();

		if (extension.equals("dta")) {

			return Optional.<IterativeReader<MsnSpectrum<SpectrumMetaData>>>of(new DtaReader(file, precision));
		} else if (extension.equals("mgf")) {

			return Optional.<IterativeReader<MsnSpectrum<SpectrumMetaData>>>of(new MgfReader(file, precision));
		} else if (extension.equals("mzxml")) {

			return Optional.<IterativeReader<MsnSpectrum<SpectrumMetaData>>>of(new MzxmlJrapReader(file, precision));
		}  else {

            return Optional.absent();
        }
	}

    public static Optional<IterativeReader<LibrarySpectrum>> newLibrarySpectraReader(File file, PeakList.Precision precision) throws IOException {

        String extension = Files.getFileExtension(file.getName()).toLowerCase();

        if (extension.equals("msp")) {

            return Optional.<IterativeReader<LibrarySpectrum>>of(new MspReader(file, precision));
        } else if (extension.equals("sptxt")){

            return Optional.<IterativeReader<LibrarySpectrum>>of(new SptxtReader(file, precision));
        } else {

            return Optional.absent();
        }
    }
}
