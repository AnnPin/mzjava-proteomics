package org.expasy.jpl.io.ms.reader;


import com.google.common.base.Optional;
import com.google.common.io.Files;
import org.expasy.jpl.core.ms.spectrum.LibrarySpectrum;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;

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

	public Optional<AbstractMsReader<MsnSpectrum<SpectrumMetaData>>> newMsnSpectraReader(File file, PeakList.Precision precision) throws IOException {

		String extension = Files.getFileExtension(file.getName()).toLowerCase();

		if (extension.equals("dta")) {

			return Optional.<AbstractMsReader<MsnSpectrum<SpectrumMetaData>>>of(new DtaReader(file, precision));
		} else if (extension.equals("mgf")) {

			return Optional.<AbstractMsReader<MsnSpectrum<SpectrumMetaData>>>of(new MgfReader(file, precision));
		} else if (extension.equals("mzxml")) {

			return Optional.<AbstractMsReader<MsnSpectrum<SpectrumMetaData>>>of(new MzxmlReader(file, precision));
		}  else {

            return Optional.absent();
        }
	}

    public Optional<AbstractMsReader<LibrarySpectrum>> newLibrarySpectraReader(File file, PeakList.Precision precision) throws IOException {

        String extension = Files.getFileExtension(file.getName()).toLowerCase();

        if (extension.equals("msp")) {

            return Optional.<AbstractMsReader<LibrarySpectrum>>of(new MspReader(file, precision));
        } else if (extension.equals("sptxt")){

            return Optional.<AbstractMsReader<LibrarySpectrum>>of(new SptxtReader(file, precision));
        } else {

            return Optional.absent();
        }
    }
}
