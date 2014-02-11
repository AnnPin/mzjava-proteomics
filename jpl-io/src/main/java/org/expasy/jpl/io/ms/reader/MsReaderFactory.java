package org.expasy.jpl.io.ms.reader;


import com.google.common.io.Files;
import org.expasy.jpl.core.ms.spectrum.LibrarySpectrum;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.PeakList;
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

    private MsReaderFactory() {
    }

    public static IterativeReader<MsnSpectrum> newMsnSpectraReader(File file, PeakList.Precision precision) throws IOException {

		String extension = Files.getFileExtension(file.getName()).toLowerCase();

		if (extension.equals("dta")) {

			return new DtaReader(file, precision);
		} else if (extension.equals("mgf")) {

			return new MgfReader(file, precision);
		} else if (extension.equals("mzxml")) {

			return new MzxmlReader(file, precision);
		}  else {

            throw new IllegalStateException("Do not have a reader that can read " + extension + " files");
        }
	}

    public static IterativeReader<LibrarySpectrum> newLibrarySpectraReader(File file, PeakList.Precision precision) throws IOException {

        String extension = Files.getFileExtension(file.getName()).toLowerCase();

        if (extension.equals("msp")) {

            return new MspReader(file, precision);
        } else if (extension.equals("sptxt")){

            return new SptxtReader(file, precision);
        } else {

            throw new IllegalStateException("Do not have a reader that can read " + extension + " files");
        }
    }
}
