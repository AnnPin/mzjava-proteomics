package org.expasy.jpl.io.ms.reader;


import com.google.common.io.Files;
import org.expasy.jpl.core.ms.spectrum.LibrarySpectrum;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.PeakList;
import org.expasy.jpl.core.ms.spectrum.annot.PeakAnnotation;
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

    public static <A extends PeakAnnotation> IterativeReader<MsnSpectrum<A>> newMsnSpectraReader(File file, PeakList.Precision precision) throws IOException {

		String extension = Files.getFileExtension(file.getName()).toLowerCase();

		if ("dta".equals(extension)) {

			return new DtaReader<A>(file, precision);
		} else if ("mgf".equals(extension)) {

			return new MgfReader<A>(file, precision);
		} else if ("mzxml".equals(extension)) {

			return new MzxmlReader<A>(file, precision);
		}  else {

            throw new IllegalStateException("Do not have a reader that can read " + extension + " files");
        }
	}

    public static IterativeReader<LibrarySpectrum> newLibrarySpectraReader(File file, PeakList.Precision precision) throws IOException {

        String extension = Files.getFileExtension(file.getName()).toLowerCase();

        if ("msp".equals(extension)) {

            return new MspReader(file, precision);
        } else if ("sptxt".equals(extension)){

            return new SptxtReader(file, precision);
        } else {

            throw new IllegalStateException("Do not have a reader that can read " + extension + " files");
        }
    }
}
