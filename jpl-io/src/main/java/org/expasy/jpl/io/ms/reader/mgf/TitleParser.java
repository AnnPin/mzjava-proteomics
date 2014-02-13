package org.expasy.jpl.io.ms.reader.mgf;

import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;

/**
 * This interface has to be implemented by parsers that can extract information from
 * the MGF {@code TITLE} line.
 *
 * @version 1.0
 */
public interface TitleParser {

    boolean parseTitle(String title, MsnSpectrum spectrum);
}
