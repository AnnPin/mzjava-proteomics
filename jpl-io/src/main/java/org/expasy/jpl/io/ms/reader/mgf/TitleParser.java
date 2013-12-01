package org.expasy.jpl.io.ms.reader.mgf;

import org.expasy.jpl.core.ms.spectrum.MetaData;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrumGeneric;
import org.expasy.jpl.core.ms.spectrum.Spectrum;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;

/**
 * This interface has to be implemented by parsers that can extract information from
 * the MGF {@code TITLE} line.
 *
 * @version 1.0
 */
public interface TitleParser<A extends FragmentAnnotation, M extends MetaData> {

    boolean parseTitle(String title, MsnSpectrumGeneric<A, M> spectrum);

    Class<M> getMetaDataClass();
}
