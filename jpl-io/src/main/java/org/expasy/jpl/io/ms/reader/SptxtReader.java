/**
 * Copyright (c) 2010, SIB. All rights reserved.
 *
 * SIB (Swiss Institute of Bioinformatics) - http://www.isb-sib.ch Host -
 * https://sourceforge.net/projects/javaprotlib/
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 * Redistributions of source code must retain the above copyright notice, this
 * list of conditions and the following disclaimer. Redistributions in binary
 * form must reproduce the above copyright notice, this list of conditions and
 * the following disclaimer in the documentation and/or other materials provided
 * with the distribution. Neither the name of the SIB/GENEBIO nor the names of
 * its contributors may be used to endorse or promote products derived from this
 * software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL SIB/GENEBIO BE LIABLE FOR ANY DIRECT,
 * INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
 * (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
 * ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 * (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
 * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */
package org.expasy.jpl.io.ms.reader;


import com.google.common.base.Function;
import org.expasy.jpl.core.mol.modif.Modification;
import org.expasy.jpl.core.mol.modif.unimod.UnimodManager;
import org.expasy.jpl.core.ms.spectrum.PeakList;

import java.io.File;
import java.io.FileReader;
import java.io.IOException;
import java.io.Reader;
import java.net.URI;
import java.util.HashMap;
import java.util.Map;


/**
 * Reader for {@code sptxt} format containing library of peptide ion
 * fragmentation annotated spectra.
 *
 * @author nikitin
 * @author ohorlach
 *
 * @version 1.0
 */
public final class SptxtReader extends AbstractMsLibReader {

    private static final String PEAK_WITH_ANNOT_REGEXP =
            PEAK_REAL_REAL_REGEXP + "\\s+\"?([^\\s]+).*$";

    public static final String NUMBER_PEAKS_TOKEN = "NumPeaks";

    public SptxtReader(File file, PeakList.Precision precision) throws IOException {

        this(new FileReader(file), file.toURI(), precision, true, new DefaultStringToModificationFunction());
    }

    public SptxtReader(File file, PeakList.Precision precision, boolean fetchAnnotations, Function<String, Modification> modConverterFunction) throws IOException {

        this(new FileReader(file), file.toURI(), precision, fetchAnnotations, modConverterFunction);
    }

    public SptxtReader(File file, PeakList.Precision precision, boolean fetchAnnotations) throws IOException {

        this(new FileReader(file), file.toURI(), precision, fetchAnnotations, new DefaultStringToModificationFunction());
    }

    public SptxtReader(Reader reader, URI spectraSource, PeakList.Precision precision) throws IOException {

        this(reader, spectraSource, precision, true, new DefaultStringToModificationFunction());
    }

    public SptxtReader(Reader reader, URI spectraSource, PeakList.Precision precision, boolean fetchAnnotations) throws IOException {

        this(reader, spectraSource, precision, fetchAnnotations, new DefaultStringToModificationFunction());
    }

    public SptxtReader(Reader reader, URI spectraSource, PeakList.Precision precision, boolean fetchAnnotations, Function<String, Modification> modConverterFunction) throws IOException {

        super(reader, spectraSource, precision, fetchAnnotations, modConverterFunction);
    }

    @Override
    public String getPeakRegExp() {
        return PEAK_WITH_ANNOT_REGEXP;
    }

    @Override
    public String getPeakNumberToken() {
        return NUMBER_PEAKS_TOKEN;
    }

    private static class DefaultStringToModificationFunction implements Function<String, Modification> {

        private final Map<String, String> spTxtToPsiMsName = new HashMap<String, String>();

        private DefaultStringToModificationFunction() {

            spTxtToPsiMsName.put("ICAT_light", "ICAT-C");
            spTxtToPsiMsName.put("ICAT_heavy", "ICAT-C:13C(9)");
            spTxtToPsiMsName.put("AB_old_ICATd0", "ICAT-D");
            spTxtToPsiMsName.put("AB_old_ICATd8", "ICAT-D:2H(8)");
            spTxtToPsiMsName.put("Deamidation", "Deamidated");
            spTxtToPsiMsName.put("Pyro-cmC", "Pyro-carbamidomethyl");
            spTxtToPsiMsName.put("Pyro-glu", "Gln->pyro-Glu ");
            spTxtToPsiMsName.put("Pyro_glu", "Glu->pyro-Glu");
            spTxtToPsiMsName.put("Amide", "Amidated");
        }

        @Override
        public Modification apply(String input) {

            if(spTxtToPsiMsName.containsKey(input))
                input = spTxtToPsiMsName.get(input);

            return UnimodManager.getModification(input).orNull();
        }
    }
}
