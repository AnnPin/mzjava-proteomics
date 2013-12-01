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
package org.expasy.jpl.io.ms.reader.mgf;

import org.expasy.jpl.core.ms.lc.RetentionTimeDiscrete;
import org.expasy.jpl.core.ms.lc.TimeUnit;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrumGeneric;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;
import org.openide.util.lookup.ServiceProvider;

import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Parser for the title in mgf files exported by the Analyst software
 *
 * @author ohorlach
 * @version 1.0
 */
@ServiceProvider(service=TitleParser.class, position = 1000)
public class AnalystTitleParser implements TitleParser<FragmentAnnotation, SpectrumMetaData> {

    private Pattern retentionTimePattern = Pattern.compile("Elution:\\s?(\\d+\\.?\\d*)\\s?min");

    @Override
    public boolean parseTitle(String title, MsnSpectrumGeneric<FragmentAnnotation, SpectrumMetaData> spectrum) {

        Matcher matcher = retentionTimePattern.matcher(title);

        if (matcher.find()) {

            String time = matcher.group(1);
            spectrum.getMetaData().addRetentionTime(new RetentionTimeDiscrete(Double.parseDouble(time), TimeUnit.MINUTE));
            return true;
        } else {

            return false;
        }
    }

    @Override
    public Class<SpectrumMetaData> getMetaDataClass() {

        return SpectrumMetaData.class;
    }
}
