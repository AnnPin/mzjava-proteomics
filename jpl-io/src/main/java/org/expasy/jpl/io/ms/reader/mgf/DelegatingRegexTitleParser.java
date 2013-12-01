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
import org.expasy.jpl.core.ms.lc.RetentionTimeInterval;
import org.expasy.jpl.core.ms.lc.TimeUnit;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrumGeneric;
import org.expasy.jpl.core.ms.spectrum.SpectrumMetaData;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;
import org.openide.util.lookup.ServiceProvider;

import java.util.ArrayList;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * A title parser that delegates
 *
 * @author ohorlach
 * @version 1.0
 */
@ServiceProvider(service=TitleParser.class)
public class DelegatingRegexTitleParser implements TitleParser<FragmentAnnotation, SpectrumMetaData> {

    private final List<TitleParser<FragmentAnnotation, SpectrumMetaData>> titleParsers = new ArrayList<TitleParser<FragmentAnnotation, SpectrumMetaData>>();
    private TitleParser<FragmentAnnotation, SpectrumMetaData> defaultTitleParser;

    public DelegatingRegexTitleParser() {

        titleParsers.add(new RegexScanNumTitleParser(Pattern.compile("scan\\s+(\\d+).*")));
        titleParsers.add(new TitleParser1());
        titleParsers.add(new TitleParser2());
        titleParsers.add(new TitleParser3());
        titleParsers.add(new TitleParser4());

        defaultTitleParser = titleParsers.get(0);
    }

    @Override
    public boolean parseTitle(String title, MsnSpectrumGeneric<FragmentAnnotation, SpectrumMetaData> spectrum) {

        if(defaultTitleParser.parseTitle(title, spectrum)) return true;

        for(TitleParser<FragmentAnnotation, SpectrumMetaData> titleParser : titleParsers) {

            if(titleParser.parseTitle(title, spectrum)) {

                defaultTitleParser = titleParser;
                return true;
            }
        }

        return false;
    }

    @Override
    public Class<SpectrumMetaData> getMetaDataClass() {

        return SpectrumMetaData.class;
    }

    private static class TitleParser1 implements TitleParser<FragmentAnnotation, SpectrumMetaData> {

        private Pattern pattern = Pattern.compile("^([^\\.]+)\\.(\\d+)\\.(\\d+)\\.(\\d+)");

        @Override
        public boolean parseTitle(String title, MsnSpectrumGeneric<FragmentAnnotation, SpectrumMetaData> spectrum) {

            Matcher matcher = pattern.matcher(title);

            if (matcher.find()) {

                try {

                    spectrum.getMetaData().addScanNumber(Integer.parseInt(matcher.group(2)));
                } catch (NumberFormatException e) {

                    return false;
                }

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

    private static class TitleParser2 implements TitleParser<FragmentAnnotation, SpectrumMetaData> {

        private Pattern pattern = Pattern.compile("[Ss]can\\s[Nn]umber\\s?(\\d+)");

        @Override
        public boolean parseTitle(String title, MsnSpectrumGeneric<FragmentAnnotation, SpectrumMetaData> spectrum) {

            Matcher matcher = pattern.matcher(title);

            if(matcher.find()) {

                try {

                    spectrum.getMetaData().addScanNumber(Integer.parseInt(matcher.group(1)));
                } catch (NumberFormatException e) {

                    return false;
                }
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

    private static class TitleParser3 implements TitleParser<FragmentAnnotation, SpectrumMetaData> {

        private Pattern pattern = Pattern.compile("[Ss]can\\s*(\\d+)");

        @Override
        public boolean parseTitle(String title, MsnSpectrumGeneric<FragmentAnnotation, SpectrumMetaData> spectrum) {

            Matcher matcher = pattern.matcher(title);

            if (matcher.find()) {

                try {

                    spectrum.getMetaData().addScanNumber(Integer.parseInt(matcher.group(1)));
                } catch (NumberFormatException e) {

                    return false;
                }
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

    private static class TitleParser4 implements TitleParser<FragmentAnnotation, SpectrumMetaData> {

        private Pattern scanNumberPattern = Pattern.compile("survey:S(\\d+)");
        private Pattern retentionTimePattern = Pattern.compile("start:(\\d+\\.?\\d+)[,\\s]end:(\\d+\\.?\\d+)");
        private Pattern precursorIntensityPattern = Pattern.compile("parent_area:(\\d+\\.?\\d+)");

        @Override
        public boolean parseTitle(String title, MsnSpectrumGeneric<FragmentAnnotation, SpectrumMetaData> spectrum) {

            Matcher scanNumberMatcher = scanNumberPattern.matcher(title);
            Matcher retentionTimeMatcher = retentionTimePattern.matcher(title);
            Matcher precursorIntensityMatcher = precursorIntensityPattern.matcher(title);

            SpectrumMetaData metaData = spectrum.getMetaData();

            if(scanNumberMatcher.find() && retentionTimeMatcher.find() && precursorIntensityMatcher.find()) {

                try {
                    metaData.addScanNumber(Integer.parseInt(scanNumberMatcher.group(1)));
                } catch (NumberFormatException e) {
                    return false;
                }

                try {

                    double rtStart = Double.parseDouble(retentionTimeMatcher.group(1));
                    double rtEnd = Double.parseDouble(retentionTimeMatcher.group(2));

                    if(rtStart == rtEnd) metaData.addRetentionTime(new RetentionTimeDiscrete(rtStart, TimeUnit.SECOND));
                    else metaData.addRetentionTime(new RetentionTimeInterval(rtStart, rtEnd, TimeUnit.SECOND));
                } catch (NumberFormatException e) {

                    return false;
                }

                try {

                    spectrum.getPrecursor().setIntensity(Double.parseDouble(precursorIntensityMatcher.group(1)));
                } catch (NumberFormatException e) {

                    return false;
                }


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
}
