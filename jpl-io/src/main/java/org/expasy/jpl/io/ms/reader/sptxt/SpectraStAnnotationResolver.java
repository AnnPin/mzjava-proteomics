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
package org.expasy.jpl.io.ms.reader.sptxt;

import com.google.common.base.Optional;
import org.expasy.jpl.commons.utils.RegexConstants;
import org.expasy.jpl.core.mol.AminoAcid;
import org.expasy.jpl.core.mol.Mass;
import org.expasy.jpl.core.mol.NumericMass;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;
import org.expasy.jpl.core.ms.spectrum.IonType;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;
import org.expasy.jpl.core.ms.spectrum.annot.LibraryPeakAnnotation;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * @author ohorlach
 * @version sqrt -1
 */
public class SpectraStAnnotationResolver implements AnnotationResolver {

    @Override
    public List<LibraryPeakAnnotation> resolveAnnotations(String value, Peptide peptide) {

        if(value.startsWith("?")) return Collections.emptyList();

        final String[] split = value.split("\\s+")[0].split(",");
        List<LibraryPeakAnnotation> annotationList = new ArrayList<LibraryPeakAnnotation>(split.length);

        for (final String annotation : split) {
            LibraryPeakAnnotation peakAnnotation;

            // do not parse unknown annots and internals
            if (annotation.charAt(0) != '?'
                    && !annotation.substring(0, 3).equals("Int")) {

                peakAnnotation = new LibraryPeakAnnotation(0, 0, 0, Optional.fromNullable(parseAnnotation(annotation, peptide)));

                annotationList.add(peakAnnotation);
            }
        }

        return annotationList;
    }

    /**
     * Parse annotation from the given string.
     *
     * @param annot the annotation to parse.
     * @return an annotation.
     */ //todo this should read the stats and return a LibraryPeakAnnotations
    public FragmentAnnotation parseAnnotation(final String annot, final Peptide peptide) {

        AminoAcid aa = null;
        IonType ionType = null;
        int residueNumber = 0;
        double neutralLossMass = 0;
        int charge = 1;
        boolean hasC13 = false;
        int c13Number = 0;
        double mzDiff = 0;

        // 1: type, 2: res#, 3: nl, 4: charge,
        // 5: isotope, 6: isotope#, 7: mz diff
        final String regex =
                "([abcxyzp?]|I[A-Z]{1,2})((?!-)" + RegexConstants.INTEGER
                        + ")?((?=[-+])" + RegexConstants.INTEGER + ")?\\*?(?:\\^("
                        + RegexConstants.INTEGER + "))?(i)?(" + RegexConstants.INTEGER
                        + "|\\+)?\\/(" + RegexConstants.REAL + ")";

        final Pattern annotPattern = Pattern.compile(regex);
        final Matcher matcher = annotPattern.matcher(annot);

        if (matcher.find()) {
            /** 1. Get fragment type */
            final char typeChar = matcher.group(1).charAt(0);

            // Immonium
            if (typeChar == 'I') {
                final char residueChar = matcher.group(1).charAt(1);

                // ionType = JPLImmoniumPeakType.getInstance(residueChar);
                ionType = IonType.i;
                try {
                    aa = AminoAcid.valueOf(residueChar);
                    residueNumber = 1;
                } catch (IllegalArgumentException e) {
                    throw new IllegalStateException("invalid immonium I" + residueChar + "!");
                }
            } else {
                switch (typeChar) {
                    case 'a':
                        ionType = IonType.a;
                        break;
                    case 'b':
                        ionType = IonType.b;
                        break;
                    case 'c':
                        ionType = IonType.c;
                        break;
                    case 'x':
                        ionType = IonType.x;
                        break;
                    case 'y':
                        ionType = IonType.y;
                        break;
                    case 'z':
                        ionType = IonType.z;
                        break;
                    case 'p':
                        // parental
                        ionType = IonType.p;
                        residueNumber = peptide.size();
                        break;
                    case '?':
                        // no annotation for this peak
                        return null;
                    default:
                        throw new IllegalStateException(typeChar + " : bad ion type ");
                }

                /** 2. Get number of residues */
                if (matcher.group(2) != null) {
                    residueNumber = Integer.parseInt(matcher.group(2));
                }
            }

            /** 3. Get neutral loss (da) */
            if (matcher.group(3) != null) {
                neutralLossMass = Double.parseDouble(matcher.group(3));
            }

            /** 4. charge number */
            if (matcher.group(4) != null) {
                charge = Integer.parseInt(matcher.group(4));
            }

            /** 5. C13 inside */
            if (matcher.group(5) != null) {
                hasC13 = true;
            }

            /**
             * 6. number of C13 (with optional number of c13 (int) or '+' if
             * unknown)
             */
            if (matcher.group(6) != null) {
                if (matcher.group(6).length() != 0) {
                    // max value C13 at most
                    if (matcher.group(6).equals("+")) {
                        c13Number = Integer.MAX_VALUE;
                    } else {
                        c13Number = Integer.parseInt(matcher.group(6));
                    }
                }
            }

            /** 7. exp-theo peak mz */
            if (matcher.group(7) != null) {

                mzDiff = Double.parseDouble(matcher.group(7));
            }
        }
        if (ionType == null) {
            return null;
        }

        Peptide peptideFragment;
        switch (ionType.getFragmentType()) {

            case MONOMER:
            case FORWARD:
            case REVERSE:
            case INTERNAL:

                peptideFragment = peptide.subSequence(ionType, Math.max(residueNumber, peptide.size())); //todo hack to make it work
                break;
            case INTACT:

                peptideFragment = peptide.copy();
                break;
            default:
                throw new IllegalArgumentException("Cannot create annotation for ions of type " + ionType);
        }

        FragmentAnnotation annotation =
                new FragmentAnnotation(ionType, charge, peptideFragment, 0, Mass.ZERO);

        if (neutralLossMass < 0) {

            annotation.setNeutralLoss(new NumericMass(neutralLossMass));
        }

        if (hasC13) {
            // if known C13 number
            if (c13Number > 0) {
                if (c13Number == Integer.MAX_VALUE) {

                    annotation.setIsotopeCount(0);
                } else {

                    annotation.setIsotopeCount(c13Number);
                }
            }
            // else deduce the number of carbon 13 in the current peak

        }

        return annotation;
    }

}
