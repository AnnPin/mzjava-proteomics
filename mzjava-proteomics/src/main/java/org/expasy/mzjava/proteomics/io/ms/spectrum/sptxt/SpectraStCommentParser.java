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
package org.expasy.mzjava.proteomics.io.ms.spectrum.sptxt;

import org.expasy.mzjava.proteomics.mol.modification.ModAttachment;

import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * @author Oliver Horlacher
 * @version sqrt -1
 */
public class SpectraStCommentParser implements SpectraLibCommentParser {

    @Override
    public boolean parseComment(String comment, SptxtSpectrumBuilder builder) {

        Pattern pattern = Pattern.compile("(\\w*?)=((?:\".*?\")|(?:[^\\s]*))");

        Matcher matcher = pattern.matcher(comment);
        boolean handled = false;
        while (matcher.find()) {

            String tag = matcher.group(1);
            String value = matcher.group(2);
            /*if (tag.equals("Fullname")) {

                handled = parseFullNameComment(value, builder);
            } else*/ if(tag.equals("Mods")) {

                handled = parseModsComment(value, builder);
            } else if(tag.equals("Protein")) {

                handled = parseProteinComment(value, builder);
            } else {

                handled = parseUnknownCommentTag(tag, value, builder);
            }
        }

        return handled;
    }

    boolean parseFullNameComment(String value, SptxtSpectrumBuilder builder) {

        int index1 = value.indexOf('.');
        int index2 = value.lastIndexOf('.');

        builder.setPeptideSequence(value.substring(index1 + 1, index2));
        int charge = Integer.parseInt(value.substring(value.lastIndexOf('/') + 1));
        builder.setPrecursorCharge(charge);
        return true;
    }

    protected boolean parseModsComment(String value, SptxtSpectrumBuilder builder) {

        String[] split = value.split("/");

        for(int i = 1; i < split.length; i++) { //starting at 1 because split 0 is the mod count

            String[] modSplit = split[i].split(",");

            int index = Integer.parseInt(modSplit[0]);

            if(index == -1)
                builder.addMod(ModAttachment.N_TERM, modSplit[2]);
            else if(index == -2)
                builder.addMod(ModAttachment.C_TERM, modSplit[2]);
            else
                builder.addMod(index, modSplit[2]);
        }

        return false;
    }

    protected boolean parseProteinComment(String value, SptxtSpectrumBuilder builder) {
        value = value.replaceAll("\"","");
        builder.addProteinAccessionNumber(value);
        return false;
    }

    protected boolean parseUnknownCommentTag(String tag, String value, SptxtSpectrumBuilder builder) {

        return false;
    }
}
