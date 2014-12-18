/**
 * Copyright (c) 2010, SIB. All rights reserved.
 *
 * SIB (Swiss Institute of Bioinformatics) - http://www.isb-sib.ch Host -
 * http://mzjava.expasy.org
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
package org.expasy.mzjava.proteomics.ms.ident;

import com.google.common.base.Optional;
import org.expasy.mzjava.core.ms.spectrum.MsnSpectrum;
import org.expasy.mzjava.proteomics.mol.modification.Modification;

import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * @author Oliver Horlacher
 * @version 1.0
 */
public abstract class SearchResultMap {

    private final Map<PeptideMatch, SpectrumIdentifier> resultIdentifierMap = new HashMap<PeptideMatch, SpectrumIdentifier>();

    //review this needs to be final
    private ModificationMatchResolver modResolver;

    public abstract List<PeptideMatch> getResults(MsnSpectrum spectrum);

    protected SearchResultMap(){

        this(new ModificationMatchResolver() {
            @Override
            public Optional<Modification> resolve(ModificationMatch modMatch) {

                if (modMatch == null) return Optional.absent();

                if (modMatch.getCandidateCount() == 0) return Optional.absent();
                else return Optional.of(modMatch.getModificationCandidate(0));
            }
        });
    }

    protected SearchResultMap(ModificationMatchResolver modResolver) {

        this.modResolver = modResolver;
    }

    public Optional<SpectrumIdentifier> getIdentifier(PeptideMatch searchResult) {

        return Optional.fromNullable(resultIdentifierMap.get(searchResult));
    }

    public void put(SpectrumIdentifier identifier, PeptideMatch searchResult) {

        doPut(identifier, searchResult);
        resultIdentifierMap.put(searchResult, identifier);
    }

    protected abstract void doPut(SpectrumIdentifier identifier, PeptideMatch searchResult);

    public ModificationMatchResolver getModResolver() {
        return modResolver;
    }
    public void setModResolver(ModificationMatchResolver modResolver) {
        this.modResolver = modResolver;
    }

    /**
     * Removes the file extension
     *
     * @param name the name of the file
     * @return the name of the file without the extension
     */
    protected static String removeExtension(String name) {

        int index = name.lastIndexOf(".");
        return name.substring(0, index);
    }

}
