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

import com.google.common.collect.ListMultimap;
import org.expasy.mzjava.core.mol.MassCalculator;
import org.expasy.mzjava.core.mol.PeriodicTable;
import org.expasy.mzjava.core.ms.peaklist.Peak;
import org.expasy.mzjava.core.ms.spectrum.MsnSpectrum;
import org.expasy.mzjava.proteomics.mol.AminoAcid;
import org.expasy.mzjava.proteomics.mol.modification.ModAttachment;

import java.util.*;
import java.util.regex.Pattern;

/**
 * @author Markus Muller
 * @version 1.0
 */            //review should this be in core?
public class PandeySearchResultMap extends SearchResultMap {

    public static class PrecursorHash {

        private int charge;
        private int precursorMzInt;
        private int scan;
        private String name;

        public PrecursorHash(String name, int scan, Peak precursor) {
            precursorMzInt = (int) Math.round(10*precursor.getMass());
            this.charge = precursor.getCharge();
            this.scan = scan;
            this.name = name;
        }

        @Override
        public boolean equals(Object o) {
            if (this == o) return true;
            if (!(o instanceof PrecursorHash)) return false;

            PrecursorHash that = (PrecursorHash) o;

            if (charge != that.charge) return false;
            if (precursorMzInt != that.precursorMzInt) return false;
            if (scan != that.scan) return false;
            if (!name.equals(that.name)) return false;

            return true;
        }

        @Override
        public int hashCode() {
            int result = charge;
            result = 31 * result + precursorMzInt;
            result = 31 * result + scan;
            result = 31 * result + name.hashCode();
            return result;
        }
    }

    private final Map<PrecursorHash, List<PeptideMatch>> titleMap = new HashMap<>();

    private final Pattern leadingZeroPattern = Pattern.compile("([^\\d])0+(\\d+)");

    public PandeySearchResultMap(ModificationMatchResolver modResolver) {

        super(modResolver);
    }

    protected void doPut(SpectrumIdentifier spectrumIdentifier, PeptideMatch searchResult) {

        String sequence = searchResult.toSymbolString();
        ListMultimap<Integer, ModificationMatch> sideChainMatchMap  = searchResult.getSideChainMatchMap();
        Set<Integer> indexes = sideChainMatchMap.keySet();
        for (Integer index : indexes) {
            List<ModificationMatch> modificationMatches = sideChainMatchMap.get(index);
            List<ModificationMatch> correctedModificationMatches = new ArrayList<>();
            for (ModificationMatch modificationMatch: modificationMatches) {
                double mass = modificationMatch.getMassShift()+ AminoAcid.valueOf(sequence.charAt(index)).getMassOfMonomer();
                correctedModificationMatches.add(new ModificationMatch(mass));
            }
            sideChainMatchMap.replaceValues(index,correctedModificationMatches);
        }

        ListMultimap<ModAttachment, ModificationMatch> termMatchMap  = searchResult.getTermMatchMap();
        Set<ModAttachment> attachments = termMatchMap.keySet();
        for (ModAttachment attachment : attachments) {
            List<ModificationMatch> modificationMatches = termMatchMap.get(attachment);
            List<ModificationMatch> correctedModificationMatches = new ArrayList<>();
            for (ModificationMatch modificationMatch: modificationMatches) {
                double mass  = modificationMatch.getMassShift();
                if (attachment==ModAttachment.C_TERM)
                    mass += PeriodicTable.H_MASS * 2 + PeriodicTable.O_MASS;
                else
                    mass += PeriodicTable.H_MASS;

                correctedModificationMatches.add(new ModificationMatch(mass));
            }
            termMatchMap.replaceValues(attachment,correctedModificationMatches);
        }

        double mass = spectrumIdentifier.getPrecursorNeutralMass();
        double actualMass = searchResult.toPeptide(getModResolver()).getMolecularMass();
        if (Math.abs(mass-actualMass)>0.5) {
            mass = actualMass;
            spectrumIdentifier.setPrecursorNeutralMass(mass);
        }

        int charge = spectrumIdentifier.getAssumedCharge();
        double mz  = (mass + (charge * MassCalculator.PROTON_MASS)) /charge;
        Peak precursor = new Peak(mz,0.0,charge);

        int scan = spectrumIdentifier.getScanNumbers().getFirst().getMinScanNumber();

        String name = spectrumIdentifier.getSourceName().replaceAll("\\..*$","");

        PrecursorHash precursorHash = new PrecursorHash(name,scan,precursor);
        List<PeptideMatch> resultList = titleMap.get(precursorHash);
        if(resultList == null) {

            resultList = new ArrayList<>();
            titleMap.put(precursorHash, resultList);
        }
        resultList.add(searchResult);
    }

    @Override
    public List<PeptideMatch> getResults(MsnSpectrum spectrum) {

        Peak precursor = new Peak(spectrum.getPrecursor());
        int scan = spectrum.getScanNumbers().getFirst().getMinScanNumber();

        String[] names = spectrum.getSpectrumSource().getPath().split("/");
        String name = names[names.length-1].replaceAll("_f\\d\\d\\..*$", "");

        PrecursorHash precursorHash = new PrecursorHash(name,scan,precursor);
        List<PeptideMatch> searchResults = titleMap.get(precursorHash);

        return searchResults == null ? Collections.<PeptideMatch>emptyList() : searchResults;
    }

}
