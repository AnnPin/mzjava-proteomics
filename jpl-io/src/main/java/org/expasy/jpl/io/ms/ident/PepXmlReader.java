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
package org.expasy.jpl.io.ms.ident;

import org.expasy.jpl.core.mol.AminoAcid;
import org.expasy.jpl.core.mol.AAMassTable;
import org.expasy.jpl.core.mol.MassTable;
import org.expasy.jpl.core.mol.NumericMass;
import org.expasy.jpl.core.mol.modif.Modification;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;
import org.expasy.jpl.core.ms.ident.SearchResult;
import org.expasy.jpl.core.ms.ident.SpectrumIdentifier;
import org.expasy.jpl.core.ms.spectrum.ScanNumberDiscrete;
import org.expasy.jpl.core.ms.spectrum.ScanNumberInterval;
import org.expasy.jpl.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis;
import org.expasy.jpl.io.ms.ident.pepxml.v117.NameValueType;
import org.expasy.jpl.io.ms.ident.pepxml.v117.PeptideprophetResult;

import javax.xml.bind.JAXBContext;
import javax.xml.bind.JAXBException;
import javax.xml.bind.Unmarshaller;
import java.io.InputStream;
import java.math.BigInteger;
import java.text.NumberFormat;

import static org.expasy.jpl.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis.MsmsRunSummary;
import static org.expasy.jpl.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery;

/**
 * @author ohorlach
 * @version 1.0
 */
public class PepXmlReader {

    private MassTable<AminoAcid> aaMassTable = AAMassTable.getInstance();

    private final NumberFormat format = NumberFormat.getNumberInstance();

    public PepXmlReader() {

        format.setMaximumFractionDigits(3);
    }

    public void parse(InputStream inputStream, IdentParserCallback callback) {

        try {

            Class<MsmsPipelineAnalysis> docClass = MsmsPipelineAnalysis.class;

            String packageName = docClass.getPackage().getName();
            JAXBContext jc = JAXBContext.newInstance(packageName);
            Unmarshaller u = jc.createUnmarshaller();
            MsmsPipelineAnalysis doc = (MsmsPipelineAnalysis) u.unmarshal(inputStream);

            for (MsmsRunSummary msmsRunSummary : doc.getMsmsRunSummary()) {
                for (SpectrumQuery query : msmsRunSummary.getSpectrumQuery()) {

                    SpectrumIdentifier identifier = new SpectrumIdentifier();
                    identifier.setSpectrum(query.getSpectrum());
                    int startScan = (int) query.getStartScan();
                    int endScan = (int) query.getEndScan();
                    if (startScan == endScan) identifier.addScanNumber(new ScanNumberDiscrete(startScan));
                    else identifier.addScanNumber(new ScanNumberInterval(startScan, endScan));

                    identifier.setPrecursorNeutralMass(query.getPrecursorNeutralMass());
                    identifier.setAssumedCharge(intValue(query.getAssumedCharge()));
                    identifier.setIndex((int) query.getIndex());

                    for (SpectrumQuery.SearchResult result : query.getSearchResult()) {

                        for (SpectrumQuery.SearchResult.SearchHit searchHit : result.getSearchHit()) {

                            processSearchHit(callback, identifier, searchHit);
                        }
                    }
                }
        }
        } catch (JAXBException e) {

            throw new IllegalStateException(e);
        }
    }

    private void processSearchHit(IdentParserCallback callback, SpectrumIdentifier identifier, SpectrumQuery.SearchResult.SearchHit searchHit) {

        SearchResult searchResult = new SearchResult();
        searchResult.setRank((int)searchHit.getHitRank());
        searchResult.setNumMatchedIons(intValue(searchHit.getNumMatchedIons()));
        searchResult.setTotalNumIons(intValue(searchHit.getTotNumIons()));
        searchResult.setMassDiff(parseDouble(searchHit.getMassdiff()));
        searchResult.setNumMissedCleavages(intValue(searchHit.getNumMissedCleavages()));
        searchResult.setRejected(parseBoolean(searchHit.getIsRejected()));

        Peptide peptide = new Peptide(searchHit.getPeptide());

        SpectrumQuery.SearchResult.SearchHit.ModificationInfo modInfo = searchHit.getModificationInfo();
        if(modInfo != null) copyModInfo(peptide, modInfo);

        for(NameValueType searchScore : searchHit.getSearchScore()) {

            final String name = searchScore.getName();
            final double value = parseDouble(searchScore.getValueAttribute());
            searchResult.addScore(name, value);
        }

        readAnalysisResult(searchHit, searchResult);

        searchResult.setPeptide(peptide);
        callback.peptideProteinRead(peptide, searchHit.getProtein());
        for(SpectrumQuery.SearchResult.SearchHit.AlternativeProtein altProtein : searchHit.getAlternativeProtein()) {

            callback.peptideProteinRead(peptide, altProtein.getProtein());
        }
        callback.resultRead(identifier, searchResult);
    }

    private void copyModInfo(Peptide peptide, SpectrumQuery.SearchResult.SearchHit.ModificationInfo modInfo) {

        for (SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass modAaMass : modInfo.getModAminoacidMass()) {

            int modPosition = modAaMass.getPosition().intValue() - 1;
            double totalMass = modAaMass.getMass();
            double mass = totalMass - aaMassTable.lookupResidueMass(peptide.getSymbolAt(modPosition));

            String label = format.format(mass);
            peptide.addModificationAt(modPosition, new Modification(label, new NumericMass(Double.parseDouble(label))));
        }
        if(modInfo.getModNtermMass() != null) {

            double mass = modInfo.getModNtermMass();
            String label = format.format(mass);
            peptide.addNTermModification(new Modification(label, new NumericMass(Double.parseDouble(label))));
        }
        if(modInfo.getModCtermMass() != null) {

            double mass = modInfo.getModCtermMass();
            String label = format.format(mass);
            peptide.addCTermModification(new Modification(label, new NumericMass(Double.parseDouble(label))));
        }
    }

    private int intValue(BigInteger integer) {

        return integer == null ? 0 : integer.intValue();
    }

    private void readAnalysisResult(SpectrumQuery.SearchResult.SearchHit searchHit, SearchResult searchResult) {

        for(SpectrumQuery.SearchResult.SearchHit.AnalysisResult analysisResult : searchHit.getAnalysisResult()) {

            Object any = analysisResult.getAny();
            if(any instanceof PeptideprophetResult) {

                PeptideprophetResult peptideprophetResult = (PeptideprophetResult)any;
                searchResult.addScore("peptideprophet", peptideprophetResult.getProbability());
            }
        }
    }

    private double parseDouble(String number) {

        if(number.startsWith("+-")) number = number.substring(2);

        return Double.parseDouble(number);
    }

    private boolean parseBoolean(BigInteger value) {

        return value != null && value.intValue() == 1;
    }
}
