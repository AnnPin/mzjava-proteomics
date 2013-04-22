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

import com.google.common.base.Preconditions;
import com.google.common.collect.Lists;
import org.expasy.jpl.core.mol.AminoAcid;
import org.expasy.jpl.core.mol.chem.CompositionMassFactory;
import org.expasy.jpl.core.mol.modif.Modification;
import org.expasy.jpl.core.mol.modif.ModificationFactory;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;
import org.expasy.jpl.core.ms.ident.SearchResult;
import org.expasy.jpl.core.ms.ident.SpectrumIdentifier;
import org.expasy.jpl.core.ms.lc.TimeUnit;

import java.sql.ResultSet;
import java.sql.SQLException;
import java.util.Collection;
import java.util.HashMap;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * @author ohorlach
 * @version sqrt -1
 */
public class MaxQuantReader extends AbstractPsmCsvReader {

    private Map<String, Modification> modificationMap = new HashMap<String, Modification>();

    private Pattern aaPattern = Pattern.compile("(.)\\((..)\\)|([A-Z])");

    public MaxQuantReader() {

        addModification("de", ModificationFactory.newModification("de", CompositionMassFactory.getInstance().getComposition("H-1N-1O")));
        addModification("ox", ModificationFactory.newModification("ox", CompositionMassFactory.getInstance().getComposition("O")));
        addModification("ac", ModificationFactory.newModification("ac", CompositionMassFactory.getInstance().getComposition("H2C2O")));
    }

    public void addModification(String symbol, Modification modification) {

        Preconditions.checkNotNull(symbol);

        modificationMap.put(symbol, modification);
    }

    @Override
    public Peptide makePeptide(ResultSet results) throws SQLException {

        Peptide peptide = new Peptide();

        Matcher matcher = aaPattern.matcher(results.getString("Modified sequence"));

        while (matcher.find()) {

            String modAA = matcher.group(1);
            String mod = matcher.group(2);
            String unModAA = matcher.group(3);

            if(modAA != null) {

                if("_".equals(modAA)) {

                    peptide.addNTermModification(modificationMap.get(mod));
                } else {

                    peptide.addAminoAcid(AminoAcid.valueOf(modAA));
                    peptide.addModificationAt(peptide.size() - 1, modificationMap.get(mod));
                }
            } else {

                peptide.addAminoAcid(AminoAcid.valueOf(unModAA));
            }
        }

        return peptide;
    }

    @Override
    protected SpectrumIdentifier getSpectrumId(ResultSet results) throws SQLException {

        int charge = results.getInt("Charge");
        int scanNumber = results.getInt("Scan number");

        SpectrumIdentifier identifier = new SpectrumIdentifier();
        identifier.setAssumedCharge(charge);
        identifier.setIndex(results.getInt("Scan index"));
        identifier.addScanNumber(scanNumber);
        identifier.setPrecursorNeutralMass(results.getDouble("Mass"));
        identifier.setSpectrum(results.getString("Raw file") + "." + scanNumber + "." + scanNumber + "." + charge);
        identifier.addRetentionTime(results.getDouble("Retention time"), TimeUnit.MINUTE);

        return identifier;
    }

    @Override
    protected Collection<String> getAccessionNumbers(ResultSet results) throws SQLException {

        String[] accessions = results.getString("Proteins").split(";");

        return Lists.newArrayList(accessions);
    }

    @Override
    protected SearchResult makeSearchResults(ResultSet results) throws SQLException {

        SearchResult searchResult = new SearchResult();
        searchResult.setRank(0);

//                searchResult.setMassDiff(results.getDouble("Mass Error [ppm]"));
        searchResult.setNumMissedCleavages(results.getInt("Missed cleavages"));
        searchResult.setTotalNumIons(results.getInt("Number of Matches"));
        searchResult.addScore("score", results.getDouble("Score"));
        searchResult.addScore("delta-score", results.getDouble("Delta score"));

        return searchResult;
    }
}
