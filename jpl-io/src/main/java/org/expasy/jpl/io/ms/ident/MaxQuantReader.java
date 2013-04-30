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

import com.google.common.base.Function;
import com.google.common.base.Preconditions;
import com.google.common.collect.ArrayListMultimap;
import com.google.common.collect.ListMultimap;
import com.google.common.collect.Lists;
import org.expasy.jpl.core.mol.AminoAcid;
import org.expasy.jpl.core.mol.chem.AtomicSymbol;
import org.expasy.jpl.core.mol.chem.Formula;
import org.expasy.jpl.core.mol.modif.ModAttachment;
import org.expasy.jpl.core.mol.modif.Modification;
import org.expasy.jpl.core.ms.ident.ModificationMatch;
import org.expasy.jpl.core.ms.ident.PeptideMatch;
import org.expasy.jpl.core.ms.ident.SpectrumIdentifier;
import org.expasy.jpl.core.ms.lc.TimeUnit;

import java.sql.ResultSet;
import java.sql.SQLException;
import java.util.*;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * @author ohorlach
 * @version sqrt -1
 */
public class MaxQuantReader extends AbstractPsmCsvReader {

    private final MaxQuantModConverterFunction modConverterFunction = new MaxQuantModConverterFunction();

    private Pattern aaPattern = Pattern.compile("(.)\\((..)\\)|([A-Z])");

    public MaxQuantReader() {

        addModification("de", new Modification("de", new Formula(AtomicSymbol.H, -1).add(AtomicSymbol.N, -1).add(AtomicSymbol.O), 0));
        addModification("ox", new Modification("ox", new Formula(AtomicSymbol.O), 0));
        addModification("ac", new Modification("ac", new Formula(AtomicSymbol.H, 2).add(AtomicSymbol.C, 2).add(AtomicSymbol.O), 0));
    }

    public void addModification(String symbol, Modification modification) {

        Preconditions.checkNotNull(symbol);

        modConverterFunction.put(symbol, modification);
    }

    @Override
    public PeptideMatch makePeptide(ResultSet results) throws SQLException {

        Matcher matcher = aaPattern.matcher(results.getString("Modified sequence"));

        List<AminoAcid> sequence = new ArrayList<AminoAcid>();
        ListMultimap<Object, ModificationMatch> modMatchMap = ArrayListMultimap.create();

        int size = 0;
        while (matcher.find()) {

            String modAA = matcher.group(1);
            String mod = matcher.group(2);
            String unModAA = matcher.group(3);

            if(modAA != null) {

                if("_".equals(modAA)) {

                    modMatchMap.put(size == 0 ? ModAttachment.N_TERM : ModAttachment.C_TERM,
                            new ModificationMatch(modConverterFunction.apply(mod)));
                } else {

                    sequence.add(AminoAcid.valueOf(modAA));
                    modMatchMap.put(size, new ModificationMatch(modConverterFunction.apply(mod)));
                    size += 1;
                }
            } else {

                sequence.add(AminoAcid.valueOf(unModAA));
                size += 1;
            }
        }

        PeptideMatch peptideMatch = new PeptideMatch(sequence);
        for(Object key : modMatchMap.keySet()) {

            for(ModificationMatch modMatch : modMatchMap.get(key)) {

                if (key instanceof Integer) {

                    peptideMatch.addModificationMatch((Integer)key, modMatch);
                } else if(key instanceof ModAttachment){

                    peptideMatch.addModificationMatch((ModAttachment)key, modMatch);
                }
            }
        }
        return peptideMatch;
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
    protected void setValues(PeptideMatch peptideMatch, ResultSet results) throws SQLException {

        peptideMatch.setRank(0);

//        peptideMatch.setMassDiff(results.getDouble("Mass Error [ppm]"));
        peptideMatch.setNumMissedCleavages(results.getInt("Missed cleavages"));
        peptideMatch.setTotalNumIons(results.getInt("Number of Matches"));
        peptideMatch.addScore("score", results.getDouble("Score"));
        peptideMatch.addScore("delta-score", results.getDouble("Delta score"));
    }

    private static class MaxQuantModConverterFunction implements Function<String, Modification> {

        private Map<String, Modification> modificationMap = new HashMap<String, Modification>();

        @Override
        public Modification apply(String input) {

            return modificationMap.get(input);
        }

        public void put(String name, Modification modification) {

            modificationMap.put(name, modification);
        }
    }
}
