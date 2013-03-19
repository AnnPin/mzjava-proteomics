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
import org.apache.commons.io.FilenameUtils;
import org.expasy.jpl.core.mol.AminoAcid;
import org.expasy.jpl.core.mol.chem.CompositionMassFactory;
import org.expasy.jpl.core.mol.modif.Modification;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;
import org.expasy.jpl.core.ms.ident.SearchResult;
import org.expasy.jpl.core.ms.ident.SpectrumIdentifier;
import org.expasy.jpl.core.ms.lc.TimeUnit;

import java.io.File;
import java.io.UnsupportedEncodingException;
import java.net.URLEncoder;
import java.sql.*;
import java.util.HashMap;
import java.util.Map;
import java.util.Properties;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * @author ohorlach
 * @version sqrt -1
 */
public class MaxQuantReader {

    private Map<String, Modification> modificationMap = new HashMap<String, Modification>();

    private Pattern aaPattern = Pattern.compile("(.)\\((..)\\)|([A-Z])");

    public MaxQuantReader() {

        addModification("de", new Modification("de", CompositionMassFactory.getInstance().getComposition("H-1N-1O")));
        addModification("ox", new Modification("ox", CompositionMassFactory.getInstance().getComposition("O")));
        addModification("ac", new Modification("ac", CompositionMassFactory.getInstance().getComposition("H2C2O")));
    }

    public void addModification(String symbol, Modification modification) {

        Preconditions.checkNotNull(symbol);

        modificationMap.put(symbol, modification);
    }

    public void parse(File file, IdentParserCallback callback) {

        parse(file, "\t", callback);
    }

    public void parse(File file, String delimiter, IdentParserCallback callback) {

        try {
            // load the driver into memory
            Class.forName("org.relique.jdbc.csv.CsvDriver");

            Properties props = new Properties();
            props.put("fileExtension", ".txt");
            // create a connection. The first command line parameter is assumed to
            //  be the directory in which the .csv files are held
            Connection conn = DriverManager.getConnection("jdbc:relique:csv:" + file.getParent() + "?separator=" + URLEncoder.encode(delimiter, "UTF-8"), props);

            // create a Statement object to execute the query with
            Statement stmt = conn.createStatement();

            // Select the ID and NAME columns from sample.csv
//            ResultSet results = stmt.executeQuery("SELECT 'Raw file', 'Scan number', 'Scan index', 'Precursor', 'Sequence', 'Modifications', 'Modified sequence', 'Proteins', 'Charge' ,'Fragmentation', 'Mass analyzer', 'm/z', 'Mass', 'Mass Error [ppm]', 'Simple Mass Error [ppm]', 'Retention time', 'Score', 'Delta score' FROM " + FilenameUtils.removeExtension(file.getName()));
            ResultSet results = stmt.executeQuery("SELECT * FROM " + FilenameUtils.removeExtension(file.getName()));

            while (results.next()) {

                int charge = parseInteger(results, "Charge");
                int scanNumber = parseInteger(results, "Scan number");

                SpectrumIdentifier identifier = new SpectrumIdentifier();
                identifier.setAssumedCharge(charge);
                identifier.setIndex(parseInteger(results, "Scan index"));
                identifier.addScanNumber(scanNumber);
                identifier.setPrecursorNeutralMass(parseDouble(results, "Mass"));
                identifier.setSpectrum(results.getString("Raw file") + "." + scanNumber + "." + scanNumber + "." + charge);
                identifier.addRetentionTime(parseDouble(results, "Retention time"), TimeUnit.MINUTE);

                Peptide peptide = makePeptide(results);

                SearchResult searchResult = new SearchResult();
                searchResult.setRank(0);
                searchResult.setPeptide(peptide);
//                searchResult.setMassDiff(parseDouble(results, "Mass Error [ppm]"));
                searchResult.setNumMissedCleavages(parseInteger(results, "Missed cleavages"));
                searchResult.setTotalNumIons(parseInteger(results, "Number of Matches"));
                searchResult.addScore("score", parseDouble(results, "Score"));
                searchResult.addScore("delta-score", parseDouble(results, "Delta score"));

                for(String protein : results.getString("Proteins").split(";")) {

                    callback.peptideProteinRead(peptide, protein);
                }

                callback.resultRead(identifier, searchResult);
            }

            // clean up
            results.close();
            stmt.close();
            conn.close();
        } catch (ClassNotFoundException e) {
            throw new IllegalStateException(e);
        } catch (SQLException e) {
            throw new IllegalStateException(e);
        } catch (UnsupportedEncodingException e) {
            throw new IllegalStateException(e);
        }

    }

    Peptide makePeptide(ResultSet results) throws SQLException {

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

    private double parseDouble(ResultSet results, String columnLabel) throws SQLException {

        return Double.parseDouble(results.getString(columnLabel));
    }

    private int parseInteger(ResultSet results, String columnLabel) throws SQLException {

        return Integer.parseInt(results.getString(columnLabel));
    }
}
