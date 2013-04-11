package org.expasy.jpl.io.ms.ident;


import org.apache.commons.io.FilenameUtils;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;
import org.expasy.jpl.core.ms.ident.SearchResult;
import org.expasy.jpl.core.ms.ident.SpectrumIdentifier;

import java.io.File;
import java.io.UnsupportedEncodingException;
import java.net.URLEncoder;
import java.sql.*;
import java.util.Collection;
import java.util.Properties;

/**
 * @author fnikitin
 * Date: 4/9/13
 */
public abstract class AbstractPsmCsvReader {

    public void parse(File file, IdentParserCallback callback) {

        parse(file, "\t", callback);
    }

    public void parse(File file, String delimiter, IdentParserCallback callback) {

        try {
            // load the driver into memory
            Class.forName("org.relique.jdbc.csv.CsvDriver");

            Properties props = new Properties();
            props.put("fileExtension", "." + FilenameUtils.getExtension(file.getName()));
            // create a connection. The first command line parameter is assumed to
            //  be the directory in which the .csv files are held
            Connection conn = DriverManager.getConnection("jdbc:relique:csv:" + file.getParent() + "?separator=" + URLEncoder.encode(delimiter, "UTF-8"), props);

            // create a Statement object to execute the query with
            Statement stmt = conn.createStatement();

            // Select the ID and NAME columns from sample.csv
//            ResultSet results = stmt.executeQuery("SELECT 'Raw file', 'Scan number', 'Scan index', 'Precursor', 'Sequence', 'Modifications', 'Modified sequence', 'Proteins', 'Charge' ,'Fragmentation', 'Mass analyzer', 'm/z', 'Mass', 'Mass Error [ppm]', 'Simple Mass Error [ppm]', 'Retention time', 'Score', 'Delta score' FROM " + FilenameUtils.removeExtension(file.getName()));
            ResultSet results = stmt.executeQuery("SELECT * FROM " + FilenameUtils.removeExtension(file.getName()));

            while (results.next()) {

                Peptide peptide = makePeptide(results);

                SearchResult searchResult = makeSearchResults(results);
                searchResult.setPeptide(peptide);

                for (String accessionNumber : getAccessionNumbers(results)) {

                    callback.peptideProteinRead(peptide, accessionNumber);
                }

                callback.resultRead(getSpectrumId(results), searchResult);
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

    protected abstract SpectrumIdentifier getSpectrumId(ResultSet results) throws SQLException;
    protected abstract Collection<String> getAccessionNumbers(ResultSet results) throws SQLException;
    protected abstract Peptide makePeptide(ResultSet results) throws SQLException;
    protected abstract SearchResult makeSearchResults(ResultSet results) throws SQLException;
}
