package org.expasy.jpl.io.ms.ident;


import com.google.common.base.Optional;
import org.apache.commons.io.FilenameUtils;
import org.expasy.jpl.core.ms.ident.PeptideMatch;
import org.expasy.jpl.core.ms.ident.SpectrumIdentifier;

import java.io.File;
import java.io.InputStream;
import java.io.UnsupportedEncodingException;
import java.net.URLEncoder;
import java.sql.*;
import java.util.Collection;
import java.util.Properties;

/**
 * @author fnikitin
 * Date: 4/9/13
 */
public abstract class AbstractPsmCsvReader implements PsmReader {

    private int lineNumber;

    @Override
    public void parse(File file, IdentParserCallback callback) {

        parse(file, "\t", callback);
    }

    @Override
    public void parse(InputStream inputStream, IdentParserCallback callback) {

        throw new UnsupportedOperationException("Can only parse csv from files");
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
            ResultSet results = stmt.executeQuery("SELECT * FROM " + FilenameUtils.removeExtension(file.getName()));

            lineNumber = 0;

            while (results.next()) {

                Optional<PeptideMatch> peptideMatch = makePeptideMatch(results);

                if (peptideMatch.isPresent()) {

                    setValues(peptideMatch.get(), results);

                    for (String accessionNumber : getAccessionNumbers(results)) {

                        callback.peptideProteinRead(peptideMatch.get().toPeptide(), accessionNumber);
                    }

                    callback.resultRead(getSpectrumId(results), peptideMatch.get());
                }

                lineNumber++;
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

    public int getLineNumber() {

        return lineNumber;
    }

    protected abstract SpectrumIdentifier getSpectrumId(ResultSet results) throws SQLException;
    protected abstract Collection<String> getAccessionNumbers(ResultSet results) throws SQLException;
    protected abstract Optional<PeptideMatch> makePeptideMatch(ResultSet results) throws SQLException;
    protected abstract void setValues(PeptideMatch peptideMatch, ResultSet results) throws SQLException;
}
