package org.expasy.mzjava.proteomics.io.ms.ident;

import com.google.common.base.Optional;
import org.expasy.mzjava.core.mol.NumericMass;
import org.expasy.mzjava.core.ms.spectrum.ScanNumberList;
import org.expasy.mzjava.core.ms.spectrum.TimeUnit;
import org.expasy.mzjava.proteomics.mol.modification.ModAttachment;
import org.expasy.mzjava.proteomics.mol.modification.Modification;
import org.expasy.mzjava.proteomics.ms.ident.ModificationMatch;
import org.expasy.mzjava.proteomics.ms.ident.PeptideMatch;
import org.expasy.mzjava.proteomics.ms.ident.PeptideProteinMatch;
import org.expasy.mzjava.proteomics.ms.ident.SpectrumIdentifier;
import org.junit.Assert;
import org.junit.Test;
import org.mockito.Mockito;

import java.io.File;
import java.io.FileInputStream;
import java.io.InputStream;
import java.util.ArrayList;
import java.util.List;
import java.util.regex.Pattern;

import static org.mockito.Mockito.mock;

/**
 * @author Thibault Robin
 * @version 1.0
 */
public class BiomlPsmReaderTest {
    private final static String DECOY_TAG = "###REV###";

    @Test
    public void testParse1() throws Exception {
        InputStream inputStream = new FileInputStream(new File(getClass().getResource("bioml.xml").getFile()));

        PSMReaderCallback callback = mock(PSMReaderCallback.class);

        BiomlPsmReader reader = new BiomlPsmReader(DECOY_TAG);
        reader.parse(inputStream, callback);

        ScanNumberList scanNumbers = new ScanNumberList();
        scanNumbers.add(8492);
        scanNumbers.add(8492);

        SpectrumIdentifier identifier = new SpectrumIdentifier("00524_A01_P003819_B0A_A00_R2.8492.8492.3");
        identifier.addRetentionTime(2486.1217, TimeUnit.SECOND);
        identifier.addScanNumbers(scanNumbers);
        identifier.setAssumedCharge(3);
        identifier.setSpectrumFile("00524_A01_P003819_B0A_A00_R2.raw");
        identifier.setPrecursorNeutralMass(1837.9654);

        PeptideMatch peptideMatch = new PeptideMatch("HGVQELEIELQSQLSK");
        peptideMatch.setRank(Optional.of(1));
        peptideMatch.setNumMissedCleavages(Optional.of(0));
        peptideMatch.addScore("hyperscore", 38.8);
        peptideMatch.addScore("nextscore", 16.4);
        peptideMatch.addScore("deltascore", -0.0016);
        peptideMatch.addScore("evalue", 6.6e-08);

        Mockito.verify(callback).resultRead(identifier, peptideMatch);

        PeptideProteinMatch proteinMatch = new PeptideProteinMatch(
                "mz|P35527|OS=Homo sapiens GN=uc002hxe.4 CR=17 ST=39722094 EN=39728244",
                Optional.of("../NCI-60/CCRF-CEM_Database_Peptides.fasta"),
                Optional.<String>absent(),
                Optional.<String>absent(),
                0,
                15,
                PeptideProteinMatch.HitType.TARGET
        );

        Assert.assertEquals(reader.getProteinMatches().get(0), proteinMatch);
        Assert.assertEquals(reader.getProteinMatches().get(0).getHitType(), proteinMatch.getHitType());
    }

    @Test
    public void testParse2() throws Exception {
        InputStream inputStream = new FileInputStream(new File(getClass().getResource("bioml.xml").getFile()));

        PSMReaderCallback callback = mock(PSMReaderCallback.class);

        BiomlPsmReader reader = new BiomlPsmReader(DECOY_TAG);
        reader.parse(inputStream, callback);

        ScanNumberList scanNumbers = new ScanNumberList();
        scanNumbers.add(2314);
        scanNumbers.add(2314);

        SpectrumIdentifier identifier = new SpectrumIdentifier("00524_A01_P003819_B0A_A00_R2.2314.2314.3");
        identifier.addRetentionTime(812.4655, TimeUnit.SECOND);
        identifier.addScanNumbers(scanNumbers);
        identifier.setAssumedCharge(3);
        identifier.setSpectrumFile("00524_A01_P003819_B0A_A00_R2.raw");
        identifier.setPrecursorNeutralMass(1791.7277);

        PeptideMatch peptideMatch = new PeptideMatch("GGSGGSYGGGGSGGGYGGGSGSR");
        peptideMatch.setRank(Optional.of(1));
        peptideMatch.setNumMissedCleavages(Optional.of(0));
        peptideMatch.addScore("hyperscore", 35.6);
        peptideMatch.addScore("nextscore", 20.3);
        peptideMatch.addScore("deltascore", -0.0030);
        peptideMatch.addScore("evalue", 1.4e-06);

        Mockito.verify(callback).resultRead(identifier, peptideMatch);

        PeptideProteinMatch proteinMatch = new PeptideProteinMatch(
                "mz|P35527|OS=Homo sapiens GN=uc002hxe.4 CR=17 ST=39722094 EN=39728244",
                Optional.of("../NCI-60/CCRF-CEM_Database_Peptides.fasta"),
                Optional.<String>absent(),
                Optional.<String>absent(),
                0,
                22,
                PeptideProteinMatch.HitType.TARGET
        );

        Assert.assertEquals(reader.getProteinMatches().get(1), proteinMatch);
        Assert.assertEquals(reader.getProteinMatches().get(1).getHitType(), proteinMatch.getHitType());
    }

    @Test
    public void testParse3() throws Exception {
        InputStream inputStream = new FileInputStream(new File(getClass().getResource("bioml.xml").getFile()));

        PSMReaderCallback callback = mock(PSMReaderCallback.class);

        BiomlPsmReader reader = new BiomlPsmReader(DECOY_TAG);
        reader.parse(inputStream, callback);

        ScanNumberList scanNumbers = new ScanNumberList();
        scanNumbers.add(11880);
        scanNumbers.add(11880);

        SpectrumIdentifier identifier = new SpectrumIdentifier("00524_A01_P003819_B0A_A00_R2.11880.11880.4");
        identifier.addRetentionTime(3459.067, TimeUnit.SECOND);
        identifier.addScanNumbers(scanNumbers);
        identifier.setAssumedCharge(4);
        identifier.setSpectrumFile("00524_A01_P003819_B0A_A00_R2.raw");
        identifier.setPrecursorNeutralMass(2240.1366);

        Modification modification3 = new Modification("15.99492", new NumericMass(15.99492));

        PeptideMatch peptideMatch = new PeptideMatch("ADLEMQIESLTEELAYLKK");
        peptideMatch.setRank(Optional.of(1));
        peptideMatch.setNumMissedCleavages(Optional.of(0));
        peptideMatch.addScore("hyperscore", 38.9);
        peptideMatch.addScore("nextscore", 16.0);
        peptideMatch.addScore("deltascore", -0.0029);
        peptideMatch.addScore("evalue", 1.3e-08);
        peptideMatch.addModificationMatch(4, new ModificationMatch(modification3, peptideMatch.getSymbol(4), 4, ModAttachment.SIDE_CHAIN));

        Mockito.verify(callback).resultRead(identifier, peptideMatch);

        PeptideProteinMatch proteinMatch = new PeptideProteinMatch(
                "###REV###mz|NP_000412|OS=Homo sapiens GN=uc002hvi.3 CR=17 ST=38974369 EN=38978837",
                Optional.of("../NCI-60/CCRF-CEM_Database_Pddeptides.fasta"),
                Optional.<String>absent(),
                Optional.<String>absent(),
                0,
                18,
                PeptideProteinMatch.HitType.DECOY
        );

        Assert.assertEquals(reader.getProteinMatches().get(2), proteinMatch);
        Assert.assertEquals(reader.getProteinMatches().get(2).getHitType(), proteinMatch.getHitType());
    }

    @Test
    public void testParse4() throws Exception {
        InputStream inputStream = new FileInputStream(new File(getClass().getResource("bioml.xml").getFile()));

        PSMReaderCallback callback = mock(PSMReaderCallback.class);

        BiomlPsmReader reader = new BiomlPsmReader(DECOY_TAG);
        reader.parse(inputStream, callback);

        ScanNumberList scanNumbers = new ScanNumberList();
        scanNumbers.add(1737);
        scanNumbers.add(1737);

        SpectrumIdentifier identifier = new SpectrumIdentifier("00524_A01_P003819_B0A_A00_R2.1737.1737.3");
        identifier.addRetentionTime(632.114, TimeUnit.SECOND);
        identifier.addScanNumbers(scanNumbers);
        identifier.setAssumedCharge(3);
        identifier.setSpectrumFile("00524_A01_P003819_B0A_A00_R2.raw");
        identifier.setPrecursorNeutralMass(1947.9016);

        PeptideMatch peptideMatch = new PeptideMatch("QSLGHGQHGSGSGQSPSPSR");
        peptideMatch.setRank(Optional.of(1));
        peptideMatch.setNumMissedCleavages(Optional.of(0));
        peptideMatch.addScore("hyperscore", 50.1);
        peptideMatch.addScore("nextscore", 14.9);
        peptideMatch.addScore("deltascore", -0.0048);
        peptideMatch.addScore("evalue", 3.1e-09);

        Mockito.verify(callback).resultRead(identifier, peptideMatch);

        PeptideProteinMatch proteinMatch = new PeptideProteinMatch(
                "mz|Q86YZ3|OS=Homo sapiens GN=uc001ezt.2 CR=1 ST=152184552 EN=152195729",
                Optional.of("../NCI-60/CCRF-CEM_Database_Peptides.fasta"),
                Optional.<String>absent(),
                Optional.<String>absent(),
                0,
                19,
                PeptideProteinMatch.HitType.TARGET
        );

        Assert.assertEquals(reader.getProteinMatches().get(3), proteinMatch);
        Assert.assertEquals(reader.getProteinMatches().get(3).getHitType(), proteinMatch.getHitType());
    }

    @Test
    public void testParse5() throws Exception {
        InputStream inputStream = new FileInputStream(new File(getClass().getResource("bioml.xml").getFile()));

        PSMReaderCallback callback = mock(PSMReaderCallback.class);

        BiomlPsmReader reader = new BiomlPsmReader(DECOY_TAG);
        reader.parse(inputStream, callback);

        ScanNumberList scanNumbers = new ScanNumberList();
        scanNumbers.add(3085);
        scanNumbers.add(3085);

        SpectrumIdentifier identifier = new SpectrumIdentifier("00524_A01_P003819_B0A_A00_R2.3085.3085.3");
        identifier.addRetentionTime(1032.1499, TimeUnit.SECOND);
        identifier.addScanNumbers(scanNumbers);
        identifier.setAssumedCharge(3);
        identifier.setSpectrumFile("00524_A01_P003819_B0A_A00_R2.raw");
        identifier.setPrecursorNeutralMass(2383.9518);

        PeptideMatch peptideMatch = new PeptideMatch("GGGGGGYGSGGSSYGSGGGSYGSGGGGGGGR");
        peptideMatch.setRank(Optional.of(1));
        peptideMatch.setNumMissedCleavages(Optional.of(0));
        peptideMatch.addScore("hyperscore", 64.3);
        peptideMatch.addScore("nextscore", 20.8);
        peptideMatch.addScore("deltascore", -0.0040);
        peptideMatch.addScore("evalue", 9.1e-14);

        Mockito.verify(callback).resultRead(identifier, peptideMatch);

        PeptideProteinMatch proteinMatch1 = new PeptideProteinMatch(
                "mz|P04264|OS=Homo sapiens GN=uc001sau.1 CR=12 ST=53068520 EN=53074132",
                Optional.of("../NCI-60/CCRF-CEM_Database_Peptides.fasta"),
                Optional.<String>absent(),
                Optional.<String>absent(),
                0,
                30,
                PeptideProteinMatch.HitType.TARGET
        );
        PeptideProteinMatch proteinMatch2= new PeptideProteinMatch(
                "mz|P04264|OS=Homo sapiens GN=uc001sav.1 CR=12 ST=53068520 EN=53074132",
                Optional.of("../NCI-60/CCRF-CEM_Database_Peptides.fasta"),
                Optional.<String>absent(),
                Optional.<String>absent(),
                0,
                30,
                PeptideProteinMatch.HitType.TARGET
        );

        Assert.assertEquals(reader.getProteinMatches().get(4), proteinMatch1);
        Assert.assertEquals(reader.getProteinMatches().get(4).getHitType(), proteinMatch1.getHitType());
        Assert.assertEquals(reader.getProteinMatches().get(5), proteinMatch2);
        Assert.assertEquals(reader.getProteinMatches().get(5).getHitType(), proteinMatch2.getHitType());
    }


    @Test
    public void testParse6() throws Exception {
        InputStream inputStream = new FileInputStream(new File(getClass().getResource("bioml2.xml").getFile()));

        final List<PeptideMatch> peptideMatches = new ArrayList<>();
        final List<SpectrumIdentifier> identifiers = new ArrayList<>(); ;

        PSMReaderCallback callback = new PSMReaderCallback() {
            @Override
            public void resultRead(SpectrumIdentifier id, PeptideMatch pm) {
                peptideMatches.add(pm);
                identifiers.add(id);
            }
        };

        BiomlPsmReader reader = new BiomlPsmReader("decoy_");
        reader.parse(inputStream, callback);

        ScanNumberList scanNumbers = new ScanNumberList();
        scanNumbers.add(7490);
        scanNumbers.add(7490);

        SpectrumIdentifier identifier = new SpectrumIdentifier("20161103_06_Y1.7490.7490.2");
        identifier.addRetentionTime(2342.714106, TimeUnit.SECOND);
        identifier.addScanNumbers(scanNumbers);
        identifier.setAssumedCharge(2);
        identifier.setSpectrumFile("20161103_06_Y1.raw");
        identifier.setPrecursorNeutralMass(1379.6818);

        Assert.assertEquals(identifier, identifiers.get(0));

        PeptideMatch peptideMatch = new PeptideMatch("INDPTLDISLAK");
        peptideMatch.setRank(Optional.of(1));
        peptideMatch.setNumMissedCleavages(Optional.of(0));
        peptideMatch.addScore("hyperscore", 32.4);
        peptideMatch.addScore("nextscore", 23.4);
        peptideMatch.addScore("deltascore", -0.0040);
        peptideMatch.addScore("evalue", 2.5e-03);
        peptideMatch.addModificationMatch(4, 79.96633);

        Assert.assertEquals(peptideMatch, peptideMatches.get(0));

        PeptideProteinMatch proteinMatch1 = new PeptideProteinMatch(
                "decoy_13",
                Optional.of("/home/mullerm/data/NCCR/20150129_SwissProt_Scere_decoy.fasta"),
                Optional.of("K"),
                Optional.of("I"),
                32,
                43,
                PeptideProteinMatch.HitType.DECOY
        );

        Assert.assertEquals(reader.getProteinMatches().get(0), proteinMatch1);
        Assert.assertEquals(reader.getProteinMatches().get(0).getHitType(), proteinMatch1.getHitType());

        Pattern p = Pattern.compile("decoy_");

        Assert.assertTrue(peptideMatches.get(0).containsOnlyProteinMatch(p));
    }

    @Test
    public void testParse7() throws Exception {
        InputStream inputStream = new FileInputStream(new File(getClass().getResource("bioml.xml").getFile()));

        final List<PeptideMatch> peptideMatches = new ArrayList<>();
        final List<SpectrumIdentifier> identifiers = new ArrayList<>(); ;

        PSMReaderCallback callback = new PSMReaderCallback() {
            @Override
            public void resultRead(SpectrumIdentifier id, PeptideMatch pm) {
                peptideMatches.add(pm);
                identifiers.add(id);
            }
        };

        BiomlPsmReader reader = new BiomlPsmReader("decoy_");
        reader.parse(inputStream, callback);

        Assert.assertEquals(5,peptideMatches.size());
        Assert.assertEquals(1, peptideMatches.get(0).getProteinMatches().size());
        Assert.assertEquals(1, peptideMatches.get(1).getProteinMatches().size());
        Assert.assertEquals(1,peptideMatches.get(2).getProteinMatches().size());
        Assert.assertEquals(1,peptideMatches.get(3).getProteinMatches().size());
        Assert.assertEquals(2,peptideMatches.get(4).getProteinMatches().size());
    }
}
