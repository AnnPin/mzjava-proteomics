package org.expasy.jpl.io.ms.ident;

import org.expasy.jpl.core.mol.AminoAcid;
import org.expasy.jpl.core.ms.ident.ModificationMatch;
import org.expasy.jpl.core.ms.ident.PeptideMatch;
import org.expasy.jpl.core.ms.spectrum.MsnSpectrum;
import org.expasy.jpl.core.ms.spectrum.Peak;
import org.expasy.jpl.io.ms.ident.pepxml.PepXmlMetadata;
import org.expasy.jpl.io.ms.ident.pepxml.v117.EngineType;
import org.expasy.jpl.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis;
import org.junit.Assert;
import org.junit.Test;
import org.xml.sax.InputSource;
import org.xml.sax.SAXException;
import org.xml.sax.XMLReader;
import org.xml.sax.helpers.XMLReaderFactory;

import javax.xml.bind.JAXBContext;
import javax.xml.bind.JAXBException;
import javax.xml.bind.Unmarshaller;
import javax.xml.transform.sax.SAXSource;
import java.io.*;
import java.math.BigInteger;
import java.util.List;

/**
 * @author fnikitin
 * Date: 1/12/14
 */
public class PepXmlWriterTest {

    @Test
    public void test() throws Exception {

        ByteArrayOutputStream bos = new ByteArrayOutputStream();

        PepXmlWriter writer = new PepXmlWriter(bos, newPepXmlMetadata());

        // spectrum query 1
        MsnSpectrum spectrum = new MsnSpectrum();

        spectrum.setSpectrumIndex(1);
        spectrum.addScanNumber(1729);
        spectrum.setSpectrumSource(new File("/tmp/chludwig_B1103_063.mgf").toURI());
        spectrum.setPrecursor(new Peak(2345.9457, 1, 2));

        PeptideMatch pm = new PeptideMatch("ATLEEAEGESGVEDDAATGSSNK");

        pm.setRank(1);
        pm.addProteinAC("YLR196W");
        pm.setNumMatchedIons(33);
        pm.setTotalNumIons(44);
        pm.setNumMissedCleavages(0);
        pm.setRejected(false);
        pm.setMassDiff(0.008);
        pm.addModificationMatch(9, new ModificationMatch(79.966));

        pm.addScore("hyperscore" , 123.4);
        pm.addScore("nextscore" , 72);
        pm.addScore("bscore" , 9.7);
        pm.addScore("yscore" , 11.1);
        pm.addScore("cscore" , 0);
        pm.addScore("zscore" , 0);
        pm.addScore("ascore" , 0);
        pm.addScore("xscore" , 0);
        pm.addScore("expect" , 7.4e-012);

        writer.add(spectrum, pm);

        // spectrum query 2
        spectrum = new MsnSpectrum();

        spectrum.setSpectrumIndex(2);
        spectrum.addScanNumber(966);
        spectrum.setSpectrumSource(new File("/tmp/chludwig_B1103_063.mgf").toURI());
        spectrum.setPrecursor(new Peak(2507.0729, 1, 2));

        pm = new PeptideMatch("AAEAGETGAATSATEGDNNNNTAAGDK");

        pm.setRank(1);
        pm.addProteinAC("YDL084W");
        pm.setNumMatchedIons(37);
        pm.setTotalNumIons(52);
        pm.setNumMissedCleavages(0);
        pm.setRejected(false);
        pm.setMassDiff(0.008);

        pm.addScore("hyperscore" , 145.7);
        pm.addScore("nextscore" , 44.9);
        pm.addScore("bscore" , 11.4);
        pm.addScore("yscore" , 12.2);
        pm.addScore("cscore" , 0);
        pm.addScore("zscore" , 0);
        pm.addScore("ascore" , 0);
        pm.addScore("xscore" , 0);
        pm.addScore("expect" , 2.4e-011);

        writer.add(spectrum, pm);

        writer.write();

        System.out.println(bos.toString());      //sout
    }

    @Test
    public void testToAminoacidModification() {

        ModificationMatch mm = new ModificationMatch(57.022);

        MsmsPipelineAnalysis.MsmsRunSummary.SearchSummary.AminoacidModification modifs =
                PepXmlWriter.toAminoacidModification(AminoAcid.C, mm);

        Assert.assertEquals(160.031, modifs.getMass(), 0.01);
    }

    @Test
    public void testToModAaMass() {

        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass modAaMass = PepXmlWriter.toModAaMass(166.998f, 9);

        Assert.assertEquals(BigInteger.valueOf(10), modAaMass.getPosition());
    }

    @Test
    public void testToSpectrumQuery() {

        MsnSpectrum spectrum = new MsnSpectrum();

        spectrum.setSpectrumIndex(1);
        spectrum.addScanNumber(1729);
        spectrum.setSpectrumSource(new File("chludwig_B1103_063.mgf").toURI());
        spectrum.setPrecursor(new Peak(2345.9457, 1, 1));

        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery spectrumQuery =
                PepXmlWriter.toSpectrumQuery(spectrum);

        Assert.assertEquals("chludwig_B1103_063.1729.1729.1", spectrumQuery.getSpectrum());
        Assert.assertEquals(1729, spectrumQuery.getStartScan());
        Assert.assertEquals(1729, spectrumQuery.getEndScan());
        Assert.assertEquals(2345.9457, spectrumQuery.getPrecursorNeutralMass(), 0.01);
        Assert.assertEquals(BigInteger.ONE, spectrumQuery.getAssumedCharge());
        Assert.assertEquals(1, spectrumQuery.getIndex());
    }

    @Test (expected = IllegalStateException.class)
    public void testToSpectrumQueryNoScanNumber() {

        MsnSpectrum spectrum = new MsnSpectrum();

        spectrum.setSpectrumIndex(1);
        spectrum.setSpectrumSource(new File("chludwig_B1103_063.mgf").toURI());
        spectrum.setPrecursor(new Peak(2345.9457, 1, 1));

        PepXmlWriter.toSpectrumQuery(spectrum);
    }

    @Test
    public void testToSearchHit() {

        PeptideMatch pm = new PeptideMatch("ATLEEAEGESGVEDDAATGSSNK");

        pm.setRank(1);
        pm.addProteinAC("YLR196W");
        pm.setNumMatchedIons(33);
        pm.setTotalNumIons(44);
        pm.setNumMissedCleavages(0);
        pm.setRejected(false);
        pm.setMassDiff(0.008);
        pm.addModificationMatch(9, new ModificationMatch(79.966));

        pm.addScore("hyperscore" , 145.7);
        pm.addScore("nextscore" , 44.9);
        pm.addScore("bscore" , 11.4);
        pm.addScore("yscore" , 12.2);
        pm.addScore("cscore" , 0);
        pm.addScore("zscore" , 0);
        pm.addScore("ascore" , 0);
        pm.addScore("xscore" , 0);
        pm.addScore("expect" , 2.4e-011);

        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit searchHit = PepXmlWriter.toSearchHit(pm);

        Assert.assertEquals(1, searchHit.getHitRank());
        Assert.assertEquals("YLR196W", searchHit.getProtein());
        Assert.assertEquals(BigInteger.valueOf(33), searchHit.getNumMatchedIons());
        Assert.assertEquals(BigInteger.valueOf(44), searchHit.getTotNumIons());
        Assert.assertEquals(1, searchHit.getNumTotProteins());
        Assert.assertEquals(BigInteger.ZERO, searchHit.getNumMissedCleavages());
        Assert.assertEquals(BigInteger.ZERO, searchHit.getIsRejected());
        Assert.assertEquals("0.008", searchHit.getMassdiff());
        Assert.assertEquals(9, searchHit.getSearchScore().size());

        MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo modInfo = searchHit.getModificationInfo();
        List<MsmsPipelineAnalysis.MsmsRunSummary.SpectrumQuery.SearchResult.SearchHit.ModificationInfo.ModAminoacidMass> modAminoacidMassList = modInfo.getModAminoacidMass();

        Assert.assertEquals(1, modInfo.getModAminoacidMass().size());
        Assert.assertNull(modInfo.getModNtermMass());
        Assert.assertNull(modInfo.getModCtermMass());
    }

    private MsmsPipelineAnalysis readPepxml(String filename) throws FileNotFoundException, SAXException, JAXBException {

        InputStream fis = new FileInputStream(new File(filename));

        Class<MsmsPipelineAnalysis> docClass = MsmsPipelineAnalysis.class;

        String packageName = docClass.getPackage().getName();
        XMLReader reader = XMLReaderFactory.createXMLReader();
        reader.setFeature("http://apache.org/xml/features/allow-java-encodings", true);
        NamespaceFilterXMLReader filter = new NamespaceFilterXMLReader("http://regis-web.systemsbiology.net/pepXML");
        filter.setParent(reader);

        InputSource is = new InputSource(fis);
        SAXSource ss = new SAXSource(filter, is);

        JAXBContext jc = JAXBContext.newInstance(packageName);
        Unmarshaller u = jc.createUnmarshaller();

        return (MsmsPipelineAnalysis) u.unmarshal(ss);
    }

    private static PepXmlMetadata newPepXmlMetadata() {

        return new PepXmlMetadata.Builder()
                .pepXmlFile(new File("/tmp/chludwig_B1103_063.pep.xml"))
                .msmsRunSummary(new File("/tmp/chludwig_B1103_063.mgf"))
                .sampleEnzyme("trypsin").specificity("C", "KR").noCut("P")
                .searchSummary(EngineType.X_TANDEM)
                .enzymaticSearchConstraint("trypsin", 1, 2)
                .aminoAcidModification(AminoAcid.C, "57.02", 160.0312f)
                .aminoAcidModification(AminoAcid.C, "-17.0265", 143.0047f).variable().symbol("^")
                .parameter("output, maximum valid expectation value", "0.1")
                .parameter("output, sequences", "yes")
                .build();
    }
}
