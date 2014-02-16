package org.expasy.jpl.io.ms.ident.pepxml;

import org.expasy.jpl.core.mol.AminoAcid;
import org.expasy.jpl.io.ms.ident.pepxml.v117.EngineType;
import org.expasy.jpl.io.ms.ident.pepxml.v117.MsmsPipelineAnalysis;
import org.junit.Test;

import javax.xml.bind.JAXBContext;
import javax.xml.bind.Marshaller;
import java.io.ByteArrayOutputStream;
import java.io.File;

/**
 * @author fnikitin
 * Date: 2/12/14
 */
public class PepXmlMetadataTest {

    @Test
    public void test() throws Exception {

        PepXmlMetadata metadata = new PepXmlMetadata.Builder()
            .pepXmlFile(new File("C:\\Users\\Markus\\data\\IMSB_Phospho_OsmoticShock\\results\\Tandem\\chludwig_B1103_063.pep.xml"))
            .msmsRunSummary(new File("C:\\Users\\Markus\\data\\IMSB_Phospho_OsmoticShock\\results\\Tandem\\chludwig_B1103_063.tandem.mgf"))
                .sampleEnzyme("trypsin").specificity("C", "KR").noCut("P")
                .searchSummary(EngineType.X_TANDEM)
                    .enzymaticSearchConstraint("trypsin", 1, 2)
                    .aminoAcidModification(AminoAcid.C, "57.02", 160.0312f)
                    .aminoAcidModification(AminoAcid.C, "-17.0265", 143.0047f).variable().symbol("^")
                .parameter("output, maximum valid expectation value", "0.1")
                .parameter("output, sequences", "yes")
            .build();

        ByteArrayOutputStream bos = new ByteArrayOutputStream();

        JAXBContext jc = JAXBContext.newInstance(MsmsPipelineAnalysis.class.getPackage().getName());

        Marshaller marshaller = jc.createMarshaller();
        marshaller.setProperty(Marshaller.JAXB_FORMATTED_OUTPUT, true);
        marshaller.setProperty(Marshaller.JAXB_ENCODING, "UTF-8");

        MsmsPipelineAnalysis mpa = metadata.getPipelineAnalysis();

        mpa.getMsmsRunSummary().addAll(metadata.getMsmsRunSummaryMap().values());

        marshaller.marshal(mpa, bos);

        System.out.println(bos);      //sout
    }
}
