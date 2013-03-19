package org.expasy.jpl.io.ms.writer;

import org.junit.Assert;
import org.expasy.jpl.core.mol.NumericMass;
import org.expasy.jpl.core.mol.modif.ModificationFactory;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;
import org.expasy.jpl.core.ms.spectrum.*;
import org.expasy.jpl.core.ms.spectrum.annot.FragmentAnnotation;
import org.expasy.jpl.core.ms.spectrum.annot.LibraryPeakAnnotation;
import org.junit.Test;

import java.io.StringWriter;
import java.io.Writer;
import java.text.ParseException;
import java.util.ArrayList;
import java.util.List;

/**
 * User: fnikitin
 * Date: 7/10/12
 * Time: 5:14 PM
 *
 * @author fnikitin
 * @author ohorlach
 */
public class SptxtWriterTest {

    public static List<PeptideSpectrum> setup(PeakList.Precision prec) throws ParseException {

        List<PeptideSpectrum> spectra = new ArrayList<PeptideSpectrum>();

        SpectrumMetaData metaData = new SpectrumMetaData();
        metaData.setSpectrumIndex(0);

        //Spectrum 0
        Peptide peptide = new Peptide("AAAAYIYEAVNK");
        PeptideSpectrum spectrum = new PeptideSpectrum(metaData, peptide, prec);
        spectrum.setPrecursor(new Peak(1283.674, 6955, 1));
        spectrum.addSorted(new double[]{396.26 + 0.02, 414.26 - 0.17, 543.3 + -0.02}, new double[]{277.0, 216.0, 248.0});
        spectrum.addAnnotation(0, makeAnnotation(/*-0.02,*/ IonType.y, 1, 4, 0, new NumericMass(-35), peptide));
        spectrum.addAnnotation(1, makeAnnotation(/*0.17,*/ IonType.y, 1, 4, 0, new NumericMass(-17), peptide));
        spectrum.addAnnotation(2, makeAnnotation(/*0.02,*/ IonType.y, 1, 5, 0, new NumericMass(-17), peptide));
        spectrum.addAnnotation(2, makeAnnotation(/*-0.98,*/ IonType.b, 1, 6, 0, new NumericMass(-17), peptide));
        spectrum.setMsLevel(2);

        spectra.add(spectrum);

        //Spectrum 1
        peptide = new Peptide("AFNPVCGTDGVTYDNECLLC");
        peptide.addModificationAt(5, ModificationFactory.valueOf(57.02146));
        peptide.addModificationAt(16, ModificationFactory.valueOf(57.02146));
        peptide.addModificationAt(19, ModificationFactory.valueOf(57.02146));

        spectrum = new PeptideSpectrum(metaData, peptide, prec);
        spectrum.setPrecursor(new Peak(1152.985, 6955, 2));
        spectrum.addSorted(new double[]{256.64 - 0.05}, new double[]{317.0});
        spectrum.addAnnotation(0, makeAnnotation(/*0.05,*/ IonType.b, 2, 5, 0, new NumericMass(-17), peptide));
        spectrum.setMsLevel(2);

        spectra.add(spectrum);

        return spectra;
    }

    private static LibraryPeakAnnotation makeAnnotation(IonType ionType, int charge, int residuaNumber, int isotopeCount, NumericMass neutralLoss, Peptide peptide) {

        LibraryPeakAnnotation annotation = new LibraryPeakAnnotation(ionType, charge, residuaNumber, isotopeCount, neutralLoss);
        annotation.setTheoreticalMz(peptide);

        return annotation;
    }

    @Test
    public void testWritingPeptideSpectrum() throws Exception {

        PeakList.Precision precision = PeakList.Precision.FLOAT;
        List<PeptideSpectrum> spectra = setup(precision);

        Writer sw = new StringWriter();

        SptxtWriter writer = new SptxtWriter(sw, precision);

        for (PeptideSpectrum spectrum : spectra) {

            writer.write(spectrum);
        }
        writer.close();

        String expectedString = "Name: AAAAYIYEAVNK/1\n" +
                "LibID: 1\n" +
                "MW: 1283.663\n" +
                "PrecursorMZ: 1283.663\n" +
                "FullName: AAAAYIYEAVNK/1\n" +
                "Comment: Mz_exact=1283.663 Mz_diff=0.011 Parent=1283.674 PrecursorIntensity=6955.000 TotalIonCurrent=741.000 Mods=0\n" +
                "NumPeaks: 3\n" +
                "396.280\t10000.000\ty4-35/-0.02\n" +
                "414.090\t7797.834\ty4-17/0.17\n" +
                "543.280\t8953.069\ty5-17/0.02,b6-17/1.02\n\n" +
                "Name: AFNPVCGTDGVTYDNECLLC/2\n" +
                "LibID: 2\n" +
                "MW: 2305.964\n" +
                "PrecursorMZ: 1152.982\n" +
                "FullName: AFNPVCGTDGVTYDNECLLC/2\n" +
                "Comment: Mz_exact=1152.982 Mz_diff=0.003 Parent=1152.985 PrecursorIntensity=6955.000 TotalIonCurrent=317.000 Mods=3/5,C,Carbamidomethyl/16,C,Carbamidomethyl/19,C,Carbamidomethyl\n" +
                "NumPeaks: 1\n" +
                "256.590\t10000.000\tb5-17^2/0.05\n\n";

        Assert.assertEquals(expectedString, sw.toString());
    }

    @Test
    public void testWritingAnnotLimit() throws Exception {

        PeakList.Precision precision = PeakList.Precision.FLOAT;
        List<PeptideSpectrum> spectra = setup(precision);

        Writer sw = new StringWriter();

        SptxtWriter writer = new SptxtWriter(sw, precision);
        writer.setMaxAnnotationToWrite(1);

        for (PeptideSpectrum spectrum : spectra) {

            writer.write(spectrum);
        }
        writer.close();

        String expectedString = "Name: AAAAYIYEAVNK/1\n" +
                "LibID: 1\n" +
                "MW: 1283.663\n" +
                "PrecursorMZ: 1283.663\n" +
                "FullName: AAAAYIYEAVNK/1\n" +
                "Comment: Mz_exact=1283.663 Mz_diff=0.011 Parent=1283.674 PrecursorIntensity=6955.000 TotalIonCurrent=741.000 Mods=0\n" +
                "NumPeaks: 3\n" +
                "396.280\t10000.000\ty4-35/-0.02\n" +
                "414.090\t7797.834\ty4-17/0.17\n" +
                "543.280\t8953.069\ty5-17/0.02\n\n" +
                "Name: AFNPVCGTDGVTYDNECLLC/2\n" +
                "LibID: 2\n" +
                "MW: 2305.964\n" +
                "PrecursorMZ: 1152.982\n" +
                "FullName: AFNPVCGTDGVTYDNECLLC/2\n" +
                "Comment: Mz_exact=1152.982 Mz_diff=0.003 Parent=1152.985 PrecursorIntensity=6955.000 TotalIonCurrent=317.000 Mods=3/5,C,Carbamidomethyl/16,C,Carbamidomethyl/19,C,Carbamidomethyl\n" +
                "NumPeaks: 1\n" +
                "256.590\t10000.000\tb5-17^2/0.05\n\n";
        Assert.assertEquals(expectedString, sw.toString());
    }

    @Test(expected = IllegalArgumentException.class)
    public void testChargeList() throws Exception {

        SpectrumMetaData metaData = new SpectrumMetaData();
        PeakList.Precision precision = PeakList.Precision.DOUBLE;
        PeptideSpectrum spectrum = new PeptideSpectrum(metaData, new Peptide("PEPTIDE"), precision);
        spectrum.setMsLevel(2);
        spectrum.getPrecursor().setValues(562.876, 132, 2, 3);

        Writer sw = new StringWriter();

        SptxtWriter writer = new SptxtWriter(sw, precision);
        writer.setMaxAnnotationToWrite(1);

        writer.write(spectrum);
        writer.close();
    }

    @Test
    public void testNegativeCharge() throws Exception {

        SpectrumMetaData metaData = new SpectrumMetaData();
        PeakList.Precision precision = PeakList.Precision.DOUBLE;
        PeptideSpectrum spectrum = new PeptideSpectrum(metaData, new Peptide("PEPTIDE"), precision);
        spectrum.setMsLevel(2);
        spectrum.getPrecursor().setValues(spectrum.getPeptide().calculateMz(IonType.p, -1) + .0123, 132, -1);

        Writer sw = new StringWriter();

        SptxtWriter writer = new SptxtWriter(sw, precision);
        writer.setMaxAnnotationToWrite(1);

        writer.write(spectrum);
        writer.close();

        final String expected = "Name: PEPTIDE/-1\n" +
                "LibID: 1\n" +
                "MW: 798.3526879533\n" +
                "PrecursorMZ: -798.3526879533\n" +
                "FullName: PEPTIDE/-1\n" +
                "Comment: Mz_exact=-798.3526879533 Mz_diff=0.0123000000 Parent=-798.3403879533 PrecursorIntensity=132.0000000000 TotalIonCurrent=0.0000000000 Mods=0\n" +
                "NumPeaks: 0\n" +
                "\n";
        Assert.assertEquals(expected, sw.toString());
    }

    @Test
    public void testWritingPeptideSpectrum2() throws Exception {

        Writer sw = new StringWriter();

        PeakList.Precision precision = PeakList.Precision.FLOAT;
        SptxtWriter writer = new SptxtWriter(sw, precision);

        SpectrumMetaData metaData = new SpectrumMetaData();
        metaData.setSpectrumIndex(0);

        //Spectrum 0
        Peptide peptide = new Peptide("AAAAYIYEAVNK");
        Spectrum<FragmentAnnotation, SpectrumMetaData> spectrum = new MsnSpectrum<SpectrumMetaData>(metaData, precision);
        spectrum.setPrecursor(new Peak(1283.674, 6955, 1));

        spectrum.addSorted(new double[]{396.26 + 0.02, 414.26 - 0.17, 543.3 - 0.02}, new double[]{277.0, 216.0, 248.0});
        spectrum.addAnnotation(0, makeAnnotation(/*-0.02,*/ IonType.y, 1, 4, 0, new NumericMass(-35), peptide));
        spectrum.addAnnotation(1, makeAnnotation(/*0.17,*/ IonType.y, 1, 4, 0, new NumericMass(-17), peptide));
        spectrum.addAnnotation(2, makeAnnotation(/*0.02,*/ IonType.y, 1, 5, 0, new NumericMass(-17), peptide));
        spectrum.addAnnotation(2, makeAnnotation(/*-0.98,*/ IonType.b, 1, 6, 0, new NumericMass(-17), peptide));
        spectrum.setMsLevel(2);

        writer.write(spectrum, spectrum.getMetaData(), peptide);

        //Spectrum 1
        peptide = new Peptide("AFNPVCGTDGVTYDNECLLC");
        peptide.addModificationAt(5, ModificationFactory.valueOf(57.02146));
        peptide.addModificationAt(16, ModificationFactory.valueOf(57.02146));
        peptide.addModificationAt(19, ModificationFactory.valueOf(57.02146));

        spectrum = new MsnSpectrum<SpectrumMetaData>(metaData, precision);
        spectrum.setPrecursor(new Peak(1152.985, 6955, 2));
        spectrum.addSorted(new double[]{256.64 - 0.05}, new double[]{317.0});
        spectrum.addAnnotation(0, makeAnnotation(/*0.05,*/ IonType.b, 2, 5, 0, new NumericMass(-17), peptide));
        spectrum.setMsLevel(2);

        writer.write(spectrum, spectrum.getMetaData(), peptide);

        writer.close();

        String expectedString = "Name: AAAAYIYEAVNK/1\n" +
                "LibID: 1\n" +
                "MW: 1283.663\n" +
                "PrecursorMZ: 1283.663\n" +
                "FullName: AAAAYIYEAVNK/1\n" +
                "Comment: Mz_exact=1283.663 Mz_diff=0.011 Parent=1283.674 PrecursorIntensity=6955.000 TotalIonCurrent=741.000 Mods=0\n" +
                "NumPeaks: 3\n" +
                "396.280\t10000.000\ty4-35/-0.02\n" +
                "414.090\t7797.834\ty4-17/0.17\n" +
                "543.280\t8953.069\ty5-17/0.02,b6-17/1.02\n\n" +
                "Name: AFNPVCGTDGVTYDNECLLC/2\n" +
                "LibID: 2\n" +
                "MW: 2305.964\n" +
                "PrecursorMZ: 1152.982\n" +
                "FullName: AFNPVCGTDGVTYDNECLLC/2\n" +
                "Comment: Mz_exact=1152.982 Mz_diff=0.003 Parent=1152.985 PrecursorIntensity=6955.000 TotalIonCurrent=317.000 Mods=3/5,C,Carbamidomethyl/16,C,Carbamidomethyl/19,C,Carbamidomethyl\n" +
                "NumPeaks: 1\n" +
                "256.590\t10000.000\tb5-17^2/0.05\n\n";

        Assert.assertEquals(expectedString, sw.toString());
    }

    @Test
    public void testWritingLibrarySpectrum() throws Exception {

        Writer sw = new StringWriter();

        PeakList.Precision precision = PeakList.Precision.FLOAT;
        SptxtWriter writer = new SptxtWriter(sw, precision);

        LibrarySpectrumMetaData metaData = new LibrarySpectrumMetaData();

        //Spectrum 0
        Peptide peptide = new Peptide("AAAAYIYEAVNK");
        LibrarySpectrum spectrum =
                new LibrarySpectrum(metaData, peptide, precision);
        spectrum.setPrecursor(new Peak(1283.674, 6955, 1));

        spectrum.addSorted(new double[]{396.26 + 0.02, 414.26 - 0.17, 543.3 - 0.02}, new double[]{277.0, 216.0, 248.0});
        spectrum.addAnnotation(0, makeAnnotation(/*-0.02,*/ IonType.y, 1, 4, 0, new NumericMass(-35), peptide));
        spectrum.addAnnotation(1, makeAnnotation(/*0.17,*/ IonType.y, 1, 4, 0, new NumericMass(-17), peptide));
        spectrum.addAnnotation(2, makeAnnotation(/*0.02,*/ IonType.y, 1, 5, 0, new NumericMass(-17), peptide));
        spectrum.addAnnotation(2, makeAnnotation(/*-0.98,*/ IonType.b, 1, 6, 0, new NumericMass(-17), peptide));
        spectrum.setMsLevel(2);

        writer.write(spectrum);

        //Spectrum 1
        peptide = new Peptide("AFNPVCGTDGVTYDNECLLC");
        peptide.addModificationAt(5, ModificationFactory.valueOf(57.02146));
        peptide.addModificationAt(16, ModificationFactory.valueOf(57.02146));
        peptide.addModificationAt(19, ModificationFactory.valueOf(57.02146));

        spectrum = new LibrarySpectrum(metaData, peptide, precision);
        spectrum.setPrecursor(new Peak(1152.985, 6955, 2));
        spectrum.addSorted(new double[]{256.64 - 0.05}, new double[]{317.0});
        spectrum.addAnnotation(0, makeAnnotation(/*0.05,*/ IonType.b, 2, 5, 0, new NumericMass(-17), peptide));
        spectrum.setMsLevel(2);

        writer.write(spectrum);

        writer.close();

        String expectedString = "Name: AAAAYIYEAVNK/1\n" +
                "LibID: 1\n" +
                "MW: 1283.663\n" +
                "PrecursorMZ: 1283.663\n" +
                "FullName: AAAAYIYEAVNK/1\n" +
                "Comment: Mz_exact=1283.663 Mz_diff=0.011 Parent=1283.674 PrecursorIntensity=6955.000 TotalIonCurrent=741.000 Mods=0\n" +
                "NumPeaks: 3\n" +
                "396.280\t10000.000\ty4-35/-0.02\n" +
                "414.090\t7797.834\ty4-17/0.17\n" +
                "543.280\t8953.069\ty5-17/0.02,b6-17/1.02\n\n" +
                "Name: AFNPVCGTDGVTYDNECLLC/2\n" +
                "LibID: 2\n" +
                "MW: 2305.964\n" +
                "PrecursorMZ: 1152.982\n" +
                "FullName: AFNPVCGTDGVTYDNECLLC/2\n" +
                "Comment: Mz_exact=1152.982 Mz_diff=0.003 Parent=1152.985 PrecursorIntensity=6955.000 TotalIonCurrent=317.000 Mods=3/5,C,Carbamidomethyl/16,C,Carbamidomethyl/19,C,Carbamidomethyl\n" +
                "NumPeaks: 1\n" +
                "256.590\t10000.000\tb5-17^2/0.05\n\n";

        Assert.assertEquals(expectedString, sw.toString());
    }
}


