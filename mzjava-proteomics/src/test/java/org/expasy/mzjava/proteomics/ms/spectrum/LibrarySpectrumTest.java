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
package org.expasy.mzjava.proteomics.ms.spectrum;

import com.google.common.collect.Sets;
import org.expasy.mzjava.core.ms.peaklist.BasePeakListTest;
import org.expasy.mzjava.core.ms.peaklist.DoublePeakList;
import org.expasy.mzjava.core.ms.peaklist.PeakList;
import org.expasy.mzjava.utils.URIBuilder;
import org.expasy.mzjava.proteomics.mol.Peptide;
import org.expasy.mzjava.core.ms.spectrum.*;
import org.expasy.mzjava.core.ms.spectrum.PeakAnnotation;
import org.junit.Assert;
import org.junit.Test;

import java.lang.reflect.Field;
import java.util.Arrays;
import java.util.Collections;
import java.util.UUID;

/**
 * @author Oliver Horlacher
 * @version sqrt -1
 */
public class LibrarySpectrumTest extends BasePeakListTest {

    public LibrarySpectrumTest() {

        super(PeakList.Precision.DOUBLE);
    }

    private double[] getMzField(DoublePeakList peakList) throws NoSuchFieldException, IllegalAccessException {

        Field field = peakList.getClass().getDeclaredField("mzList");
        field.setAccessible(true);
        return (double[]) field.get(peakList);
    }

    @Override
    protected void checkPeakList(double[] expectedMzs, double[] expectedIntensities, PeakList<? extends PeakAnnotation> spectrum) throws NoSuchFieldException, IllegalAccessException {

        DoublePeakList peakList = getPeakList(spectrum);

        peakList.trimToSize();
        double[] mzs = getMzField(peakList);
        Assert.assertEquals(expectedMzs.length, mzs.length);
        for (int i = 0; i < mzs.length; i++) {

            Assert.assertEquals(expectedMzs[i], mzs[i], 0.0001);
        }

        double[] intensities = getIntensityField(peakList);
        Assert.assertEquals(expectedIntensities.length, intensities.length);
        for (int i = 0; i < intensities.length; i++) {

            Assert.assertEquals(expectedIntensities[i], intensities[i], 0.0001);
        }
    }

    private double[] getIntensityField(DoublePeakList peakList) throws NoSuchFieldException, IllegalAccessException {

        Field field = peakList.getClass().getDeclaredField("intensityList");
        field.setAccessible(true);
        return (double[]) field.get(peakList);
    }

    private LibrarySpectrum newPeakList(int initialCapacity) {

        return new LibrarySpectrum(Peptide.parse("PEPTIDE"), initialCapacity, PeakList.Precision.DOUBLE);
    }

    @Override
    protected <A extends PeakAnnotation> int getIntensityArrayLength(PeakList<A> spectrum) throws NoSuchFieldException, IllegalAccessException {

        return getMzField(getPeakList(spectrum)).length;
    }

    @Override
    protected <A extends PeakAnnotation> int getMzArrayLength(PeakList<A> spectrum) throws NoSuchFieldException, IllegalAccessException {

        return getIntensityField(getPeakList(spectrum)).length;
    }

    private DoublePeakList getPeakList(PeakList spectrum) throws NoSuchFieldException, IllegalAccessException {

        Field field = Spectrum.class.getDeclaredField("peakList");
        field.setAccessible(true);
        return (DoublePeakList)field.get(spectrum);
    }

    protected LibrarySpectrum newPeakList() {

        return newPeakList(0);
    }

    @Override
    @Test
    public void testEquals() throws Exception {

        runTestEquals(newPeakList(), newPeakList());
    }

    @Override
    @Test
    public void testHashCode() throws Exception {

        runTestHashCode(newPeakList(), newPeakList());
    }

    @Override
    @Test
    public void testGetIntensitiesArr() throws Exception {

        runTestGetIntensitiesArr(newPeakList());
    }

    @Override
    @Test
    public void testGetIntensities() throws Exception {

        LibrarySpectrum peakList = newPeakList();

        runTestGetIntensities(peakList);
    }

    @Override
    @Test
    public void testGetIntensities2() throws Exception {

        runTestGetIntensities2(newPeakList());
    }

    @Override
    @Test
    public void testGetIntensities3() throws Exception {

        runTestGetIntensities3(newPeakList());
    }

    @Override
    @Test
    public void testGetIntensities4() throws Exception {

        runTestGetIntensities4(newPeakList());
    }

    @Override
    @Test
    public void testGetIntensities5() throws Exception {

        runTestGetIntensities5(newPeakList());
    }

    @Override
    @Test
    public void testGetMzs1() throws Exception {

        runTestGetMzs1(newPeakList());
    }

    @Override
    @Test
    public void testGetMzs2() throws Exception {

        runTestGetMzs2(newPeakList());
    }

    @Override
    @Test
    public void testGetMzs3() throws Exception {

        runTestGetMzs3(newPeakList());
    }

    @Override
    @Test
    public void testGetIntensityAt() throws Exception {

        LibrarySpectrum peakList = newPeakList();

        runTestGetIntensityAt(peakList);
    }

    @Test
    public void testAddSame() {

        runTestAddSame(newPeakList());
    }

    @Override
    @Test
    public void testEnsureCapacity() throws NoSuchFieldException, IllegalAccessException {

        runTestEnsureCapacity(newPeakList());
    }

    @Override
    @Test
    public void testSetLoadFactor() throws NoSuchFieldException, IllegalAccessException {

        //Only for PeakLists
    }

    @Override
    @Test
    public void testGetMostIntenseIndex() {

        runTestGetMostIntenseIndex(newPeakList(15));
    }

    @Override
    @Test
    public void testGetMostIntenseIndex2() {

        runTestGetMostIntenseIndex2(newPeakList(0));
    }

    @Override
    @Test
    public void testGetMostIntenseIndex3() {

        runTestGetMostIntenseIndex3(newPeakList(0));
    }

    @Override
    @Test
    public void testGetMostIntenseIndex4() {

        runTestGetMostIntenseIndex4(newPeakList(0));
    }

    @Override
    @Test
    public void testGetMostIntenseIndex5() {

        runTestGetMostIntenseIndex5(newPeakList(0));
    }

    @Override
    @Test
    public void testTotalIonCurrent() {

        runTestTotalIonCurrent(newPeakList());
    }

    @Override
    @Test
    public void testCopyMzs() {

        runTestCopyMzs(newPeakList(0));
    }

    @Override
    @Test
    public void testSetIntensity() {

        int initialCapacity = 0;
        runTestSetIntensity(newPeakList(initialCapacity));
    }

    @Override
    @Test
    public void testValueOf() {

        runTestValueOf(precision);
    }

    @Override
    @Test
    public void testValueOfWithIntensities() {

        runTestValueOfWithIntensities(precision);
    }

    @Override
    @Test
    public void testAddPeakWithAnnotation() throws Exception {

        // only for PeakList
    }

    @Override
    @Test
    public void testGetMostIntenseIndexWholeSpectra() throws Exception {

        runGetMostIntenseIndexWholeSpectra(newPeakList());
    }

    @Override
    @Test(expected = IndexOutOfBoundsException.class)
    public void testEmptyPeakListGetMz() throws Exception {

        LibrarySpectrum peakList = newPeakList();
        runTestEmptyPeakListGetMz(peakList);
    }

    @Override
    @Test
    public void testEmptyPeakListGetMzs() throws Exception {

        runTestEmptyPeakListGetMzs(newPeakList());
    }

    @Override
    @Test(expected = IndexOutOfBoundsException.class)
    public void testEmptyPeakListGetIntensityAt() throws Exception {

        runTestEmptyPeakListGetIntensityAt(newPeakList());
    }

    @Override
    @Test
    public void testEmptyPeakListGetIntensities() throws Exception {

        runTestEmptyPeakListGetIntensities(newPeakList());
    }

    @Override
    @Test
    public void testClear() throws Exception {

        LibrarySpectrum peakList = newPeakList();
        runTestClear(peakList);
    }

    @Override
    @Test
    public void testPrecision() throws Exception {

        LibrarySpectrum peakList = newPeakList();
        PeakList.Precision precision = this.precision;
        runTestPrecision(peakList, precision);
    }

    @Test
    public void testBulkAdd() throws Exception {

        runTestBulkAdd(newPeakList());
    }

    @Override
    @Test
    public void testBulkAdd2() throws Exception {

        runTestBulkAdd2(newPeakList());
    }

    @Override
    @Test
    public void testBulkAdd3() throws Exception {

        runTestBulkAdd3(newPeakList());
    }

    @Override
    @Test
    public void testBulkAddException() throws Exception {

        runTestAddException(newPeakList());
    }

    @Override
    @Test
    public void testBulkAddException2() throws Exception {

        runTestBulkAddException2(newPeakList());
    }

    @Override
    @Test
    public void testBulkAddException3() throws Exception {

        runTestBulkAddException3(newPeakList());
    }

    @Override
    @Test
    public void testBulkAddException4() throws Exception {

        runTestBulkAddException4(newPeakList());
    }

    @Test
    public void testInsert() throws Exception {

        runTestInsert(newPeakList());
    }

    @Test
    public void testMerge() throws Exception {

        runTestMerge(newPeakList());
    }

    @Test
    public void testMerge2() {

        runTestMerge2(newPeakList());
    }

    @Test
    public void testMerge3() {

        runTestMerge3(newPeakList());
    }

    @Test
    public void testMerge4() {

        runTestMerge4(newPeakList());
    }

    @Test
    public void testMerge5() throws Exception {

        //Only for PeakList
    }

    @Test
    public void testMerge6() throws Exception {

        //Only for PeakList
    }

    @Override
    public void testAddPeaks() throws Exception {

        //Only for PeakList
    }

    @Test
    public void testAddDuplicateWithAnnotation() throws Exception {

        runTestAddDuplicateWithAnnotation(newPeakList(), PepLibPeakAnnotation.class);
    }

    @Test
    public void testDoInsert() throws Exception {

        //Only for PeakList
    }

    @Override
    public void testIndexOf() throws Exception {

        runTestIndexOf(newPeakList());
    }

    @Override
    public void testGetClosestIndex() {

        runTestGetClosestIndex(newPeakList());
    }

    @Test
    public void testAddUnsortedPeaks() throws Exception {

        //Only for PeakList
    }

    @Test
    public void testGetPeptide() throws Exception {

        Peptide peptide = Peptide.parse("PEPTIDE");
        LibrarySpectrum spectrum = new LibrarySpectrum(peptide);

        Assert.assertEquals(peptide, spectrum.getPeptide());
        Assert.assertSame(peptide, spectrum.getPeptide());
    }

    @Test
    public void testAddProteinAccessionNumber() throws Exception {

        LibrarySpectrum spectrum = new LibrarySpectrum(Peptide.parse("PEPTIDE"));

        Assert.assertEquals(Collections.emptyList(), spectrum.getProteinAccessionNumbers());

        spectrum.addProteinAccessionNumbers("ACC1");
        Assert.assertEquals(Collections.singletonList("ACC1"), spectrum.getProteinAccessionNumbers());

        spectrum.addProteinAccessionNumbers(Collections.singleton("ACC2"));
        Assert.assertEquals(Arrays.asList("ACC1", "ACC2"), spectrum.getProteinAccessionNumbers());

        spectrum.clearProteinAccessionNumber();
        Assert.assertEquals(Collections.emptyList(), spectrum.getProteinAccessionNumbers());
    }

    @Test(expected = UnsupportedOperationException.class)
    public void testUnmodifiableProteinAccessionNumber() throws Exception {

        LibrarySpectrum spectrum = new LibrarySpectrum(Peptide.parse("PEPTIDE"));

        Assert.assertEquals(Collections.emptyList(), spectrum.getProteinAccessionNumbers());

        spectrum.addProteinAccessionNumbers("ACC1");
        Assert.assertEquals(Collections.singletonList("ACC1"), spectrum.getProteinAccessionNumbers());

        spectrum.addProteinAccessionNumbers(Collections.singleton("ACC2"));
        Assert.assertEquals(Arrays.asList("ACC1", "ACC2"), spectrum.getProteinAccessionNumbers());

        spectrum.getProteinAccessionNumbers().clear();
    }

    @Test
    public void testStatus() throws Exception {

        LibrarySpectrum spectrum = new LibrarySpectrum(Peptide.parse("PEPTIDE"));

        Assert.assertEquals(LibrarySpectrum.Status.UNKNOWN, spectrum.getStatus());
        spectrum.setStatus(LibrarySpectrum.Status.INQUORATE_UNCONFIRMED);
        Assert.assertEquals(LibrarySpectrum.Status.INQUORATE_UNCONFIRMED, spectrum.getStatus());
    }

    @Test
    public void testSpectraIds() throws Exception {

        UUID id1 = UUID.randomUUID();
        UUID id3 = UUID.randomUUID();
        UUID id2 = UUID.randomUUID();

        LibrarySpectrum spectrum = new LibrarySpectrum(Peptide.parse("PEPTIDE"));

        Assert.assertEquals(Collections.emptySet(), spectrum.getSpectraIds());

        spectrum.addSpectraId(id1);
        Assert.assertEquals(Sets.newHashSet(id1), spectrum.getSpectraIds());

        spectrum.addSpectraId(id2);
        Assert.assertEquals(Sets.newHashSet(id1, id2), spectrum.getSpectraIds());

        spectrum.addSpectraId(id3);
        Assert.assertEquals(Sets.newHashSet(id1, id2, id3), spectrum.getSpectraIds());
    }

    @Test(expected = UnsupportedOperationException.class)
    public void testUnmodifiableSpectraIds() throws Exception {

        UUID id1 = UUID.randomUUID();
        UUID id3 = UUID.randomUUID();
        UUID id2 = UUID.randomUUID();

        LibrarySpectrum spectrum = new LibrarySpectrum(Peptide.parse("PEPTIDE"));
        spectrum.addSpectraIds(Sets.newHashSet(id1, id2, id3));

        spectrum.getSpectraIds().clear();
    }

    @Test
    public void testGetSpectrumSource() throws Exception {

        LibrarySpectrum spectrum = new LibrarySpectrum(Peptide.parse("PEPTIDE"));

        Assert.assertEquals(URIBuilder.UNDEFINED_URI, spectrum.getSpectrumSource());

        spectrum.setSpectrumSource(new URIBuilder("org.expasy", "test").build());
        Assert.assertEquals(new URIBuilder("org.expasy", "test").build(), spectrum.getSpectrumSource());
    }

    @Test
    public void testComment() throws Exception {

        LibrarySpectrum spectrum = new LibrarySpectrum(Peptide.parse("PEPTIDE"), PeakList.Precision.FLOAT);

        Assert.assertEquals("", spectrum.getComment());

        spectrum.setComment("Some comment");
        Assert.assertEquals("Some comment", spectrum.getComment());
    }
}
