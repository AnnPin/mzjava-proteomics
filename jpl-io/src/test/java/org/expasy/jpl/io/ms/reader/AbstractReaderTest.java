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
package org.expasy.jpl.io.ms.reader;

import org.expasy.jpl.core.mol.Mass;
import org.expasy.jpl.core.ms.lc.RetentionTimeList;
import org.expasy.jpl.core.ms.spectrum.MetaData;
import org.expasy.jpl.core.ms.spectrum.ScanNumber;
import org.expasy.jpl.core.ms.spectrum.Spectrum;
import org.expasy.jpl.core.ms.spectrum.annot.PeakAnnotation;
import org.junit.Assert;

import java.util.List;

/**
 * @author ohorlach
 * @version 1.0
 */
public class AbstractReaderTest<A extends PeakAnnotation, M extends MetaData, S extends Spectrum<A, M>> {

    protected void checkRetentionTime(RetentionTimeList retentionTimeList, double... expectedTimes) {

        Assert.assertEquals(expectedTimes.length, retentionTimeList.size());
        for (int i = 0; i < expectedTimes.length; i++) {

            Assert.assertEquals(expectedTimes[i], retentionTimeList.get(i).getTime(), 0.000001);
        }
    }

    protected void checkScanNumber(ScanNumber scanNumber, String expectedType, int... expectedNumbers) {

        Assert.assertEquals("org.expasy.jpl.core.ms.spectrum." + expectedType, scanNumber.getClass().getName());

        if(expectedType.equals("ScanNumberDiscrete")) {

            Assert.assertEquals(expectedNumbers[0], scanNumber.getValue());
        } else if(expectedType.equals("ScanNumberInterval")) {

            Assert.assertEquals(expectedNumbers[0], scanNumber.getMinScanNumber());
            Assert.assertEquals(expectedNumbers[1], scanNumber.getMaxScanNumber());
        }
    }

    protected void checkPeak(double expectedMz, double expectedIntensity, int index, S spectrum, double delta, A... expectedAnnotations) {

        Assert.assertEquals("Checking mz at " + index, expectedMz, spectrum.getMzAt(index), delta);
        Assert.assertEquals("Checking intensity at " + index, expectedIntensity, spectrum.getIntensityAt(index), delta);

        List<A> actualAnnotations = spectrum.getAnnotationsAt(index);

        Assert.assertEquals("Checking annotations at " + index, expectedAnnotations.length, actualAnnotations.size());
        for (int i = 0; i < expectedAnnotations.length; i++) {

            A expectedAnnotation = expectedAnnotations[i];
            A actualAnnotation = actualAnnotations.get(i);

            Assert.assertEquals(expectedAnnotation.getCharge(), actualAnnotation.getCharge());
            Assert.assertEquals(expectedAnnotation.getIsotopeCount(), actualAnnotation.getIsotopeCount());

            Mass expectedShift = expectedAnnotation.getNeutralLoss();
            Mass actualShift = actualAnnotation.getNeutralLoss();
            Assert.assertEquals(expectedShift.getMolecularWeight(), actualShift.getMolecularWeight(), 0.00000001);
            Assert.assertEquals(expectedShift, actualShift);

            Assert.assertEquals(expectedAnnotation, actualAnnotation);
        }
    }

    protected void checkPeak(double expectedMz, double expectedIntensity, int index, S spectrum, double delta) {

        Assert.assertEquals("Checking mz at " + index, expectedMz, spectrum.getMzAt(index), delta);
        Assert.assertEquals("Checking intensity at " + index, expectedIntensity, spectrum.getIntensityAt(index), delta);

        List<A> actualAnnotations = spectrum.getAnnotationsAt(index);
        Assert.assertEquals(0, actualAnnotations.size());
    }
}
