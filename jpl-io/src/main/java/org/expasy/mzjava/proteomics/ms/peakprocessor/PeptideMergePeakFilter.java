package org.expasy.mzjava.proteomics.ms.peakprocessor;

import org.expasy.mzjava.core.ms.spectrasim.peakprocessor.filter.AbstractMergePeakFilter;
import org.expasy.mzjava.core.ms.spectrum.annot.PeakAnnotation;
import org.expasy.mzjava.proteomics.ms.spectrum.PepLibPeakAnnotation;

/**
 * @author Oliver Horlacher
 * @version sqrt -1
 */
public class PeptideMergePeakFilter<A extends PeakAnnotation> extends AbstractMergePeakFilter<A, PepLibPeakAnnotation> {

    public PeptideMergePeakFilter(double mzMaxDiff, double maxMzClusterWidth, int minCount, CombineIntensity intCombMeth, int totSpectrumCount) {

        super(mzMaxDiff, maxMzClusterWidth, minCount, intCombMeth, totSpectrumCount);
    }

    @Override
    protected PepLibPeakAnnotation createPeakAnnotation(int peakCount, double mzStd, double intensityStd, int spectrumCount) {

        PepLibPeakAnnotation annotation = new PepLibPeakAnnotation(peakCount, mzStd, intensityStd);
        annotation.setTotSpectrumCount(spectrumCount);
        return annotation;
    }
}
