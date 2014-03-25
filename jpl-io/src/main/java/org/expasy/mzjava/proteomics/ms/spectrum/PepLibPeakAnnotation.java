package org.expasy.mzjava.proteomics.ms.spectrum;

import com.google.common.base.Optional;
import org.expasy.mzjava.core.ms.spectrum.annot.LibPeakAnnotation;

import static com.google.common.base.Preconditions.checkNotNull;

/**
 * Class to store annotations of consensus peaks. It stores statistical information about the consensus peaks.
 *
 * @author Oliver Horlacher
 * @version 1
 */
public class PepLibPeakAnnotation extends LibPeakAnnotation {

    private PepFragAnnotation fragmentAnnotation;

    /**
     * Copy constructor
     *
     * @param src the annotation to copy
     */
    public PepLibPeakAnnotation(PepLibPeakAnnotation src) {

        super(src);
        PepFragAnnotation srcFrag = src.fragmentAnnotation;
        fragmentAnnotation = srcFrag != null ? srcFrag.copy() : null;
    }

    /**
     * Constructor
     *
     * @param mergedPeakCount number of peaks merged into consensus peak
     * @param mzStd           standard deviation of mz values
     * @param intensityStd    standard deviation of intensities
     */
    public PepLibPeakAnnotation(int mergedPeakCount, double mzStd, double intensityStd) {

        this(mergedPeakCount, mzStd, intensityStd, Optional.<PepFragAnnotation>absent());
    }

    public PepLibPeakAnnotation(int mergedPeakCount, double mzStd, double intensityStd, Optional<PepFragAnnotation> optFragmentAnnotation) {

        super(mergedPeakCount, mzStd, intensityStd);

        checkNotNull(optFragmentAnnotation);
        fragmentAnnotation = optFragmentAnnotation.isPresent() ? optFragmentAnnotation.get() : null;
    }

    public Optional<PepFragAnnotation> getOptFragmentAnnotation() {

        return Optional.fromNullable(fragmentAnnotation);
    }

    public void setOptFragmentAnnotation(Optional<PepFragAnnotation> optFragmentAnnotation) {

        fragmentAnnotation = optFragmentAnnotation.isPresent() ? optFragmentAnnotation.get() : null;
    }

    @Override
    public PepLibPeakAnnotation copy() {

        return new PepLibPeakAnnotation(this);
    }
}
