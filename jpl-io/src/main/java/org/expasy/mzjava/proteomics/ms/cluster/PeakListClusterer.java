package org.expasy.mzjava.proteomics.ms.cluster;

import org.expasy.mzjava.core.ms.peaklist.PeakList;
import org.expasy.mzjava.proteomics.ms.spectrum.PepLibPeakAnnotation;

import java.util.List;

/**
 * Interface for the PeakList clustering algorithm.
 *
 * @author Markus Muller
 * @version 0.0
 */
public interface PeakListClusterer<PL extends PeakList> {

    /**
     * Add a peak list to cluster. If the peak list is an outlier it might not be included in the final consensus
     * spectrum.
     * @param peakList peak list to be added
     */
    public void add(PL peakList);

    /**
     * Remove a peak list from cluster
     * @param peakList peak list to be removed
     */
    public void remove(PL peakList);

    /**
     * Perform the clustering algorithm
     */
    public void cluster();

    /**
     * Discard all outliers
     */
    public void clean();

    /**
     * Get all peak lists included in the cluster (no outliers)
     * @return cluster peak lists
     */
    public List<PL> getClusterMembers();

    /**
     * Get all outlier peak lists
     * @return outlier peak lists
     */

    public List<PL> getOutliers();

    /**
     * Checks whether a peak list is included in the cluster
     * @param peakList peak list
     * @return true if included, false if outlier
     */
    public boolean isIncluded(PL peakList);

    /**
     * Get consensus spectrum
     * @return consensus spectrum
     */
    public PeakList<PepLibPeakAnnotation> getConsensus();

    /**
     * Return number of peak lists in cluster
     * @return number of peak lists
     */
    public int size();
}