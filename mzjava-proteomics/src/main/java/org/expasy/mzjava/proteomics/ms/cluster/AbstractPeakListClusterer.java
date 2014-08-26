package org.expasy.mzjava.proteomics.ms.cluster;

import org.expasy.mzjava.core.ms.peaklist.PeakListMerger;
import org.expasy.mzjava.core.ms.peaklist.peakfilter.AbstractMergePeakFilter;
import org.expasy.mzjava.proteomics.ms.peakprocessor.PeptideMergePeakFilter;
import org.expasy.mzjava.core.ms.peaklist.PeakList;
import org.expasy.mzjava.core.ms.peaklist.PeakAnnotation;
import org.expasy.mzjava.proteomics.ms.spectrum.PepLibPeakAnnotation;

import java.util.ArrayList;
import java.util.List;

/**
 * @author Markus Muller
 * @version 0.0
 */
public abstract class AbstractPeakListClusterer<A extends PeakAnnotation, PL extends PeakList<A>> implements PeakListClusterer<PL> {
    /**
     * Peak lists included in the cluster
     */
    protected List<PL> clusterMembers;

    /**
     * Peak lists rejected by the clustering algorithm
     */
    protected List<PL> outliers;

    /**
     * Consensus peak list
     */
    protected PeakList<PepLibPeakAnnotation> consensus;

    /**
     * Maximum mz distance between the same MS/MS peak in different spectra.
     */
    protected double maxPeakMzDiff;

    /**
     * maximal allowed mz width for peak group during consensus building
     */
    protected double maxConsPeakGroupMzWidth;

    /**
     * Only peaks that appear in more than max(minCountAbs,nrSpectra*minCountPercentage) spectra
     * are kept in the consensus spectrum
     */
    protected int minCountAbs;

    /**
     * Only peaks that appear in more than max(minCountAbs,nrSpectra*minCountPercentage) spectra
     * are kept in the consensus spectrum
     */
    protected double minCountPercentage;

    /**
     * Constructor
     *
     * @param maxPeakMzDiff           maximum distance between consecutive mz values in same peak group
     * @param maxConsPeakGroupMzWidth maximal allowed mz width for peak group during consensus building
     * @param minCountAbs             only peaks that appear in more than max(minCountAbs,nrSpectra*minCountPercentage) spectra
     *                                are kept in the consensus spectrum
     * @param minCountPercentage      only peaks that appear in more than max(minCountAbs,nrSpectra*minCountPercentage)
     *                                spectra are kept in the consensus spectrum
     */
    protected AbstractPeakListClusterer(double maxPeakMzDiff, double maxConsPeakGroupMzWidth,
                                        int minCountAbs, double minCountPercentage) {

        clusterMembers = new ArrayList<PL>();
        outliers = new ArrayList<PL>();
        consensus = null;
        this.maxPeakMzDiff = maxPeakMzDiff;
        this.maxConsPeakGroupMzWidth = maxConsPeakGroupMzWidth;
        this.minCountAbs = minCountAbs;
        this.minCountPercentage = minCountPercentage;
    }

    /**
     * Copy constructor
     *
     * @param cluster another cluster
     */
    protected AbstractPeakListClusterer(AbstractPeakListClusterer<A, PL> cluster) {

        if (cluster == null) return;

        this.clusterMembers = new ArrayList<PL>();
        this.clusterMembers.addAll(cluster.clusterMembers);
        this.outliers = new ArrayList<PL>();
        this.outliers.addAll(cluster.outliers);
        if (cluster.consensus != null)
            this.consensus = cluster.consensus.copy();
        else
            this.consensus = null;
        this.maxPeakMzDiff = cluster.maxPeakMzDiff;
    }

    @Override
    public void clean() {

        if (outliers != null) outliers.clear();
    }

    @Override
    public List<PL> getClusterMembers() {

        return clusterMembers;
    }

    @Override
    public List<PL> getOutliers() {

        return outliers;
    }

    /**
     * Checks whether a peak list is included in the cluster
     *
     * @param peakList peak list
     * @return true if peakList is included in cluster, false otherwise
     */
    @Override
    public boolean isIncluded(PL peakList) {

        return clusterMembers != null && clusterMembers.contains(peakList);
    }

    @Override
    public PeakList<PepLibPeakAnnotation> getConsensus() {

        return consensus;
    }

    /**
     * Returns number of spectra considered for the consensus cluster
     *
     * @return number of spectra
     */
    @Override
    public int size() {

        return clusterMembers.size();
    }

    public double getMaxPeakMzDiff() {

        return maxPeakMzDiff;
    }

    @Override
    public boolean equals(Object o) {

        if (this == o) return true;
        if (!(o instanceof AbstractPeakListClusterer)) return false;

        AbstractPeakListClusterer that = (AbstractPeakListClusterer) o;

        return !(clusterMembers != null ? !clusterMembers.equals(that.clusterMembers) : that.clusterMembers != null) &&
                !(consensus != null ? !consensus.equals(that.consensus) : that.consensus != null);

    }

    @Override
    public int hashCode() {

        int result = clusterMembers != null ? clusterMembers.hashCode() : 0;
        result = 31 * result + (consensus != null ? consensus.hashCode() : 0);
        return result;
    }

    @Override
    public String toString() {

        StringBuilder builder = new StringBuilder()
                .append("Cluster of size ").append(clusterMembers.size()).append("\n")
                .append("Consensus :\n").append(consensus.toString()).append("\n")
                .append("Cluster members :\n");
        for (PeakList<? extends PeakAnnotation> pl : clusterMembers) {
            builder.append(pl.toString()).append("\n");
        }
        return builder.toString();
    }

    /**
     * Calculate consensus spectrum of all spectra belonging to the cluster
     *
     * @param clusterMembers          spectra beloning to the cluster
     * @param maxConsPeakGroupMzWidth maximal allowed mz width for an peak group to form consensus peak
     * @param minCountAbs             only peaks that appear in more than max(minCountAbs,nrSpectra*minCountPercentage) spectra
     *                                are kept in the consensus spectrum
     * @param minCountPercentage      only peaks that appear in more than max(minCountAbs,nrSpectra*minCountPercentage)
     *                                spectra are kept in the consensus spectrum
     * @return consensus spectrum
     */
    public PeakList<PepLibPeakAnnotation> buildConsensus(List<PL> clusterMembers,
                                                         double maxConsPeakGroupMzWidth, int minCountAbs, double minCountPercentage) {

        int minCount = Math.max(minCountAbs, (int) Math.round(clusterMembers.size() * minCountPercentage));
        minCount = Math.min(clusterMembers.size(), minCount);
        PeakList<PepLibPeakAnnotation> mergedPeakList;

        PeptideMergePeakFilter<A> filterMerge =
                new PeptideMergePeakFilter<A>(
                        maxPeakMzDiff,
                        maxConsPeakGroupMzWidth,
                        minCount,
                        AbstractMergePeakFilter.CombineIntensity.MEAN_POS_INTENSITY,
                        clusterMembers.size());

        MergerSink<PepLibPeakAnnotation> mergerSink = new MergerSink<PepLibPeakAnnotation>(PeakList.Precision.DOUBLE);

        PeakListMerger<A> peakListMerger = new PeakListMerger<A>();
        peakListMerger.setSink(filterMerge);
        filterMerge.setSink(mergerSink);

        peakListMerger.merge(clusterMembers);

        mergedPeakList = mergerSink.getPeakList();

        return mergedPeakList;
    }

    public double getMaxConsPeakGroupMzWidth() {

        return maxConsPeakGroupMzWidth;
    }

    public int getMinCountAbs() {

        return minCountAbs;
    }

    public double getMinCountPercentage() {

        return minCountPercentage;
    }

}