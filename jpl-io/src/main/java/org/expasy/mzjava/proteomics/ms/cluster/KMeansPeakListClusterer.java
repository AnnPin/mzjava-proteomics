package org.expasy.mzjava.proteomics.ms.cluster;

import org.expasy.mzjava.core.ms.AbsoluteTolerance;
import org.expasy.mzjava.core.ms.spectrasim.simfunc.NdpSimFunc;
import org.expasy.mzjava.core.ms.spectrasim.simfunc.SimFunc;
import org.expasy.mzjava.core.ms.spectrum.PeakList;
import org.expasy.mzjava.core.ms.spectrum.annot.PeakAnnotation;
import org.expasy.mzjava.core.ms.spectrum.annot.PepLibPeakAnnotation;

import java.util.Iterator;

/**
 * Class to form a consensus spectrum of a set of spectra. The algorithm first constructs a consensus spectrum of all
 * submitted spectra, where only the most reproducible peaks are considered. Then the similarity scores
 * between all submitted spectra and the consensus spectrum are calculated and all spectra with a similarity less
 * than a given threshold are discarded as outliers. The consensus spectrum of all non-outliers is then recalculated.
 * This clustering procedure is more an outlier removal procedure than a clustering procedure. It should work well
 * if the submitted spectra already form a proper cluster with few outliers. It will fail if all spectra are different.
 *
 * @author Markus Muller
 * @version 0.0
 */
public class KMeansPeakListClusterer<A extends PeakAnnotation> extends AbstractPeakListClusterer<A, PeakList<A>> {

    /**
     * Class to calculate similarity between spectra
     */
    protected SimFunc<A, PepLibPeakAnnotation> simFunc;

    /**
     * Spectra with a similarity to the consensus spectrum higher than minSimilarity are considered in the
     * cluster.
     */
    protected double minSimilarity;

    /**
     * Constructor
     * @param minSimilarity  minimal similarity between consensus and cluster spectrum
     * @param maxPeakMzDiff  maximum distance between consecutive mz values in same peak group
     * @param maxConsPeakGroupMzWidth maximal allowed mz width for peak group during consensus building
     * @param minCountAbs only peaks that appear in more than max(minCountAbs,nrSpectra*minCountPercentage) spectra
     *                    are kept in the consensus spectrum
     * @param minCountPercentage  only peaks that appear in more than max(minCountAbs,nrSpectra*minCountPercentage)
     *                            spectra are kept in the consensus spectrum
     */
    public KMeansPeakListClusterer(double minSimilarity, double maxPeakMzDiff, double maxConsPeakGroupMzWidth,
                                   int minCountAbs, double minCountPercentage){
        this(minSimilarity, maxPeakMzDiff, maxConsPeakGroupMzWidth, minCountAbs, minCountPercentage, new NdpSimFunc<A, PepLibPeakAnnotation>(0, new AbsoluteTolerance(maxPeakMzDiff)));

    }

    /**
     * Constructor
     * @param minSimilarity  minimal similarity between consensus and cluster spectrum
     * @param maxPeakMzDiff  maximum distance between consecutive mz values in same peak group
     * @param maxConsPeakGroupMzWidth maximal allowed mz width for peak group during consensus building
     * @param minCountAbs only peaks that appear in more than max(minCountAbs,nrSpectra*minCountPercentage) spectra
     *                    are kept in the consensus spectrum
     * @param minCountPercentage  only peaks that appear in more than max(minCountAbs,nrSpectra*minCountPercentage)
     *                            spectra are kept in the consensus spectrum
     * @param simFunc object to calculate the similarity between spectra
     */
    public KMeansPeakListClusterer(double minSimilarity, double maxPeakMzDiff, double maxConsPeakGroupMzWidth,
                                   int minCountAbs, double minCountPercentage, SimFunc<A, PepLibPeakAnnotation> simFunc)
    {
        super(maxPeakMzDiff,maxConsPeakGroupMzWidth,minCountAbs,minCountPercentage);
        this.minSimilarity = minSimilarity;
        this.simFunc = simFunc;
    }

    /**
     * Copy constructor
     * @param cluster  another cluster
     */
    public KMeansPeakListClusterer(KMeansPeakListClusterer<A> cluster)
    {
        super(cluster);
        this.minSimilarity = cluster.minSimilarity;
    }

    @Override
    public void add(PeakList<A> aPeakList) {
        if (aPeakList==null) return;

        clusterMembers.add(aPeakList);
    }

    @Override
    public void remove(PeakList<A> aPeakList) {
        if (aPeakList==null) return;

        if (!outliers.remove(aPeakList)) {
            clusterMembers.remove(aPeakList);
        }
    }

    /**
     * Form consensus spectrum robustly, i.e. take only peaks that are reproducible, detect outliers with low
     * similarity to consensus spectrum, discard them and recalculate cleaned consensus spectrum.
     */
    @Override
    public void cluster() {

        consensus = buildConsensus(clusterMembers, maxConsPeakGroupMzWidth, minCountAbs, minCountPercentage);

        if (minSimilarity>0.0) {
            // reevaluate cluster and remove outliers

            for (Iterator<PeakList<A>> iterator = clusterMembers.iterator(); iterator.hasNext(); ) {

                PeakList<A> peakList = iterator.next();

                double sim = simFunc.calcSimilarity(peakList, consensus);

                if (sim <= minSimilarity) {
                    outliers.add(peakList);
                    iterator.remove();
                }
            }

            consensus = buildConsensus(clusterMembers, maxConsPeakGroupMzWidth, minCountAbs, minCountPercentage);
        }
    }


    public KMeansPeakListClusterer<A> copy() {
        return new KMeansPeakListClusterer<A>(this);
    }

    public double getMinSimilarity() {
        return minSimilarity;
    }

    public void setMinSimilarity(double minSimilarity) {
        this.minSimilarity = minSimilarity;
    }

}
