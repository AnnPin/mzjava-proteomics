package org.expasy.mzjava.proteomics.ms.cluster;

import cern.jet.random.Binomial;
import cern.jet.random.Uniform;
import cern.jet.random.engine.MersenneTwister;
import cern.jet.random.sampling.RandomSampler;
import org.expasy.mzjava.core.ms.AbsoluteTolerance;
import org.expasy.mzjava.core.ms.peaklist.DoublePeakList;
import org.expasy.mzjava.core.ms.peaklist.PeakAnnotation;
import org.expasy.mzjava.core.ms.peaklist.PeakList;
import org.expasy.mzjava.core.ms.spectrasim.NdpSimFunc;
import org.expasy.mzjava.proteomics.ms.spectrum.PepLibPeakAnnotation;
import org.junit.Assert;
import org.junit.Ignore;
import org.junit.Test;

/**
 * @author Markus Muller
 * @version 0.0
 */
public class KMeansPeakListClusterTest {

    double[] masses =
            new double[] { 995.465, 997.549,1002.213,1009.445,1012.809,1015.269,1023.958,1024.746,1032.158,1038.543,
                    1049.680,1055.237,1056.236,1061.347,1063.269,1069.886,1074.268,1075.122,1080.235,1088.610,
                    1094.540,1096.541,1102.804,1107.303,1112.495,1117.861,1120.826,1125.643,1129.048,1136.221,
                    1138.760,1141.752,1149.159,1154.643,1167.231,1168.390,1172.392,1177.803,1185.206,1191.259,
                    1192.455,1199.366,1209.212,1210.209,1216.670};
    double[] intensities =
            new double[] {  18.288,  10.924,   6.442,  17.300,  17.788,  18.947,  21.898,  11.378,  22.440,  10.302,
                    50.827,  17.054,  22.280,  11.892,   7.995,  10.341, 215.683,  88.473,  18.228,  13.208,
                    3.964,   5.049,   2.980,   1.780,  13.860,   5.808,   5.583,   2.364,   1.033,  13.762,
                    21.549,   5.541,  14.566,  19.965, 239.495,  40.558,  21.821,   9.397,1820.518, 630.056,
                    23.832,   3.843,   6.159, 383.467,  58.726};

    PeakList<PeakAnnotation> expPeakList;
    PeakList mergedPeakList;
    KMeansPeakListClusterer cluster;

    @Test @Ignore
    public void testAdd() throws Exception {

        cluster = new KMeansPeakListClusterer(0.5,0.2,0.3,2,0.2);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        cluster.cluster();

        Assert.assertTrue(cluster.size()==3);

        mergedPeakList = cluster.getConsensus();
        Assert.assertArrayEquals(mergedPeakList.getMzs(null),masses,0.000001);
    }

    public void testRemove() throws Exception {
        cluster = new KMeansPeakListClusterer(0.5,0.2,0.3,1,0.2);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);
        cluster.remove(expPeakList);

        cluster.cluster();

        Assert.assertTrue(cluster.size()==2);

        cluster.remove(expPeakList);
        cluster.cluster();

        Assert.assertTrue(cluster.size()==1);

        mergedPeakList = cluster.getConsensus();
        Assert.assertArrayEquals(masses, mergedPeakList.getMzs(null), 0.000001);
    }

    @Test @Ignore
    public void testCluster() throws Exception
    {
        double[] masses2 = new double[masses.length];
        double[] masses3 = new double[masses.length];

        for (int i=0;i<masses.length;i++) {
            masses2[i] = masses[i]+20.0;
            masses3[i] = masses[i]-20.0;
        }

        cluster = new KMeansPeakListClusterer(0.5,0.2,0.3,2,0.2);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses2, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses3, intensities, masses.length);
        cluster.add(expPeakList);

        cluster.cluster();
        cluster.clean();

        Assert.assertEquals(3, cluster.size());

        mergedPeakList = cluster.getConsensus();
        Assert.assertArrayEquals(mergedPeakList.getMzs(null),masses,0.000001);
    }

    @Test @Ignore
    public void testSetSimFunc() throws Exception
    {
        double[] masses2 = new double[masses.length];
        double[] masses3 = new double[masses.length];

        for (int i=0;i<masses.length;i++) {
            masses2[i] = masses[i]+20.0;
            masses3[i] = masses[i]-20.0;
        }

        cluster = new KMeansPeakListClusterer(0.5,0.2,0.3,2,0.2,
                new NdpSimFunc<PeakAnnotation, PepLibPeakAnnotation>(0, new AbsoluteTolerance(0.2)));

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses2, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses3, intensities, masses.length);
        cluster.add(expPeakList);

        cluster.cluster();
        cluster.clean();

        Assert.assertEquals(3, cluster.size());

        mergedPeakList = cluster.getConsensus();
        Assert.assertArrayEquals(mergedPeakList.getMzs(null),masses,0.000001);
    }

    @Test @Ignore
    public void testCluster1() throws Exception
    {
        // Test with 2 spectra only
        double[] masses2 = new double[masses.length];

        for (int i=0;i<masses.length;i++) {
            masses2[i] = masses[i]+20.0;
        }

        cluster = new KMeansPeakListClusterer(0.9,0.2,0.3,1,0.2);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses2, intensities, masses.length);
        cluster.add(expPeakList);

        cluster.cluster();

        Assert.assertTrue(cluster.size()==0);

        cluster = new KMeansPeakListClusterer(0.5,0.00001,0.3,1,0.2);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses2, intensities, masses.length);
        cluster.add(expPeakList);

        cluster.cluster();

        Assert.assertTrue(cluster.size()==2);

        mergedPeakList = cluster.getConsensus();
        Assert.assertEquals(mergedPeakList.size(), 2 * masses.length);
    }

    @Test @Ignore
    public void testCluster2() throws Exception
    {
        // test with more than 2 spectra
        cluster = new KMeansPeakListClusterer(0.5,0.3,0.6,2,0.2);

        Assert.assertTrue(cluster.getMinSimilarity()==0.5);
        Assert.assertTrue(cluster.getMaxPeakMzDiff()==0.3);
        Assert.assertTrue(cluster.getMaxConsPeakGroupMzWidth()==0.6);
        Assert.assertTrue(cluster.getMinCountAbs()==2);
        Assert.assertTrue(cluster.getMinCountPercentage()==0.2);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        long[] idx = new long[masses.length];
        double[] massBuf = new double[masses.length];
        double[] intBuf = new double[masses.length];
        MersenneTwister rd = new MersenneTwister();
        Binomial brd = new Binomial(masses.length,0.8,rd);
        Uniform nrd = new Uniform(-0.3,0.3,rd);
        for (int i=0;i<100;i++) {
            int nrIdx = brd.nextInt();
            RandomSampler.sample(nrIdx, masses.length, nrIdx, 0, idx, 0, rd);
            for (int j=0;j<nrIdx;j++){
                int k = (int)idx[j];
                massBuf[j] = masses[k]+nrd.nextDouble();
                intBuf[j] = intensities[k]*(1.0+nrd.nextDouble());
            }

            expPeakList = new DoublePeakList<PeakAnnotation>();
            expPeakList.addSorted(massBuf, intBuf, nrIdx);
            cluster.add(expPeakList);
        }

        double[] masses2 = new double[masses.length];
        double[] masses3 = new double[masses.length];

        for (int i=0;i<masses.length;i++) {
            masses2[i] = masses[i]+20.0;
            masses3[i] = masses[i]-20.0;
        }

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses2, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses3, intensities, masses.length);
        cluster.add(expPeakList);

        cluster.cluster();

        Assert.assertTrue(cluster.getOutliers().size()>=2);
        Assert.assertTrue(cluster.getClusterMembers().size()>=80);
        Assert.assertTrue(cluster.getClusterMembers().size()+cluster.getOutliers().size()==103);

        cluster.clean();

        mergedPeakList = cluster.getConsensus();
        final double[] ms = mergedPeakList.getMzs(null);
        final double[] ints = mergedPeakList.getIntensities(null);

        Assert.assertTrue(ms.length == masses.length);
        for (int i=0;i<masses.length;i++){
            Assert.assertEquals(masses[i], ms[i], 0.1);
            Assert.assertEquals(intensities[i], ints[i], intensities[i]*0.31);
        }
    }
    @Test @Ignore
    public void testMisc() throws Exception {

        cluster = new KMeansPeakListClusterer(0.5,0.3,0.6,2,0.2);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        expPeakList = new DoublePeakList<PeakAnnotation>();
        expPeakList.addSorted(masses, intensities, masses.length);
        cluster.add(expPeakList);

        cluster.cluster();

        cluster = cluster.copy();

        Assert.assertTrue(cluster.size()==3);
        mergedPeakList = cluster.getConsensus();
        Assert.assertArrayEquals(mergedPeakList.getMzs(null),masses,0.000001);

        cluster = new KMeansPeakListClusterer(cluster);

        Assert.assertTrue(cluster.size()==3);
        mergedPeakList = cluster.getConsensus();
        Assert.assertArrayEquals(mergedPeakList.getMzs(null),masses,0.000001);
    }

}
