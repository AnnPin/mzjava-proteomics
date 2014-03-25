package org.expasy.mzjava.proteomics.ms.cluster;

import cern.jet.random.Binomial;
import cern.jet.random.Uniform;
import cern.jet.random.engine.MersenneTwister;
import cern.jet.random.sampling.RandomSampler;
import org.expasy.mzjava.core.ms.spectrum.DoublePeakList;
import org.expasy.mzjava.core.ms.spectrum.PeakList;
import org.expasy.mzjava.core.ms.spectrum.annot.PeakAnnotation;
import org.expasy.mzjava.core.ms.spectrum.annot.PepLibPeakAnnotation;
import org.junit.Assert;
import org.junit.Test;

import java.util.ArrayList;
import java.util.List;
import java.util.PriorityQueue;

/**
 * @author Markus Muller
 * @version 0.0
 */
public class MSTPeakListClusterTest /*extends TestCase*/ {
	double[] masses =
			new double[]{995.465, 997.549, 1002.213, 1009.445, 1012.809, 1015.269, 1023.958, 1024.746, 1032.158, 1038.543,
					1049.680, 1055.237, 1056.236, 1061.347, 1063.269, 1069.886, 1074.268, 1075.122, 1080.235, 1088.610,
					1094.540, 1096.541, 1102.804, 1107.303, 1112.495, 1117.861, 1120.826, 1125.643, 1129.048, 1136.221,
					1138.760, 1141.752, 1149.159, 1154.643, 1167.231, 1168.390, 1172.392, 1177.803, 1185.206, 1191.259,
					1192.455, 1199.366, 1209.212, 1210.209, 1216.670};
	double[] intensities =
			new double[]{18.288, 10.924, 6.442, 17.300, 17.788, 18.947, 21.898, 11.378, 22.440, 10.302,
					50.827, 17.054, 22.280, 11.892, 7.995, 10.341, 215.683, 88.473, 18.228, 13.208,
					3.964, 5.049, 2.980, 1.780, 13.860, 5.808, 5.583, 2.364, 1.033, 13.762,
					21.549, 5.541, 14.566, 19.965, 239.495, 40.558, 21.821, 9.397, 1820.518, 630.056,
					23.832, 3.843, 6.159, 383.467, 58.726};

	PeakList<PeakAnnotation> expPeakList;
	PeakList<PepLibPeakAnnotation> mergedPeakList;
	MSTPeakListClusterer<PeakAnnotation, PeakList<PeakAnnotation>> cluster;

	@Test
	public void testAdd() throws Exception {

		cluster = new MSTPeakListClusterer<PeakAnnotation, PeakList<PeakAnnotation>>(0.5, 0.3, 0.3, 2, 0.2);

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

		Assert.assertTrue(cluster.size() == 3);

		mergedPeakList = cluster.getConsensus();
		Assert.assertArrayEquals(mergedPeakList.getMzs(null), masses, 0.000001);
	}

	@Test
	public void testRemove() throws Exception {
		cluster = new MSTPeakListClusterer<PeakAnnotation, PeakList<PeakAnnotation>>(0.5, 0.3, 0.3, 1, 0.2);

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

		Assert.assertTrue(cluster.size() == 2);

		cluster.remove(expPeakList);
		cluster.cluster();

		Assert.assertTrue(cluster.size() == 1);

		mergedPeakList = cluster.getConsensus();
		Assert.assertArrayEquals(mergedPeakList.getMzs(null), masses, 0.000001);
	}

	@Test
	public void testCluster() throws Exception {
		double[] masses0 = new double[masses.length];
		double[] masses1 = new double[masses.length];
		double[] masses2 = new double[masses.length];
		double[] masses3 = new double[masses.length];

		MersenneTwister rd = new MersenneTwister();
		Uniform urd = new Uniform(-0.01, 0.01, rd);
		for (int i = 0; i < masses.length; i++) {
			masses0[i] = masses[i] + urd.nextDouble();
			masses1[i] = masses[i] + urd.nextDouble();
			masses2[i] = masses[i] + 20.0;
			masses3[i] = masses[i] - 20.0;
		}

		cluster = new MSTPeakListClusterer<PeakAnnotation, PeakList<PeakAnnotation>>(0.5, 0.2, 0.3, 2, 0.2);

		PeakList<PeakAnnotation> expPeakList1 = new DoublePeakList<PeakAnnotation>();
		expPeakList1.addSorted(masses, intensities, masses.length);
		cluster.add(expPeakList1);

		PeakList<PeakAnnotation> expPeakList2 = new DoublePeakList<PeakAnnotation>();
		expPeakList2.addSorted(masses0, intensities, masses.length);
		cluster.add(expPeakList2);

		PeakList<PeakAnnotation> expPeakList3 = new DoublePeakList<PeakAnnotation>();
		expPeakList3.addSorted(masses1, intensities, masses.length);
		cluster.add(expPeakList3);

		PeakList<PeakAnnotation> expPeakList4 = new DoublePeakList<PeakAnnotation>();
		expPeakList4.addSorted(masses2, intensities, masses.length);
		cluster.add(expPeakList4);

		PeakList<PeakAnnotation> expPeakList5 = new DoublePeakList<PeakAnnotation>();
		expPeakList5.addSorted(masses3, intensities, masses.length);
		cluster.add(expPeakList5);


		cluster.cluster();

		Assert.assertEquals(3, cluster.size());

		mergedPeakList = cluster.getConsensus();
		Assert.assertArrayEquals(masses, mergedPeakList.getMzs(null), 0.01);

		List<PeakList<PeakAnnotation>> orderedSpectra = cluster.getOrderedSpectra();
		Assert.assertEquals(3, orderedSpectra.size());
		Assert.assertTrue(orderedSpectra.contains(expPeakList1));
		Assert.assertTrue(orderedSpectra.contains(expPeakList2));
		Assert.assertTrue(orderedSpectra.contains(expPeakList3));
		Assert.assertFalse(orderedSpectra.contains(expPeakList4));
		Assert.assertFalse(orderedSpectra.contains(expPeakList5));
		cluster.clean();

		cluster = new MSTPeakListClusterer<PeakAnnotation, PeakList<PeakAnnotation>>(0.0, 0.2, 0.3, 2, 0.2);
		cluster.add(expPeakList1);
		cluster.add(expPeakList2);
		cluster.add(expPeakList3);
		cluster.add(expPeakList4);
		cluster.add(expPeakList5);

		cluster.cluster();
		orderedSpectra = cluster.getOrderedSpectra();
		Assert.assertEquals(5, orderedSpectra.size());
		ArrayList<PeakList<? extends PeakAnnotation>> firstCluster = new ArrayList<PeakList<? extends PeakAnnotation>>();
		firstCluster.add(expPeakList1);
		firstCluster.add(expPeakList2);
		firstCluster.add(expPeakList3);
		Assert.assertTrue(firstCluster.contains(orderedSpectra.get(0)));
		Assert.assertTrue(firstCluster.contains(orderedSpectra.get(1)));
		Assert.assertTrue(firstCluster.contains(orderedSpectra.get(2)));
		Assert.assertTrue(orderedSpectra.get(3) == expPeakList4 || orderedSpectra.get(3) == expPeakList5);
		Assert.assertTrue(orderedSpectra.get(4) == expPeakList4 || orderedSpectra.get(4) == expPeakList5);

		double[][] simMat = cluster.getOrderedSimMatrix();
		Assert.assertTrue(simMat[0][1] > 0.99);
		Assert.assertTrue(simMat[0][2] > 0.99);
		Assert.assertTrue(simMat[2][1] > 0.99);
		Assert.assertTrue(simMat[3][0] < 0.01);
		Assert.assertTrue(simMat[3][1] < 0.01);
		Assert.assertTrue(simMat[3][2] < 0.01);
		Assert.assertTrue(simMat[3][4] < 0.01);
		Assert.assertTrue(simMat[4][0] < 0.01);
		Assert.assertTrue(simMat[4][1] < 0.01);
		Assert.assertTrue(simMat[4][2] < 0.01);
		Assert.assertTrue(simMat[4][3] < 0.01);
	}

	@Test
	public void testCluster2() throws Exception {
		// test large cluster of 100 spectra with 2 outliers
		cluster = new MSTPeakListClusterer<PeakAnnotation, PeakList<PeakAnnotation>>(0.3, 0.3, 0.3, 2, 0.2);

		expPeakList = new DoublePeakList<PeakAnnotation>();
		expPeakList.addSorted(masses, intensities, masses.length);
		cluster.add(expPeakList);
		PeakList<PeakAnnotation> clusterPl = expPeakList;

		// sample 100 spectra and add noise
		long[] idx = new long[masses.length];
		double[] massBuf = new double[masses.length];
		double[] intBuf = new double[masses.length];
		MersenneTwister rd = new MersenneTwister();
		Binomial brd = new Binomial(masses.length, 0.8, rd);
		Uniform nrd = new Uniform(-0.3, 0.3, rd);
		int[] idxCnt = new int[masses.length];
		for (int i = 0; i < 100; i++) {
			int nrIdx = brd.nextInt();
			RandomSampler.sample(nrIdx, masses.length, nrIdx, 0, idx, 0, rd);
			for (int j = 0; j < nrIdx; j++) {
				int k = (int) idx[j];
				massBuf[j] = masses[k] + nrd.nextDouble();
				intBuf[j] = intensities[k] * (1.0 + nrd.nextDouble());
				idxCnt[k]++;
			}

			expPeakList = new DoublePeakList<PeakAnnotation>();
			expPeakList.addSorted(massBuf, intBuf, nrIdx);
			cluster.add(expPeakList);
		}

		// add outliers
		double[] masses2 = new double[masses.length];
		double[] masses3 = new double[masses.length];

		for (int i = 0; i < masses.length; i++) {
			masses2[i] = masses[i] + 20.0;
			masses3[i] = masses[i] - 20.0;
		}

		expPeakList = new DoublePeakList<PeakAnnotation>();
		expPeakList.addSorted(masses2, intensities, masses.length);
		cluster.add(expPeakList);

		expPeakList = new DoublePeakList<PeakAnnotation>();
		expPeakList.addSorted(masses3, intensities, masses.length);
		cluster.add(expPeakList);
		PeakList<PeakAnnotation> outlierPl = expPeakList;

		cluster.cluster();
		Assert.assertTrue(cluster.getOutliers().size() >= 2);
		Assert.assertTrue(cluster.getClusterMembers().size() >= 80);
		Assert.assertTrue(cluster.getClusterMembers().size() + cluster.getOutliers().size() == 103);
		Assert.assertFalse(cluster.isIncluded(outlierPl));
		Assert.assertTrue(cluster.isIncluded(clusterPl));

		cluster.clean();

		mergedPeakList = cluster.getConsensus();
		final double[] ms = mergedPeakList.getMzs(null);
		final double[] ints = mergedPeakList.getIntensities(null);

		Assert.assertTrue(ms.length == masses.length);
		for (int i = 0; i < masses.length; i++) {
			Assert.assertEquals(masses[i], ms[i], 0.1);
			Assert.assertEquals(intensities[i], ints[i], intensities[i] * 0.31);
		}
	}

	@Test
	public void testCluster3() throws Exception {
		// test several large clusters

		cluster = new MSTPeakListClusterer<PeakAnnotation, PeakList<PeakAnnotation>>(0.8, 0.3, 0.6, 2, 0.2);

		Assert.assertTrue(cluster.getMinSimilarity() == 0.8);
		Assert.assertTrue(cluster.getMaxPeakMzDiff() == 0.3);
		Assert.assertTrue(cluster.getMaxConsPeakGroupMzWidth() == 0.6);
		Assert.assertTrue(cluster.getMinCountAbs() == 2);
		Assert.assertTrue(cluster.getMinCountPercentage() == 0.2);

		expPeakList = new DoublePeakList<PeakAnnotation>();

		int nrClusters = 5;
		double[][] m = new double[nrClusters][masses.length];
		for (int i = 0; i < nrClusters; i++) {
			m[i] = new double[masses.length];
			for (int j = 0; j < masses.length; j++) {
				m[i][j] = masses[j] + i * 5.0;
			}
		}

		// create spectra sampled from templates with noise
		int nrSpectraPerCluster = 20;
		long[] idx = new long[masses.length];
		double[] massBuf = new double[masses.length];
		double[] intBuf = new double[masses.length];
		MersenneTwister rd = new MersenneTwister();
		Binomial brd = new Binomial(masses.length, 0.95, rd);
		Uniform nrd = new Uniform(-0.1, 0.1, rd);
		int[] idxCnt = new int[masses.length];
		for (int k = 0; k < nrClusters; k++) {
			for (int i = 0; i < nrSpectraPerCluster; i++) {
				int nrIdx = brd.nextInt();
				RandomSampler.sample(nrIdx, masses.length, nrIdx, 0, idx, 0, rd);
				for (int j = 0; j < nrIdx; j++) {
					int ix = (int) idx[j];
					massBuf[j] = m[k][ix] + nrd.nextDouble();
					intBuf[j] = intensities[ix] * (1.0 + nrd.nextDouble());
					idxCnt[ix]++;
				}

				expPeakList = new DoublePeakList<PeakAnnotation>();
				expPeakList.addSorted(massBuf, intBuf, nrIdx);
				cluster.add(expPeakList);
			}
		}

		// iterate over all clusters
		int cnt = 0;
		while (cluster.nextComponent()) {
			if (cluster.size() > nrSpectraPerCluster / 2) cnt++;
		}
		Assert.assertTrue(cnt == nrClusters);
	}

	@Test
	public void testMSTAlgo() {
		// test minimal spanning tree algorithm
		// Example from 'Introduction to algorithms' by Corman, Leiserson, Rivest, and Stein. Figure 23.4
		cluster = new MSTPeakListClusterer<PeakAnnotation, PeakList<PeakAnnotation>>(0.5, 0.3, 0.3, 2, 0.2);
		cluster.setMinSimilarity(0.0);

		// first simulate what is done i cluster.matchAllSpectra()
		int nr = 9;
		cluster.orderedEdges = new PriorityQueue<MSTPeakListClusterer.Edge>((nr * (nr - 1)) / 2, cluster.comparator);
		cluster.spectraComponents = new int[nr];

		for (int i = 0; i < nr; i++) {
			cluster.spectraComponents[i] = i;
		}

		MSTPeakListClusterer.Edge e1_2 = new MSTPeakListClusterer.Edge(0, 1, 1.0 / 4.0);
		cluster.orderedEdges.offer(e1_2);
		MSTPeakListClusterer.Edge e2_3 = new MSTPeakListClusterer.Edge(1, 2, 1.0 / 8.0);
		cluster.orderedEdges.offer(e2_3);
		MSTPeakListClusterer.Edge e3_4 = new MSTPeakListClusterer.Edge(2, 3, 1.0 / 7.0);
		cluster.orderedEdges.offer(e3_4);
		MSTPeakListClusterer.Edge e4_5 = new MSTPeakListClusterer.Edge(3, 4, 1.0 / 9.0);
		cluster.orderedEdges.offer(e4_5);
		MSTPeakListClusterer.Edge e5_6 = new MSTPeakListClusterer.Edge(4, 5, 1.0 / 10.0);
		cluster.orderedEdges.offer(e5_6);
		MSTPeakListClusterer.Edge e6_7 = new MSTPeakListClusterer.Edge(5, 6, 1.0 / 2.0);
		cluster.orderedEdges.offer(e6_7);
		MSTPeakListClusterer.Edge e7_8 = new MSTPeakListClusterer.Edge(6, 7, 1.0 / 1.0);
		cluster.orderedEdges.offer(e7_8);
		MSTPeakListClusterer.Edge e8_9 = new MSTPeakListClusterer.Edge(7, 8, 1.0 / 7.0);
		cluster.orderedEdges.offer(e8_9);
		MSTPeakListClusterer.Edge e1_9 = new MSTPeakListClusterer.Edge(0, 8, 1.0 / 8.0);
		cluster.orderedEdges.offer(e1_9);
		MSTPeakListClusterer.Edge e2_8 = new MSTPeakListClusterer.Edge(1, 7, 1.0 / 11.0);
		cluster.orderedEdges.offer(e2_8);
		MSTPeakListClusterer.Edge e3_9 = new MSTPeakListClusterer.Edge(2, 8, 1.0 / 2.0);
		cluster.orderedEdges.offer(e3_9);
		MSTPeakListClusterer.Edge e3_6 = new MSTPeakListClusterer.Edge(2, 5, 1.0 / 4.0);
		cluster.orderedEdges.offer(e3_6);
		MSTPeakListClusterer.Edge e4_6 = new MSTPeakListClusterer.Edge(3, 5, 1.0 / 14.0);
		cluster.orderedEdges.offer(e4_6);
		MSTPeakListClusterer.Edge e7_9 = new MSTPeakListClusterer.Edge(6, 8, 1.0 / 6.0);
		cluster.orderedEdges.offer(e7_9);

		cluster.calcMST();
		cluster.countMembers();

		Assert.assertTrue(cluster.componentSize.size() == 1);

		Assert.assertTrue(cluster.spanningTree.size() == 8);

		Assert.assertTrue(cluster.spanningTree.get(0) == e7_8);
		Assert.assertTrue(cluster.spanningTree.get(1) == e3_9);
		Assert.assertTrue(cluster.spanningTree.get(2) == e6_7);
		Assert.assertTrue(cluster.spanningTree.get(3) == e3_6);
		Assert.assertTrue(cluster.spanningTree.get(4) == e1_2);
		Assert.assertTrue(cluster.spanningTree.get(5) == e3_4);
		Assert.assertTrue(cluster.spanningTree.get(6) == e1_9);
		Assert.assertTrue(cluster.spanningTree.get(7) == e4_5);

		Assert.assertFalse(cluster.spanningTree.contains(e2_3));
		Assert.assertFalse(cluster.spanningTree.contains(e2_8));
		Assert.assertFalse(cluster.spanningTree.contains(e8_9));
		Assert.assertFalse(cluster.spanningTree.contains(e7_9));
		Assert.assertFalse(cluster.spanningTree.contains(e4_6));
		Assert.assertFalse(cluster.spanningTree.contains(e5_6));

	}

	@Test
	public void testMisc() throws Exception {

		cluster = new MSTPeakListClusterer<PeakAnnotation, PeakList<PeakAnnotation>>(0.5, 0.3, 0.3, 2, 0.2);
		cluster.cluster();
		cluster = cluster.copy();
		cluster = new MSTPeakListClusterer<PeakAnnotation, PeakList<PeakAnnotation>>(cluster);

		cluster = new MSTPeakListClusterer<PeakAnnotation, PeakList<PeakAnnotation>>(0.5, 0.3, 0.3, 2, 0.2);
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
		cluster = new MSTPeakListClusterer<PeakAnnotation, PeakList<PeakAnnotation>>(cluster);

		Assert.assertTrue(cluster.size() == 3);
		mergedPeakList = cluster.getConsensus();
		Assert.assertArrayEquals(mergedPeakList.getMzs(null), masses, 0.000001);

		cluster = new MSTPeakListClusterer<PeakAnnotation, PeakList<PeakAnnotation>>(cluster);

		Assert.assertTrue(cluster.size() == 3);
		mergedPeakList = cluster.getConsensus();
		Assert.assertArrayEquals(mergedPeakList.getMzs(null), masses, 0.000001);
	}


	//TODO: find a way to input mgf data without using reader (avoiding circling dependences with mzjava-io)
	/*
	@Test
	public void testFredsMGF() throws Exception {
		MgfReader reader = new MgfReader(new File("C:\\Users\\Markus\\data\\spectraToCluster.mgf"), PeakList.Precision.DOUBLE);

		MsnSpectrum<SpectrumMetaData> spectrum;
		List<List<SpectrumMetaData>> metaData = null;
		double delta = 0.000001;

		MSTPeakListClusterer clusterer =
				new MSTPeakListClusterer<LibraryPeakAnnotation>(0.5, 0.3, 0.3, 1, 0.2);

		//Spectrum 0
		while (reader.hasNext()) {
			spectrum = reader.next();
			clusterer.add(spectrum);
		}

		clusterer.cluster();

		List<PeakList> consensi = clusterer.calcCompConsensi(metaData);

		Assert.assertTrue(consensi.size() == 5);
	} */
}
