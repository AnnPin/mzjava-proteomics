package org.expasy.mzjava.proteomics.ms.cluster;

import org.expasy.mzjava.core.ms.AbsoluteTolerance;
import org.expasy.mzjava.core.ms.spectrasim.NdpSimFunc;
import org.expasy.mzjava.core.ms.spectrasim.SimFunc;
import org.expasy.mzjava.core.ms.peaklist.PeakList;
import org.expasy.mzjava.core.ms.peaklist.PeakAnnotation;

import java.util.*;

/**
 * This clustering algorithm calculates the similarity matrix between the spectra and then the minimum spanning tree
 * (MST) using Kruskal's greedy algorithm. Branches in the MST with similarity smaller than a certain threshold are
 * cut and the largest remaining connected subtree is kept as a (first) cluster. The other subtrees can be obtained by
 * iteration.
 *
 * @author Markus Muller
 * @version 0.0
 */
public class MSTPeakListClusterer<A extends PeakAnnotation, PL extends PeakList<A>> extends AbstractPeakListClusterer<A, PL> {

    protected static class Edge {
        protected int node1;
        protected int node2;
        protected double similarity;

        public Edge(int node1, int node2, double similarity) {

            this.node1 = node1;
            this.node2 = node2;
            this.similarity = similarity;
        }
    }

    /**
     * Class to calculate similarity between spectra
     */
    protected SimFunc<A, A> simFunc;

    /**
     * Branches in minimum spanning tree with similarity smaller than minSimilarity are cut.
     */
    protected double minSimilarity;

    /**
     * Edges ordered by similarity for MST algorithm
     */
    protected PriorityQueue<Edge> orderedEdges;

    /**
     * Comparator used in ordered Edges
     */
    protected Comparator<Edge> comparator;

    /**
     * Component id for each node (used in Krskal's algo
     */
    protected int[] spectraComponents;

    /**
     * All components after clustering
     */
    protected Map<Integer, Integer> componentSize;

    /**
     * Current component
     */
    protected int currentComponent;

    /**
     * Edges of the spanning tree
     */
    protected List<Edge> spanningTree;

    /**
     * All spectra added to cluster
     */
    protected List<PL> allSpectra;

    /**
     * Number of edges stored
     */
    protected int edgeListBufferSize;


    /**
     * Constructor
     *
     * @param minSimilarity           minimal similarity for two spectra
     * @param maxPeakMzDiff           maximum distance between consecutive mz values in same peak group
     * @param maxConsPeakGroupMzWidth maximal allowed mz width for peak group during consensus building
     * @param minCountAbs             only peaks that appear in more than max(minCountAbs,nrSpectra*minCountPercentage) spectra
     *                                are kept in the consensus spectrum
     * @param minCountPercentage      only peaks that appear in more than max(minCountAbs,nrSpectra*minCountPercentage)
     *                                spectra are kept in the consensus spectrum
     */
    public MSTPeakListClusterer(double minSimilarity, double maxPeakMzDiff, double maxConsPeakGroupMzWidth,
                                int minCountAbs, double minCountPercentage) {

        this(minSimilarity, maxPeakMzDiff, maxConsPeakGroupMzWidth, minCountAbs, minCountPercentage, new NdpSimFunc<A, A>(0, new AbsoluteTolerance(maxPeakMzDiff)));
    }

    /**
     * Constructor
     *
     * @param minSimilarity           minimal similarity for two spectra
     * @param maxPeakMzDiff           maximum distance between consecutive mz values in same peak group
     * @param maxConsPeakGroupMzWidth maximal allowed mz width for peak group during consensus building
     * @param minCountAbs             only peaks that appear in more than max(minCountAbs,nrSpectra*minCountPercentage) spectra
     *                                are kept in the consensus spectrum
     * @param minCountPercentage      only peaks that appear in more than max(minCountAbs,nrSpectra*minCountPercentage)
     *                                spectra are kept in the consensus spectrum
     * @param simFunc                 object to calculate the similarity between spectra
     */
    public MSTPeakListClusterer(double minSimilarity, double maxPeakMzDiff, double maxConsPeakGroupMzWidth, int minCountAbs,
                                double minCountPercentage, SimFunc<A, A> simFunc) {

        super(maxPeakMzDiff, maxConsPeakGroupMzWidth, minCountAbs, minCountPercentage);
        this.minSimilarity = minSimilarity;
        currentComponent = -1;
        this.simFunc = simFunc;
        init();
    }

    /**
     * Copy constructor
     *
     * @param cluster another cluster
     */
    public MSTPeakListClusterer(MSTPeakListClusterer<A, PL> cluster) {

        super(cluster);

        if (cluster == null) return;

        this.spanningTree = new ArrayList<Edge>();
        this.spanningTree.addAll(cluster.spanningTree);
        this.allSpectra = new ArrayList<PL>();
        this.allSpectra.addAll(cluster.allSpectra);
        this.componentSize = new HashMap<Integer, Integer>();
        this.componentSize.putAll(cluster.componentSize);
        this.minSimilarity = cluster.minSimilarity;
        this.currentComponent = cluster.currentComponent;
        this.orderedEdges = new PriorityQueue<Edge>();
        this.orderedEdges.addAll(cluster.orderedEdges);
        if (cluster.spectraComponents != null && cluster.spectraComponents.length > 0) {
            this.spectraComponents = Arrays.copyOf(cluster.spectraComponents, cluster.spectraComponents.length);
        }

        this.comparator = new Comparator<Edge>() {
            public int compare(Edge e1, Edge e2) {

                int comp = 0;
                // decreasing order
                if (e1.similarity - e2.similarity < 0.0) comp = 1;
                if (e1.similarity - e2.similarity > 0.0) comp = -1;
                return comp;
            }
        };

        this.edgeListBufferSize = cluster.edgeListBufferSize;
        this.orderedEdges = new PriorityQueue<Edge>(edgeListBufferSize, comparator);
        this.orderedEdges.addAll(cluster.orderedEdges);
    }


    @Override
    public void add(PL aPeakList) {

        if (aPeakList == null) return;

        allSpectra.add(aPeakList);
    }

    @Override
    public void remove(PL aPeakList) {

        if (aPeakList == null) return;

        allSpectra.remove(aPeakList);
        if (!outliers.remove(aPeakList)) {
            clusterMembers.remove(aPeakList);
        }
    }

    /**
     * Cluster spectra, choose largest component and calculate consensus spectrum for this component.
     */
    @Override
    public void cluster() {

        if (allSpectra.size() == 0) return;

        matchAllSpectra();  // calc similarity matrix
        calcMST(); // calc minimum spanning tree
        countMembers();  // get largest component
        calcCompConsensus(); // calc consensus spectrum
    }

    /**
     * Get next largest component and calculate its consensus spectrum
     *
     * @return true if there is another component, false otherwise
     */
    public boolean nextComponent() {

        if (currentComponent < 0) {
            // call cluster() if not yet done and return
            cluster();
            return true;
        }

        componentSize.remove(currentComponent);

        if (componentSize.size() == 0) {
            // if no more clusters left, clear up and return
            clusterMembers.clear();
            outliers.clear();
            consensus = null;

            return false;
        }

        // get largest remaining component or subtree
        int maxCnt = 0;
        int largestComp = currentComponent;
        Set<Integer> keys = componentSize.keySet();
        for (Integer key : keys) {
            int cnt = componentSize.get(key);
            if (cnt > maxCnt) {
                maxCnt = cnt;
                largestComp = key;
            }
        }

        currentComponent = largestComp;

        calcCompConsensus();

        return true;
    }

    public double getMinSimilarity() {

        return minSimilarity;
    }

    public void setMinSimilarity(double minSimilarity) {

        this.minSimilarity = minSimilarity;
    }

    public MSTPeakListClusterer<A, PL> copy() {

        return new MSTPeakListClusterer<A, PL>(this);
    }

    protected void calcMST() {

        if (orderedEdges == null || orderedEdges.size() == 0) return;

        // Kruskal's algo:
        while (orderedEdges.peek() != null) {
            Edge e = orderedEdges.poll();

            if (spectraComponents[e.node1] != spectraComponents[e.node2]) {
                mergeComponents(spectraComponents[e.node1], spectraComponents[e.node2]);
                spanningTree.add(e);
            }
        }
    }

    protected void countMembers() {

        int maxCnt = 0;
        int largestComp = -1;
        componentSize.clear();

        // count members in different components
        for (int comp : spectraComponents) {
            int cnt = 0;
            if (componentSize.containsKey(comp)) {
                cnt = componentSize.get(comp);
            }
            cnt++;
            if (cnt > maxCnt) {
                maxCnt = cnt;
                largestComp = comp;
            }
            componentSize.put(comp, cnt);
        }

        currentComponent = largestComp;
    }

    protected void calcCompConsensus() {

        clusterMembers.clear();
        outliers.clear();

        // loop over all spectra and ..
        for (int i = 0; i < spectraComponents.length; i++) {

            int comp = spectraComponents[i];
            if (comp == currentComponent) {

                // add them to cluster if they are in current component or subtree
                clusterMembers.add(allSpectra.get(i));
            } else {
                // add them to outliers otherwise
                outliers.add(allSpectra.get(i));
            }
        }

        // Build peak merger object
        consensus = buildConsensus(clusterMembers, maxConsPeakGroupMzWidth, minCountAbs, minCountPercentage);
    }

    protected void mergeComponents(int comp1, int comp2) {

        for (int i = 0; i < spectraComponents.length; i++) {
            if (spectraComponents[i] == comp2) spectraComponents[i] = comp1;
        }
    }

    protected void matchAllSpectra() {

        int nr = allSpectra.size();

        if ((nr * (nr - 1)) / 2 > edgeListBufferSize) {
            // Allocate new PriorityQueue if original size is not enough (+1 in case nr = 0 or 1)
            orderedEdges = new PriorityQueue<Edge>((nr * (nr - 1)) / 2 + 1, comparator);
        }

        spectraComponents = new int[nr];

        // loop over all spectrum pairs
        for (int i = 0; i < nr; i++) {
            PeakList<A> peakList1 = allSpectra.get(i);
            for (int j = 0; j < i; j++) {
                PeakList<A> peakList2 = allSpectra.get(j);
                double sim = simFunc.calcSimilarity(peakList1, peakList2);
                // add edge if similarity above threshold
                if (sim > minSimilarity) {
                    orderedEdges.offer(new Edge(i, j, sim));
                }
            }
            spectraComponents[i] = i;
        }
    }

    protected void init() {

        spanningTree = new ArrayList<Edge>();
        allSpectra = new ArrayList<PL>();
        componentSize = new HashMap<Integer, Integer>();
        consensus = null;

        comparator = new Comparator<Edge>() {
            public int compare(Edge e1, Edge e2) {

                int comp = 0;
                // decreasing order
                if (e1.similarity - e2.similarity < 0.0) comp = 1;
                if (e1.similarity - e2.similarity > 0.0) comp = -1;
                return comp;
            }
        };

        edgeListBufferSize = 10000;
        orderedEdges = new PriorityQueue<Edge>(edgeListBufferSize, comparator);
    }

    /**
     * Returns similarity matrix corresponding to the ordered list of spectra returned by getOrderedSpectra().
     * The similarities are calculated by the SimFunc<> member object.
     *
     * @return similarity matrix
     */
    public double[][] getOrderedSimMatrix() {

        List<PeakList<A>> orderedSpectra = getOrderedSpectra();
        int nr = orderedSpectra.size();
        double[][] simMat = new double[nr][nr];
        for (int i = 0; i < nr; i++) {
            PeakList<A> peakList1 = orderedSpectra.get(i);
            simMat[i][i] = simFunc.calcSimilarity(peakList1, peakList1);
            for (int j = 0; j < i; j++) {
                PeakList<A> peakList2 = orderedSpectra.get(j);
                simMat[i][j] = simFunc.calcSimilarity(peakList1, peakList2);
                simMat[j][i] = simMat[i][j];
            }
            spectraComponents[i] = i;
        }

        return simMat;
    }

    /**
     * Returns ordered list of spectra. Spectra are ordered as they are encountered during parsing of the MST.
     * Spectra of the same cluster appear one after the other, followed by spectra of different clusters.
     *
     * @return ordered list of spectra
     */
    public List<PeakList<A>> getOrderedSpectra() {

        List<PeakList<A>> orderedSpectra = new ArrayList<PeakList<A>>();

        for (Edge e : spanningTree) {
            PeakList<A> spectrum1 = allSpectra.get(e.node1);
            PeakList<A> spectrum2 = allSpectra.get(e.node2);
            if (!orderedSpectra.contains(spectrum1)) {
                orderedSpectra.add(spectrum1);
            }
            if (!orderedSpectra.contains(spectrum2)) {
                orderedSpectra.add(spectrum2);
            }
        }

        return orderedSpectra;
    }
}
