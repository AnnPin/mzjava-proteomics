package org.expasy.mzjava.proteomics.hadoop;

import com.google.common.collect.ArrayListMultimap;
import com.google.common.collect.Multimap;
import org.apache.hadoop.mapreduce.Mapper;
import org.apache.hadoop.mapreduce.Reducer;
import org.expasy.mzjava.core.ms.AbsoluteTolerance;
import org.expasy.mzjava.core.ms.Tolerance;
import org.expasy.mzjava.core.ms.peaklist.PeakList;
import org.expasy.mzjava.core.ms.spectrum.IonType;
import org.expasy.mzjava.hadoop.io.SpectrumKey;
import org.expasy.mzjava.proteomics.mol.Peptide;
import org.expasy.mzjava.proteomics.ms.consensus.PeptideConsensusSpectrum;
import org.expasy.mzjava.proteomics.ms.fragment.PeptideFragmenter;
import org.expasy.mzjava.proteomics.ms.spectrum.PeptideSpectrum;
import org.expasy.mzjava.utils.URIBuilder;

import java.io.IOException;
import java.net.URI;
import java.util.Collections;
import java.util.EnumSet;

import static org.expasy.mzjava.core.ms.peaklist.PeakList.Precision.FLOAT;
import static org.expasy.mzjava.core.ms.peaklist.peakfilter.AbstractMergePeakFilter.IntensityMode.SUM_INTENSITY;

/**
 * @author Oliver Horlacher
 * @version sqrt -1
 */
public class HadoopPaperExampleRecipe {

    public class PeptideMapper extends Mapper<SpectrumKey, PeptideSpectrum, Peptide, PeptideSpectrum> {

        @Override
        protected void map(SpectrumKey key, PeptideSpectrum value, Context context) throws IOException, InterruptedException {

            context.write(value.getPeptide(), value);
        }
    }

    public class ConsensusReducer extends Reducer<Peptide, PeptideSpectrum, SpectrumKey, PeptideConsensusSpectrum> {

        private Tolerance tolerance;
        private PeptideFragmenter fragmenter;

        @Override
        protected void setup(Context context) throws IOException, InterruptedException {

            super.setup(context);

            tolerance = new AbsoluteTolerance(0.4);
            fragmenter = new PeptideFragmenter(EnumSet.of(IonType.b, IonType.y), FLOAT);
        }

        @Override
        protected void reduce(Peptide peptide, Iterable<PeptideSpectrum> values, Context context) throws IOException, InterruptedException {

            final Multimap<Integer, PeakList> chargeMap = ArrayListMultimap.create();

            for(PeptideSpectrum spectrum : values) {

                chargeMap.put(spectrum.getPrecursor().getCharge(), spectrum);
            }

            final URI source = new URIBuilder("org.expasy.mzjava", "hadoop-example").build();
            for (Integer charge : chargeMap.keySet()) {

                final PeptideConsensusSpectrum consensus = PeptideConsensusSpectrum.builder(FLOAT, source)
                        .setConsensusParameters(0.2, 0.2, SUM_INTENSITY)
                        .setAnnotationParameters(tolerance, fragmenter)
                        .setFilterParameters(0.2, 2)
                        .buildConsensus(charge, peptide, chargeMap.get(charge), Collections.<String>emptySet());

                double mz = peptide.calculateMz(charge);
                context.write(new SpectrumKey(mz, charge), consensus);
            }
        }
    }

    // Hadoop needs to be configured to use the MzJava serialization by adding
    // org.expasy.mzjava.hadoop.io.MzJavaSerialization to the io.serializations property in the configuration.
}