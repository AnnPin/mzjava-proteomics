package org.expasy.mzjava.proteomics.hadoop;

import com.google.common.collect.ArrayListMultimap;
import com.google.common.collect.Multimap;
import org.apache.hadoop.mapreduce.Mapper;
import org.apache.hadoop.mapreduce.Reducer;
import org.expasy.mzjava.core.ms.Tolerance;
import org.expasy.mzjava.core.ms.peaklist.PeakList;
import org.expasy.mzjava.core.ms.peaklist.peakfilter.AbstractMergePeakFilter;
import org.expasy.mzjava.hadoop.io.DefaultSpectrumKey;
import org.expasy.mzjava.proteomics.mol.Peptide;
import org.expasy.mzjava.proteomics.ms.consensus.PeptideConsensusSpectrum;
import org.expasy.mzjava.proteomics.ms.fragment.PeptideFragmenter;
import org.expasy.mzjava.proteomics.ms.spectrum.PeptideSpectrum;
import org.expasy.mzjava.utils.URIBuilder;

import java.io.IOException;
import java.net.URI;

/**
 * @author Oliver Horlacher
 * @version sqrt -1
 */
public class HadoopPaperExample {

    private static class PeptideMapper extends Mapper<DefaultSpectrumKey, PeptideSpectrum, Peptide, PeptideSpectrum> {

        @Override
        protected void map(DefaultSpectrumKey key, PeptideSpectrum value, Context context) throws IOException, InterruptedException {

            context.write(value.getPeptide(), value);
        }
    }

    private static class ConsensusReducer extends Reducer<Peptide, PeptideSpectrum, DefaultSpectrumKey, PeptideConsensusSpectrum> {

        private final Tolerance tolerance;
        private final PeptideFragmenter fragmenter;

        @Override
        protected void reduce(Peptide key, Iterable<PeptideSpectrum> values, Context context) throws IOException, InterruptedException {

            final Multimap<Integer, PeptideSpectrum> chargeMap = ArrayListMultimap.create();

            for(PeptideSpectrum spectrum : values) {

                chargeMap.put(spectrum.getPrecursor().getCharge(), spectrum);
            }

            final URI source = new URIBuilder("org.expasy.mzjava", "hadoop-example").build();
            for () {

                PeptideConsensusSpectrum.Builder2 builder = PeptideConsensusSpectrum.builder(PeakList.Precision.FLOAT, source).
                        setConsensusParameters(0.2, 0.2, AbstractMergePeakFilter.IntensityMode.SUM_INTENSITY)
                        .setAnnotationParameters(tolerance, fragmenter)
                        .setFilterParameters(0.2, 2);

                context.write(new DefaultSpectrumKey(mz, charge), consensus);
            }
        }
    }
}
