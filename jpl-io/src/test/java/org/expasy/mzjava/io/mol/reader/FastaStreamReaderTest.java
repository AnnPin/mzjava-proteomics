package org.expasy.mzjava.io.mol.reader;

import com.google.common.collect.Lists;
import org.expasy.mzjava.core.mol.polymer.prot.CallbackReader;
import org.expasy.mzjava.core.mol.polymer.prot.Protein;
import org.junit.Assert;
import org.junit.Test;

import java.io.IOException;
import java.io.StringReader;
import java.util.List;

/**
 * @author fnikitin
 * Date: 1/13/14
 */
public class FastaStreamReaderTest {

    @Test
    public void test() throws IOException {

        String fastaContent = ">sp|P61981|1433G_HUMAN 14-3-3 protein gamma OS=Homo sapiens GN=YWHAG PE=1 SV=2\n" +
                "MVDREQLVQKARLAEQAERYDDMAAAMKSVTELNEALSNEERNLLSVAYKNVVGARRSSW\n" +
                "RVISSIEQKTSADGNEKKMEMVRAYREKIEKELETVCRDVLNLLDNFLIKNCNETQHESK\n" +
                "VFYLKMKGDYYRYLAEVATGEKRVGVVESSEKSYSEAHEISKEHMQPTHPIRLGLALNYS\n" +
                "VFYYEIQNAPEQACHLAKTAFDDAIAELDTLNEDSYKDSTLIMQLLRDNLTLWTSDQZDD\n" +
                "EGGETNN\n";

        CallbackReader proteinReader = new FastaProteinCallbackReader(new StringReader(fastaContent));

        StoreReadHandler handler = new StoreReadHandler();
        proteinReader.read(handler);

        List<Protein> proteins = handler.getProteins();

        Assert.assertEquals(1, proteins.size());
        Assert.assertEquals("MVDREQLVQKARLAEQAERYDDMAAAMKSVTELNEALSNEERNLLSVAYKNVVGARRSSW" +
                "RVISSIEQKTSADGNEKKMEMVRAYREKIEKELETVCRDVLNLLDNFLIKNCNETQHESK" +
                "VFYLKMKGDYYRYLAEVATGEKRVGVVESSEKSYSEAHEISKEHMQPTHPIRLGLALNYS" +
                "VFYYEIQNAPEQACHLAKTAFDDAIAELDTLNEDSYKDSTLIMQLLRDNLTLWTSDQZDD" +
                "EGGETNN", proteins.get(0).toString());
        Assert.assertEquals("P61981", proteins.get(0).getAccessionId());
    }

    private static class StoreReadHandler implements CallbackReader.Callback<Protein> {

        private final List<Protein> proteins;

        StoreReadHandler() {

            proteins = Lists.newArrayList();
        }

        @Override
        public void proteinRead(Protein protein) {

            proteins.add(protein);
        }

        private List<Protein> getProteins() {

            return proteins;
        }
    }
}
