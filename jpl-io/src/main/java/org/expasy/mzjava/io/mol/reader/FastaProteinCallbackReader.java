package org.expasy.mzjava.io.mol.reader;

import com.google.common.base.Preconditions;
import org.expasy.mzjava.core.mol.polymer.prot.CallbackReader;
import org.expasy.mzjava.core.mol.polymer.prot.Protein;

import java.io.File;
import java.io.IOException;
import java.io.Reader;

/**
 * A CallbackReader backed by a FastaReader
 *
 * @author Oliver Horlacher
 */
public class FastaProteinCallbackReader implements CallbackReader<Protein> {

    private final FastaReader reader;

    public FastaProteinCallbackReader(File file) {

        try {
            reader = new FastaReader(file);
        } catch (IOException e) {

            throw new IllegalStateException(e);
        }
    }

    public FastaProteinCallbackReader(Reader in) {

        this.reader = new FastaReader(in);
    }

    @Override
    public void read(Callback<Protein> cb) throws IOException {

        Preconditions.checkNotNull(cb);

        while(reader.hasNext()) {

            cb.proteinRead(reader.next());
        }

        reader.close();
    }
}
