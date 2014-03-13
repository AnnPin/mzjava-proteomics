package org.expasy.jpl.io.mol.reader;

import com.google.common.base.Preconditions;
import org.expasy.jpl.core.mol.polymer.prot.CallbackReader;
import org.expasy.jpl.core.mol.polymer.prot.Protein;

import java.io.File;
import java.io.IOException;
import java.io.Reader;

/**
 * A CallbackReader backed by a FastaReader
 *
 * @author Oliver Horlacher
 */
public class FastaProteinCallbackReader implements CallbackReader<Protein> {

    private final FastaReader2 reader;

    public FastaProteinCallbackReader(File file) {

        try {
            reader = new FastaReader2(file);
        } catch (IOException e) {

            throw new IllegalStateException(e);
        }
    }

    public FastaProteinCallbackReader(Reader in) {

        this.reader = new FastaReader2(in);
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
