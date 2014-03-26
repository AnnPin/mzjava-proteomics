/**
 * Copyright (c) 2010, SIB. All rights reserved.
 *
 * SIB (Swiss Institute of Bioinformatics) - http://www.isb-sib.ch Host -
 * https://sourceforge.net/projects/javaprotlib/
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 * Redistributions of source code must retain the above copyright notice, this
 * list of conditions and the following disclaimer. Redistributions in binary
 * form must reproduce the above copyright notice, this list of conditions and
 * the following disclaimer in the documentation and/or other materials provided
 * with the distribution. Neither the name of the SIB/GENEBIO nor the names of
 * its contributors may be used to endorse or promote products derived from this
 * software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL SIB/GENEBIO BE LIABLE FOR ANY DIRECT,
 * INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
 * (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
 * ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 * (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
 * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */
package org.expasy.mzjava.proteomics.ms.ident;

import static com.google.common.base.Preconditions.checkNotNull;

/**
 * Class that stores the information where a peptide matches to a protein.
 * <p>
 * Has fields for the protein accession, the previous amino acid and the next amino acid.
 * Peptides that are at the N-term or C-term have "-" as the previous or next amino acid.
 *
 * @author Oliver Horlacher
 * @version sqrt -1
 */
public class PeptideProteinMatch {

    private final String accession;
    private final String previousAA;
    private final String nextAA;

    /**
     * Constructor, none of the parameters can be null
     *
     * @param accession the protein accession
     * @param previousAA the previous amino acid if the peptide is at the N-Term of the protein use "-", if the
     *                   previous amino acid is unknown use ""
     * @param nextAA the next amino acid if the peptide is at the C-Term of the protein use "-", if the
     *               next amino acid is unknown use ""
     */
    public PeptideProteinMatch(String accession, String previousAA, String nextAA) {

        checkNotNull(accession);
        checkNotNull(previousAA);
        checkNotNull(nextAA);

        this.accession = accession;
        this.previousAA = previousAA;
        this.nextAA = nextAA;
    }

    /**
     * Returns the protein accession number
     *
     * @return the protein accession number
     */
    public String getAccession() {

        return accession;
    }

    /**
     * Returns true if the peptide in on the N-Term of the protein, false otherwise
     *
     * @return true if the peptide in on the N-Term of the protein, false otherwise
     */
    public boolean isNTerm() {

        return "-".equals(previousAA);
    }

    /**
     * Returns true if the peptide in on the C-Term of the protein, false otherwise
     *
     * @return true if the peptide in on the C-Term of the protein, false otherwise
     */
    public boolean isCTerm() {

        return "-".equals(nextAA);
    }

    /**
     * Returns the amino acid that occurs before the start of the peptide.  If the peptide is
     * N-Term on the protein "-" is returned.
     *
     * @return the amino acid that occurs before the start of the peptide.  If the peptide is
     *         N-Term on the protein "-" is returned.
     */
    public String getPreviousAA() {

        return previousAA;
    }

    /**
     * Returns the amino acid that occurs after the end of the peptide.  If the peptide is
     * C-Term on the protein "-" is returned.
     *
     * @return the amino acid that occurs after the end of the peptide.  If the peptide is
     *         C-Term on the protein "-" is returned.
     */
    public String getNextAA() {

        return nextAA;
    }

    @Override
    public boolean equals(Object o) {

        if (this == o) return true;
        if (o == null || getClass() != o.getClass()) return false;

        PeptideProteinMatch that = (PeptideProteinMatch) o;

        return accession.equals(that.accession) &&
                nextAA.equals(that.nextAA) &&
                previousAA.equals(that.previousAA);
    }

    @Override
    public int hashCode() {

        int result = accession.hashCode();
        result = 31 * result + previousAA.hashCode();
        result = 31 * result + nextAA.hashCode();
        return result;
    }
}
