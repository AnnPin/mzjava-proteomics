package org.expasy.mzjava.proteomics.ms.spectrum;

import org.expasy.mzjava.utils.URIBuilder;
import org.expasy.mzjava.proteomics.mol.Peptide;
import org.expasy.mzjava.core.ms.spectrum.Spectrum;

import java.net.URI;
import java.util.*;

import static com.google.common.base.Preconditions.checkNotNull;

/**
 * @author Oliver Horlacher
 * @version 1.0
 */
public class LibrarySpectrum extends Spectrum<PepLibPeakAnnotation> {

    public enum Status {UNKNOWN, SINGLETON, NORMAL, INQUORATE_UNCONFIRMED, CONFLICTING_ID, IMPURE, DECOY}

    private final Peptide peptide;
    private final List<String> proteinAccessionNumbers = new ArrayList<String>();

    private Set<UUID> spectraIds = new HashSet<UUID>();
    private URI spectrumSource = URIBuilder.UNDEFINED_URI;
    private String comment = "";
    private Status status = Status.UNKNOWN;

    /**
     * Construct a LibrarySpectrum for the <code>peptide</code>
     *
     * @param peptide the peptide
     */
    public LibrarySpectrum(Peptide peptide) {

        this(peptide, 0, Precision.DOUBLE);
    }

    /**
     * Construct a Spectrum that has a precision of <code>precision</code>
     *
     * @param peptide the peptide
     * @param precision the precision
     */
    public LibrarySpectrum(Peptide peptide, Precision precision) {

        this(peptide, 0, precision);
    }

    /**
     * Construct a Spectrum that has an initial capacity of <code>initialCapacity</code> and a precision
     * of <code>precision</code>
     *
     * @param peptide the peptide
     * @param initialCapacity the initial capacity
     * @param precision the precision
     */
    public LibrarySpectrum(Peptide peptide, int initialCapacity, Precision precision) {

        super(initialCapacity, precision);

        checkNotNull(peptide);

        this.peptide = peptide;

        setMsLevel(2);
    }

    /**
     * Copy constructor
     *
     * @param src the LibrarySpectrum to copy
     */
    public LibrarySpectrum(LibrarySpectrum src) {

        super(src);

        peptide = src.peptide.copy();
        this.comment = src.comment;
        this.spectraIds = new HashSet<UUID>(src.spectraIds);
        this.status = src.status;
        this.spectrumSource = src.spectrumSource;
    }

    @Override
    public boolean equals(Object o) {

        if (this == o) return true;
        if (!(o instanceof LibrarySpectrum)) return false;
        if (!super.equals(o)) return false;

        LibrarySpectrum that = (LibrarySpectrum) o;

        return !(peptide != null ? !peptide.equals(that.peptide) : that.peptide != null);

    }

    @Override
    public int hashCode() {

        int result = super.hashCode();
        result = 31 * result + (peptide != null ? peptide.hashCode() : 0);
        return result;
    }

    @Override
    public LibrarySpectrum copy() {

        return new LibrarySpectrum(this);
    }

    /**
     * Return the peptide
     *
     * @return the peptide
     */
    public Peptide getPeptide() {

        return peptide;
    }

    /**
     * Add a protein accession number to the accession number list of this LibrarySpectrum
     *
     * @param acc the protein accession number
     */
    public void addProteinAccessionNumbers(String... acc) {

        Collections.addAll(proteinAccessionNumbers, acc);
    }

    /**
     * Add all the accession numbers from <code>accessionNumbers</code> to the accession number list of this
     * LibrarySpectrum
     *
     * @param accessionNumbers the collection containing the accession numbers to add
     */
    public void addProteinAccessionNumbers(Collection<String> accessionNumbers) {

        proteinAccessionNumbers.addAll(accessionNumbers);
    }

    /**
     * Clear the accession number list
     */
    public void clearProteinAccessionNumber() {

        proteinAccessionNumbers.clear();
    }

    /**
     * Return an unmodifiable list containing the protein accession numbers associated with the peptide
     * tha this LibrarySpectrum represents.
     *
     * @return an unmodifiable list containing the protein accession numbers associated with the peptide
     * tha this LibrarySpectrum represents
     */
    public List<String> getProteinAccessionNumbers() {

        return Collections.unmodifiableList(proteinAccessionNumbers);
    }

    @Override
    public String toString() {

        return "LibrarySpectrum{" +
                "peptide=" + peptide +
                " precursor=" + getPrecursor() +
                '}';
    }

    /**
     * Set the status
     *
     * @param status the status
     */
    public void setStatus(Status status) {

        this.status = status;
    }

    /**
     * Return the comment
     *
     * @return the comment
     */
    public String getComment() {

        return comment;
    }

    /**
     * Add the Id of a spectrum that is a member of this library spectrum
     *
     * @param spectraId the id to add
     */
    public void addSpectraId(UUID spectraId) {

        spectraIds.add(spectraId);
    }

    /**
     * Add all ids from <code>spectraIds</code> to the list of member spectrum ids to this
     * LibrarySpectrum
     *
     * @param spectraIds the collection containing the ids to add
     */
    public void addSpectraIds(Collection<UUID> spectraIds) {

        this.spectraIds.addAll(spectraIds);
    }

    /**
     * Return an unmodifiable list containing the id's of the spectra that were used to construct
     * this LibrarySpectrum.
     *
     * @return an unmodifiable list containing the id's of the spectra that were used to construct
     * this LibrarySpectrum
     */
    public Set<UUID> getSpectraIds() {

        return Collections.unmodifiableSet(spectraIds);
    }

    /**
     * Return the source of this LibrarySpectrum.
     *
     * @return the source of this LibrarySpectrum
     */
    public URI getSpectrumSource() {

        return spectrumSource;
    }

    /**
     * Set the source of this LibrarySpectrum
     *
     * @param uri the new value for the source
     */
    public void setSpectrumSource(URI uri) {

        this.spectrumSource = uri;
    }

    /**
     * Set the comment
     *
     * @param comment the comment
     */
    public void setComment(String comment) {

        this.comment = comment;
    }

    /**
     * Returns this LibrarySpectrum's status.
     *
     * @return this LibrarySpectrum's status
     */
    public Status getStatus() {

        return status;
    }
}
