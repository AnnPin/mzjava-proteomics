package org.expasy.mzjava.proteomics.ms.spectrum;

import org.expasy.mzjava.commons.utils.URIBuilder;
import org.expasy.mzjava.core.mol.polymer.pept.Peptide;
import org.expasy.mzjava.core.ms.spectrum.Spectrum;
import org.expasy.mzjava.core.ms.spectrum.annot.PepLibPeakAnnotation;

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

    public LibrarySpectrum(Peptide peptide) {

        this(peptide, 0, Precision.DOUBLE);
    }

    public LibrarySpectrum(Peptide peptide, Precision precision) {

        this(peptide, 0, precision);
    }

    public LibrarySpectrum(Peptide peptide, int initialCapacity, Precision precision) {

        super(initialCapacity, precision);

        checkNotNull(peptide);

        this.peptide = peptide;

        setMsLevel(2);
    }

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

    public Peptide getPeptide() {

        return peptide;
    }

    public void addProteinAccessionNumbers(String... acc) {

        Collections.addAll(proteinAccessionNumbers, acc);
    }

    public void addProteinAccessionNumbers(Collection<String> accessionNumbers) {

        proteinAccessionNumbers.addAll(accessionNumbers);
    }

    public void clearProteinAccessionNumber() {

        proteinAccessionNumbers.clear();
    }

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

    public void setStatus(Status status) {

        this.status = status;
    }

    public String getComment() {

        return comment;
    }

    public void addSpectraId(UUID spectraId) {

        spectraIds.add(spectraId);
    }

    public void addSpectraIds(Collection<UUID> spectraIds) {

        this.spectraIds.addAll(spectraIds);
    }

    public Set<UUID> getSpectraIds() {

        return Collections.unmodifiableSet(spectraIds);
    }

    public URI getSpectrumSource() {

        return spectrumSource;
    }

    public void setSpectrumSource(URI uri) {

        this.spectrumSource = uri;
    }

    public void setComment(String comment) {

        this.comment = comment;
    }

    public Status getStatus() {

        return status;
    }
}
