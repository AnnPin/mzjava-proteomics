package org.expasy.jpl.io.ms;


import com.google.common.base.Function;
import org.expasy.jpl.commons.utils.NumberFormatFactory;
import org.expasy.jpl.commons.utils.RegexConstants;
import org.expasy.jpl.core.mol.modif.ModifFormat;
import org.expasy.jpl.core.mol.modif.ModificationFactory;
import org.expasy.jpl.core.mol.polymer.modif.unimod.UnimodManager;
import org.expasy.jpl.core.mol.polymer.pept.Peptide;

import java.text.NumberFormat;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;


/**
 * This object convert a msp/sptxt sequence into jpl sequence string given
 * sequence and a list of modifs in msp/sptxt format (in Comment).
 *
 * @author nikitin
 *
 * @version 1.0
 *
 */
public final class MSLib2JPLSeqConverter implements Function<String, String> {

    private static final UnimodManager UNIMOD_MANAGER =
            UnimodManager.getInstance();

    private static final MSLib2JPLSeqConverter INSTANCE =
            new MSLib2JPLSeqConverter();
    private static final Pattern MOD_PATTERN, MODS_ALL_PATTERN;

    private static final Map<String, String> DOUBLE2ID_MODS;
    private static final Map<String, String> ID2DOUBLE_MODS;

    private static final ModifFormat MODIF_FORMAT;
    private static final NumberFormat DEC_FORMAT =
            NumberFormatFactory.valueOf(2);

    static {
        MODIF_FORMAT =
                new ModifFormat(ModifFormat.Format.DOUBLE, 2);

        MODS_ALL_PATTERN = Pattern.compile("Mods=(\\S+)");
        // i.e. Mods=2/0,A,Acetyl/11,M,Oxidation
        // Mods=2/5,S,Phospho/-2,K,Methyl
        /** indices can be negative (-1 (Nterm modif) or -2 (Cterm modif)) */
        MOD_PATTERN = Pattern.compile("\\/(\\-?\\d+)\\,[A-Z]\\,([^/]+)");

        DOUBLE2ID_MODS = new HashMap<String, String>();

        DOUBLE2ID_MODS.put("15.99", "Oxidation");
        DOUBLE2ID_MODS.put("57.02", "Carbamidomethyl");
        DOUBLE2ID_MODS.put("227.12", "ICAT_light");
        DOUBLE2ID_MODS.put("236.12", "ICAT_heavy");
        DOUBLE2ID_MODS.put("442.22", "AB_old_ICATd0");
        DOUBLE2ID_MODS.put("450.27", "AB_old_ICATd8");
        DOUBLE2ID_MODS.put("42.01", "Acetyl");
        DOUBLE2ID_MODS.put("0.98", "Deamidation");
        DOUBLE2ID_MODS.put("-17.02", "Pyro-cmC");
        DOUBLE2ID_MODS.put("-17.02_2", "Pyro-glu");
        DOUBLE2ID_MODS.put("-17.03", "Pyro-cmC");
        DOUBLE2ID_MODS.put("-18.01", "Pyro_glu");
        DOUBLE2ID_MODS.put("-18.02", "Glu->pyro-Glu");
        DOUBLE2ID_MODS.put("-0.98", "Amide");
        DOUBLE2ID_MODS.put("79.98", "Phospho");
        DOUBLE2ID_MODS.put("14.02", "Methyl");
        DOUBLE2ID_MODS.put("43.01", "Carbamyl");
        DOUBLE2ID_MODS.put("39.99", "Pyro-carbamidomethyl");

        ID2DOUBLE_MODS = new HashMap<String, String>();

        ID2DOUBLE_MODS.put("Oxidation", "({15.99})");
        ID2DOUBLE_MODS.put("Carbamidomethyl", "({57.02})");
        ID2DOUBLE_MODS.put("ICAT_light", "({227.12})");
        ID2DOUBLE_MODS.put("ICAT_heavy", "({236.12})");
        ID2DOUBLE_MODS.put("AB_old_ICATd0", "({442.22})"); // 442.224991
        ID2DOUBLE_MODS.put("AB_old_ICATd8", "({450.27})"); // 450.275205
        ID2DOUBLE_MODS.put("Acetyl", "({42.01})");
        ID2DOUBLE_MODS.put("Deamidation", "({0.98})");
        ID2DOUBLE_MODS.put("Pyro-cmC", "({-17.02})");
        ID2DOUBLE_MODS.put("Pyro-glu", "({-17.02})");
        ID2DOUBLE_MODS.put("Pyro_glu", "({-18.01})");
        ID2DOUBLE_MODS.put("Glu->pyro-Glu", "({-18.02})");
        ID2DOUBLE_MODS.put("Amide", "({-0.98})");
        ID2DOUBLE_MODS.put("Phospho", "({79.98})");
        ID2DOUBLE_MODS.put("Methyl", "({14.02})");
        ID2DOUBLE_MODS.put("Carbamyl", "({43.01})");
        ID2DOUBLE_MODS.put("Pyro-carbamidomethyl", "({39.99})");
        ID2DOUBLE_MODS.put("Label:13C(6)15N(4)", "({10.008269})"); // R[166]
        ID2DOUBLE_MODS.put("Label:13C(6)15N(2)", "({8.014199})"); // K[136]
    }

    private boolean isWarningEnabled = false;

    public static MSLib2JPLSeqConverter getInstance() {
        return INSTANCE;
    }

    public void enableWarnings() {
        this.isWarningEnabled = true;
    }

    /**
     * Convert a sequence into JPL style sequence string.
     *
     * <p>
     * All modification-type annotations will be removed from the sequence and
     * modifications found in the second part of the given string will be added
     * there after.
     * </p>
     *
     * @param seqAndMods one string composed of a sequence followed by a list of
     *        modifications in msp/sptxt Comment-Mods format (SEQ:MODS).
     */
    public String apply(String seqAndMods) {
        boolean isNterm = false;
        boolean isCterm = false;

        String[] seqNmods = seqAndMods.split("\\|");

        if (seqNmods.length != 2) {
            throw new IllegalArgumentException(Arrays.toString(seqNmods)
                    + ": bad format (sequence:modifications).");
        }

        // 1. Remove all modifications from peptide
        String seq = seqNmods[0].replace("(O)", "");
        seq = seq.replaceAll("\\[\\d+\\]", "");
        seq = seq.replace("n", "");
        // seen from the seattle data (ex: "Name: MSQSIS[167]LKc[31]/3")
        seq = seq.replace("c", "");

        // 2. Get mods and add them in sequence
        Matcher matcher = MODS_ALL_PATTERN.matcher(seqNmods[1]);

        // enter the block if has modif(s)
        if (matcher.find()) {
            String modifs = matcher.group();

            matcher = MOD_PATTERN.matcher(modifs);

            // needed for modif insertion
            int shift = 0;
            while (matcher.find()) {
                int pos = Integer.parseInt(matcher.group(1));
                String modif = matcher.group(2);
                String modification;

                // the modification is a numeric
                if (modif.matches(RegexConstants.REAL)) {
                    modif = DEC_FORMAT.format(Double.parseDouble(modif));
                    modification =
                            MODIF_FORMAT.format(ModificationFactory.valueOf(Double.parseDouble(modif)));
                }
                // it is not a numeric, search into the modif tags
                else {
                    if (ID2DOUBLE_MODS.containsKey(modif)) {
                        modification = ID2DOUBLE_MODS.get(modif);
                    } else if (UNIMOD_MANAGER.hasModif(modif)) {
                        modification =
                                MODIF_FORMAT.format(UNIMOD_MANAGER.getModif(modif));
                        if (isWarningEnabled) {
                            System.err.println("warning: " + modif
                                    + ": modification found in unimod");
                        }
                    } else {
                        if (isWarningEnabled) {
                            System.err
                                    .println("warning: cannot convert in JPL format "
                                            + "the peptide sequence containing the unknown "
                                            + "modification tag '"
                                            + modif
                                            + "' in "
                                            + seqAndMods
                                            + " => returning undefined sequence");
                        }
                        return null;
                    }
                }

                // add acetyl on nterm
                if (pos == -1 || (pos == 0 && modif.equals("Acetyl"))) {
                    seq = "H" + modification + "_" + seq;
                    shift++;
                    isNterm = true;
                } else if (pos == -2) {
                    seq += "_OH" + modification;
                    isCterm = true;
                } else {
                    pos += shift;

                    seq =
                            seq.substring(0, pos + 1) + modification
                                    + seq.substring(pos + 1);
                }
                shift += modification.length();
            }
        }

        if (isNterm && !isCterm) {
            seq += "_OH";
        }

        if (!isNterm && isCterm) {
            seq = "H_" + seq;
        }

        return seq;
    }

    public String getModifName(Peptide peptide, double value) {
        String name = DEC_FORMAT.format(value);

        if (DOUBLE2ID_MODS.containsKey(name)) {
            return DOUBLE2ID_MODS.get(name);
        } else if (UNIMOD_MANAGER.hasModif(name)) {
            return UNIMOD_MANAGER.getModif(name).getLabel();
        } else {
            if (isWarningEnabled) {
                System.err.println("warning: no modification found for value "
                        + name + " in peptide " + peptide);
            }
        }
        return String.valueOf(value);
    }
}
