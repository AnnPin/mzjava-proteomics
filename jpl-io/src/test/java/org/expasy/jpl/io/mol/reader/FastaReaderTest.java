package org.expasy.jpl.io.mol.reader;

import org.biojava3.core.sequence.ProteinSequence;
import org.biojava3.core.sequence.compound.AminoAcidCompound;
import org.biojava3.core.sequence.compound.AminoAcidCompoundSet;
import org.biojava3.core.sequence.io.GenericFastaHeaderParser;
import org.biojava3.core.sequence.io.ProteinSequenceCreator;
import org.expasy.jpl.core.mol.polymer.prot.Protein;
import org.junit.Assert;
import org.junit.Test;

import java.io.File;
import java.io.FileInputStream;
import java.io.IOException;
import java.io.StringReader;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

/**
 * @author fnikitin
 * Date: 10/5/12
 */
public class FastaReaderTest {

    @Test
    public void testParsing() throws IOException {

        String content = ">sp|P15711|104 K_THEPA 104 kDa microneme/rhoptry antigen OS = Theileria parva GN = TP04_0437 PE = 2 SV = 1\n"+
                "MKFLILLFNILCLFPVLAADNHGVGPQGASGVDPITFDINSNQTGPAFLTAVEMAGVKYL\n"+
                "QVQHGSNVNIHRLVEGNVVIWENASTPLYTGAIVTNNDGPYMAYVEVLGDPNLQFFIKSG\n"+
                "DAWVTLSEHEYLAKLQEIRQAVHIESVFSLNMAFQLENNKYEVETHAKNGANMVTFIPRN\n"+
                "GHICKMVYHKNVRIYKATGNDTVTSVVGFFRGLRLLLINVFSIDDNGMMSNRYFQHVDDK\n"+
                "YVPISQKNYETGIVKLKDYKHAYHPVDLDIKDIDYTMFHLADATYHEPCFKIIPNTGFCI\n"+
                "TKLFDGDQVLYESFNPLIHCINEVHIYDRNNGSIICLHLNYSPPSYKAYLVLKDTGWEAT\n"+
                "THPLLEEKIEELQDQRACELDVNFISDKDLYVAALTNADLNYTMVTPRPHRDVIRVSDGS\n"+
                "EVLWYYEGLDNFLVCAWIYVSDGVASLVHLRIKDRIPANNDIYVLKGDLYWTRITKIQFT\n"+
                "QEIKRLVKKSKKKLAPITEEDSDKHDEPPEGPGASGLPPKAPGDKEGSEGHKGPSKGSDS\n"+
                "SKEGKKPGSGKKPGPAREHKPSKIPTLSKKPSGPKDPKHPRDPKEPRKSKSPRTASPTRR\n"+
                "PSPKLPQLSKLPKSTSPRSPPPPTRPSSPERPEGTKIIKTSKPPSPKPPFDPSFKEKFYD\n"+
                "DYSKAASRSKETKTTVVLDESFESILKETLPETPGTPFTTPRPVPPKRPRTPESPFEPPK\n"+
                "DPDSPSTSPSEFFTPPESKRTRFHETPADTPLPDVTAELFKEPDVTAETKSPDEAMKRPR\n"+
                "SPSEYEDTSPGDYPSLPMKRHRLERLRLTTTEMETDPGRMAKDASGKPVKLKRSKSFDDL\n"+
                "TTVELAPEPKASRIVVDDEGTEADDEETHPPEERQKTEVRRRRPPKKPSKSPRPSKPKKP\n"+
                "KKPDSAYIPSILAILVVSLIVGIL\n"+
                ">sp|Q43495|108 _SOLLC Protein 108 OS=Solanum lycopersicum PE=2 SV=1\n"+
                "MASVKSSSSSSSSSFISLLLLILLVIVLQSQVIECQPQQSCTASLTGLNVCAPFLVPGSP\n"+
                "TASTECCNAVQSINHDCMCNTMRIAAQIPAQCNLPPLSCSAN\n"+
                ">sp|P18646|10 KD_VIGUN 10 kDa protein OS=Vigna unguiculata PE=3 SV=1\n"+
                "MEKKSIAGLCFLFLVLFVAQEVVVQSEAKTCENLVDTYRGPCFTTGSCDDHCKNKEHLLS\n"+
                "GRCRDDVRCWCTRN\n";

        FastaReader reader = new FastaReader(new StringReader(content));

        List<Protein> proteins = new ArrayList<Protein>();
        while (reader.hasNext()) {

            proteins.add(reader.next());
        }
        reader.close();

        Assert.assertEquals(3, proteins.size());
        Assert.assertEquals("MKFLILLFNILCLFPVLAADNHGVGPQGASGVDPITFDINSNQTGPAFLTAVEMAGVKYL"+
                "QVQHGSNVNIHRLVEGNVVIWENASTPLYTGAIVTNNDGPYMAYVEVLGDPNLQFFIKSG"+
                "DAWVTLSEHEYLAKLQEIRQAVHIESVFSLNMAFQLENNKYEVETHAKNGANMVTFIPRN"+
                "GHICKMVYHKNVRIYKATGNDTVTSVVGFFRGLRLLLINVFSIDDNGMMSNRYFQHVDDK"+
                "YVPISQKNYETGIVKLKDYKHAYHPVDLDIKDIDYTMFHLADATYHEPCFKIIPNTGFCI"+
                "TKLFDGDQVLYESFNPLIHCINEVHIYDRNNGSIICLHLNYSPPSYKAYLVLKDTGWEAT"+
                "THPLLEEKIEELQDQRACELDVNFISDKDLYVAALTNADLNYTMVTPRPHRDVIRVSDGS"+
                "EVLWYYEGLDNFLVCAWIYVSDGVASLVHLRIKDRIPANNDIYVLKGDLYWTRITKIQFT"+
                "QEIKRLVKKSKKKLAPITEEDSDKHDEPPEGPGASGLPPKAPGDKEGSEGHKGPSKGSDS"+
                "SKEGKKPGSGKKPGPAREHKPSKIPTLSKKPSGPKDPKHPRDPKEPRKSKSPRTASPTRR"+
                "PSPKLPQLSKLPKSTSPRSPPPPTRPSSPERPEGTKIIKTSKPPSPKPPFDPSFKEKFYD"+
                "DYSKAASRSKETKTTVVLDESFESILKETLPETPGTPFTTPRPVPPKRPRTPESPFEPPK"+
                "DPDSPSTSPSEFFTPPESKRTRFHETPADTPLPDVTAELFKEPDVTAETKSPDEAMKRPR"+
                "SPSEYEDTSPGDYPSLPMKRHRLERLRLTTTEMETDPGRMAKDASGKPVKLKRSKSFDDL"+
                "TTVELAPEPKASRIVVDDEGTEADDEETHPPEERQKTEVRRRRPPKKPSKSPRPSKPKKP"+
                "KKPDSAYIPSILAILVVSLIVGIL", proteins.get(0).toSymbolString());

        Assert.assertEquals("MASVKSSSSSSSSSFISLLLLILLVIVLQSQVIECQPQQSCTASLTGLNVCAPFLVPGSP"+
                "TASTECCNAVQSINHDCMCNTMRIAAQIPAQCNLPPLSCSAN", proteins.get(1).toSymbolString());

        Assert.assertEquals("MEKKSIAGLCFLFLVLFVAQEVVVQSEAKTCENLVDTYRGPCFTTGSCDDHCKNKEHLLS"+
                "GRCRDDVRCWCTRN", proteins.get(2).toSymbolString());

		Assert.assertEquals(24, reader.getContext().getLineNumber());

		Assert.assertEquals(3, reader.getContext().getNumberOfParsedEntry());
	}

	@Test
	public void testParsingWindowsFasta() throws IOException {

		String filename = getClass().getResource("dummy.fasta").getFile();

		FastaReader reader = new FastaReader(new File(filename));

		Protein protein = reader.next();
		Assert.assertEquals("VCNQIEFLNTEFK", protein.toSymbolString());

		protein = reader.next();
		Assert.assertEquals("QAEELIQQEHADQAEIR", protein.toSymbolString());

		reader.close();
	}

	@Test
	public void testParsingWindowsFastaBJ() throws Exception {

		String filename = getClass().getResource("dummy.fasta").getFile();

		org.biojava3.core.sequence.io.FastaReader<ProteinSequence, AminoAcidCompound> fastaReader = new org.biojava3.core.sequence.io.FastaReader<ProteinSequence, AminoAcidCompound>(
			new FileInputStream(filename),
			new GenericFastaHeaderParser<ProteinSequence, AminoAcidCompound>(),
			new ProteinSequenceCreator(AminoAcidCompoundSet.getAminoAcidCompoundSet()));

		Map<String, ProteinSequence> proteins = fastaReader.process();

        Assert.assertEquals("{sasas=VCNQIEFLNTEFK, asasas=QAEELIQQEHADQAEIR}", proteins.toString());
	}
}
