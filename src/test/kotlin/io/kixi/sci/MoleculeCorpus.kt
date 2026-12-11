package io.kixi.sci

import kotlin.random.Random

/** The molecules every structure test runs over: MoleculeTest, MoleculeViewTest, MoleculeBuilderTest, MoleculePoolTest. */
internal val MOLECULE_CORPUS: List<String> = listOf(
    "C", "CC", "CCO", "OCC", "C(O)C", "CC(=O)O", "CC(C)(C)C", "C1CCCCC1", "c1ccccc1", "C1=CC=CC=C1",
    "c1ccc2ccccc2c1", "c1ccc2cc3ccccc3cc2c1", "C1CC2CCC1CC2", "C12C3C4C1C5C2C3C45", "O=C1C=CC(=O)C=C1",
    "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "CC(=O)OC1=CC=CC=C1C(=O)O", "[Na+].[Cl-]", "O.O.O", "[NH4+].[NH4+].[O-]S(=O)(=O)[O-]",
    "[13CH4]", "[2H]O[2H]", "C[2H]", "[CH3:1][OH:2]", "N[C@@H](C)C(=O)O", "N[C@H](C)C(=O)O", "C[C@@H](C(=O)O)N",
    "F/C=C/F", "F/C=C\\F", "C/C=C/C=C/C", "C/C=C\\C=C/C", "CC/C=C(\\C)/C=C/C", "C[S@](=O)CC", "C[S@@](=O)CC",
    "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", "C[C@]12CC[C@H]3[C@@H](CC=C4C[C@@H](O)CC[C@]34C)[C@@H]1CC[C@@H]2O",
    "F[C@H](Cl)Br", "F[C@@H](Cl)Br", "[C@@H](F)(Cl)Br", "Cl[C@H](F)Br", "F[C@H](F)Cl", "c1cc[nH]c1", "[O-][N+](=O)c1ccccc1",
    "C#N", "[Cu+2]", "[Fe+3].[Fe+3].[O-2].[O-2].[O-2]", "C1CC1C1CC1", "C1C/C=C/CCCC1", "c1ccccc1-c1ccccc1",
    "CCCCCCCCCCCCCCCCCCCC", "C(C(C(C(C(C)C)C)C)C)C", "O=C=O", "[H][H]", "[H+]", "[OH-]", "B(F)(F)F", "P(=O)(O)(O)O",
    "S(=O)(=O)(O)O", "ClC(Cl)(Cl)Cl", "C1=CC=C2C(=C1)C=CC=C2", "N#Cc1ccccc1", "C=C=C", "CC(C)[C@@H](C(=O)O)N",
    "C1[C@H]2CC[C@@H]1CC2", "[C@H]1(F)CC[C@@H](F)CC1", "F/C(Cl)=C(/F)Cl", "C(/F)=C/F", "C=1CCCC=1",
    // Found by the review: stereo alkenes on one carbonyl carbon, biphenyl without '-', a marked [H].
    "O=C(/C=C/C)/C=C/C", "C\\C=C/C(=O)/C=C\\C", "C/C=C\\C(=O)/C=C/C", "C\\C=C/C(=O)/C=C\\c1ccccc1",
    "C1=CC=C(C=C1)/C=C/C(=O)/C=C/C2=CC=CC=C2",                                         // dibenzylideneacetone
    "COC1=C(C=CC(=C1)/C=C/C(=O)CC(=O)/C=C/C2=CC(=C(C=C2)O)OC)O",                         // curcumin
    "c1ccccc1c1ccccc1", "[H]/C(F)=C/F", "F/C(/[H])=C/F", "OC(=O)C[C@H](O)[C@H](O)[C@@H](O)CC(=O)O",
)

/** The molecule [s] written with random ranks: a SMILES of the same molecule in another atom order. */
internal fun shuffledSmiles(s: String, random: Random): String {
    val g = SmilesReader.read(s)
    val ranks = (0 until g.n).shuffled(random).toIntArray()
    return SmilesWriter(g, ranks).write().smiles
}
