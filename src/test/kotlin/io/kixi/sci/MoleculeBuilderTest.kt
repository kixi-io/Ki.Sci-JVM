package io.kixi.sci

import io.kotest.assertions.throwables.shouldThrow
import io.kotest.assertions.withClue
import io.kotest.core.spec.style.FunSpec
import io.kotest.matchers.shouldBe
import io.kotest.matchers.shouldNotBe
import io.kotest.matchers.string.shouldContain
import kotlin.random.Random

/** MoleculeBuilder: building, editing and combining, and what it refuses. */
class MoleculeBuilderTest : FunSpec({

    fun m(s: String) = Molecule.parse(s)

    /** [mol] rebuilt atom by atom from its view, its atoms added in the order [perm] gives (new index of each old atom). */
    fun rebuilt(mol: Molecule, perm: IntArray): Molecule = buildMolecule {
        val oldAt = IntArray(perm.size).also { for ((old, new) in perm.withIndex()) it[new] = old }
        for (new in oldAt.indices) {
            val a = mol.atoms[oldAt[new]]
            atom(a.element, a.charge, a.hydrogens, a.isotope, a.aromatic, a.atomClass)
        }
        val bondAt = HashMap<Int, Int>()
        for (b in mol.bonds.shuffled(Random(perm.contentHashCode()))) bondAt[b.index] = bond(perm[b.a], perm[b.b], b.order)
        for (s in mol.stereoElements) when (s) {
            is Tetrahedral -> tetrahedral(perm[s.center], s.neighbors.map { if (it >= 0) perm[it] else it }, s.winding)
            // bond(perm[b.a], perm[b.b]) keeps the view's first atom first, so ref1 stays with it.
            is DoubleBondStereo -> doubleBondStereo(bondAt[s.bond]!!, perm[s.ref1], perm[s.ref2], s.config)
        }
    }

    test("rebuilding each corpus molecule from its view gives the same molecule, in any atom order") {
        val random = Random(11)
        for (s in MOLECULE_CORPUS) {
            val mol = m(s)
            withClue(s) {
                rebuilt(mol, IntArray(mol.atoms.size) { it }) shouldBe mol
                repeat(5) { rebuilt(mol, (0 until mol.atoms.size).shuffled(random).toIntArray()) shouldBe mol }
                mol.toBuilder().build() shouldBe mol
                mol.edit {} shouldBe mol
            }
        }
    }

    test("building from nothing") {
        buildMolecule { atom("C") } shouldBe m("C")
        buildMolecule { val c1 = atom("C"); val c2 = atom("C"); val o = atom("O"); bond(c1, c2); bond(c2, o) } shouldBe m("CCO")
        buildMolecule { val c = atom("C"); val o = atom("O"); bond(c, o, BondOrder.DOUBLE) } shouldBe m("C=O")
        buildMolecule { val c = atom(Elements.bySymbol("C")!!); val n = atom("N"); bond(c, n, BondOrder.TRIPLE) } shouldBe m("C#N")
        buildMolecule {
            val ring = List(6) { atom("C", aromatic = true) }
            for (i in 0 until 6) bond(ring[i], ring[(i + 1) % 6], BondOrder.AROMATIC)
        } shouldBe m("c1ccccc1")
        buildMolecule { atom("Na", charge = 1); atom("Cl", charge = -1) } shouldBe m("[Na+].[Cl-]")
    }

    test("hydrogens left unset follow SMILES; set, they are kept") {
        buildMolecule { atom("N") } shouldBe m("N")                                  // ammonia: three implied
        buildMolecule { atom("N", charge = 1, hydrogens = 4) } shouldBe m("[NH4+]")
        buildMolecule { atom("N", charge = 1) } shouldBe m("[N+]")                   // a charged atom has none unless set
        buildMolecule { atom("C", isotope = 13) } shouldBe m("[13C]")
        buildMolecule { atom("C", isotope = 13, hydrogens = 4) } shouldBe m("[13CH4]")
        buildMolecule { atom("Na") } shouldBe m("[Na]")
        buildMolecule { atom("C", hydrogens = 3) } shouldBe m("[CH3]")               // a methyl radical, as written
        buildMolecule { val o = atom("O"); val d1 = atom("H", isotope = 2); val d2 = atom("H", isotope = 2); bond(o, d1); bond(o, d2) } shouldBe m("[2H]O[2H]")
        // An implied count follows the bonds as they change.
        m("CC").edit { val o = atom("O"); bond(1, o) } shouldBe m("CCO")
        // A count that was written stays as written.
        m("[NH4+]").edit { val c = atom("C"); bond(0, c) }.atoms.first { it.element.symbol == "N" }.hydrogens shouldBe 4
        m("C").edit { setHydrogens(0, 2) } shouldBe m("[CH2]")
        m("[CH2]").edit { setHydrogens(0, null) } shouldBe m("C")
    }

    test("editing a copy") {
        val ethanol = m("CCO")
        ethanol.edit { setElement(2, "N") } shouldBe m("CCN")
        ethanol.edit { setElement(2, Elements.bySymbol("S")!!) } shouldBe m("CCS")
        ethanol.edit { removeAtom(2) } shouldBe m("CC")
        ethanol.edit { removeAtom(0) } shouldBe m("CO")
        ethanol.edit { removeBond(0) } shouldBe m("C.CO")
        ethanol.edit { setOrder(0, BondOrder.DOUBLE) } shouldBe m("C=CO")
        ethanol.edit { setCharge(2, -1) } shouldBe m("CC[O-]")
        ethanol.edit { setIsotope(0, 13) }.atoms.count { it.isotope == 13 } shouldBe 1
        ethanol.edit { setIsotope(0, 13); setIsotope(0, null); setHydrogens(0, null) } shouldBe ethanol
        ethanol shouldBe m("CCO")                                                     // the original is untouched
        ethanol.toBuilder().also { it.atomCount shouldBe 3; it.bondCount shouldBe 2 }
    }

    test("combining: plus, add and attach") {
        (m("[Na+]") + m("[Cl-]")) shouldBe m("[Na+].[Cl-]")
        (m("CCO") + m("O")) shouldBe m("O.CCO")
        (m("N[C@@H](C)C(=O)O") + m("Cl")) shouldBe m("N[C@@H](C)C(=O)O.Cl")          // stereo survives
        buildMolecule { add(m("CCO")); add(m("O")) } shouldBe m("CCO.O")
        // Ethyl on benzene: toluene's next homologue.
        m("c1ccccc1").edit { attach(m("CC"), 0, 0) } shouldBe m("CCc1ccccc1")
        m("CC").edit { val where = attach(m("C=O"), 1, 0); where.size shouldBe 2 } shouldBe m("CCC=O")
        m("CC").edit { attach(m("N"), 0, 0, BondOrder.DOUBLE) } shouldBe m("CC=N")
        shouldThrow<SciException> { m("CC").edit { attach(m("O"), 0, 5) } }.message shouldContain "fragment has no atom 5"
    }

    test("both windings and both double-bond configurations survive a round trip") {
        fun alanine(winding: Winding) = buildMolecule {
            val n = atom("N"); val ca = atom("C"); val cb = atom("C"); val c = atom("C"); val o1 = atom("O"); val o2 = atom("O")
            bond(n, ca); bond(ca, cb); bond(ca, c); bond(c, o1, BondOrder.DOUBLE); bond(c, o2)
            tetrahedral(ca, listOf(n, Tetrahedral.IMPLICIT_H, cb, c), winding)
        }
        alanine(Winding.CLOCKWISE) shouldBe m("N[C@@H](C)C(=O)O")                    // L-alanine
        alanine(Winding.ANTICLOCKWISE) shouldBe m("N[C@H](C)C(=O)O")                 // D-alanine
        alanine(Winding.CLOCKWISE) shouldNotBe alanine(Winding.ANTICLOCKWISE)
        // The hydrogen anywhere in the list: an even permutation keeps the molecule.
        buildMolecule {
            val n = atom("N"); val ca = atom("C"); val cb = atom("C"); val c = atom("C"); val o1 = atom("O"); val o2 = atom("O")
            bond(n, ca); bond(ca, cb); bond(ca, c); bond(c, o1, BondOrder.DOUBLE); bond(c, o2)
            tetrahedral(ca, listOf(cb, c, n, Tetrahedral.IMPLICIT_H), Winding.CLOCKWISE)
        } shouldBe m("N[C@@H](C)C(=O)O")

        fun difluoroethene(config: Config) = buildMolecule {
            val f1 = atom("F"); val c1 = atom("C"); val c2 = atom("C"); val f2 = atom("F")
            bond(f1, c1); val double = bond(c1, c2, BondOrder.DOUBLE); bond(c2, f2)
            doubleBondStereo(double, f1, f2, config)
        }
        difluoroethene(Config.OPPOSITE) shouldBe m("F/C=C/F")
        difluoroethene(Config.TOGETHER) shouldBe m("F/C=C\\F")

        buildMolecule {
            val c = atom("C"); val s = atom("S"); val o = atom("O"); val c2 = atom("C"); val c3 = atom("C")
            bond(c, s); bond(s, o, BondOrder.DOUBLE); bond(s, c2); bond(c2, c3)
            tetrahedral(s, listOf(c, Tetrahedral.LONE_PAIR, o, c2), Winding.ANTICLOCKWISE)
        } shouldBe m("C[S@](=O)CC")
    }

    test("stereo that an edit breaks is dropped or cleared") {
        val lAla = m("N[C@@H](C)C(=O)O")
        val center = (lAla.stereoElements.single() as Tetrahedral).center
        val methyl = lAla.neighbors(center).first { lAla.atoms[it].element.symbol == "C" && lAla.atoms[it].hydrogens == 3 }
        lAla.edit { removeAtom(methyl) } shouldBe m("NCC(=O)O")                      // glycine: no center left
        lAla.edit { clearTetrahedral(center) } shouldBe m("NC(C)C(=O)O")
        val trans = m("F/C=C/F")
        val double = (trans.stereoElements.single() as DoubleBondStereo).bond
        trans.edit { clearDoubleBondStereo(double) } shouldBe m("FC=CF")
        trans.edit { removeAtom(0) } shouldBe m("C=CF")
    }

    context("what it refuses, and why") {
        fun refused(why: String, block: MoleculeBuilder.() -> Unit) = shouldThrow<SciException> { buildMolecule(block) }.message shouldContain why
        test("nothing") { refused("at least one atom") {} }
        test("a bond from an atom to itself") { refused("bond to itself") { val c = atom("C"); bond(c, c) } }
        test("two bonds between the same atoms") { refused("already bonded") { val a = atom("C"); val b = atom("C"); bond(a, b); bond(b, a) } }
        test("an atom that is not there") { refused("no atom 3") { atom("C"); bond(0, 3) } }
        test("a bond that is not there") { refused("no bond 0") { atom("C"); removeBond(0) } }
        test("an unknown element") { refused("Unknown element 'Xx'") { atom("Xx") } }
        test("negative hydrogens") { refused("-1 hydrogens") { atom("C", hydrogens = -1) } }
        test("an aromatic atom outside a ring") { refused("outside a ring") { val a = atom("C", aromatic = true); val b = atom("C"); bond(a, b) } }
        test("an element that cannot be aromatic") { refused("aromatic") { atom("Fe", aromatic = true) } }
        test("an isotope that does not exist") { refused("no isotope") { atom("C", isotope = 999) } }
        test("too many hydrogens for SMILES") { refused("out of range") { atom("C", hydrogens = 12) } }
        test("a tetrahedral center without its four neighbors") {
            refused("needs its four neighbors") { val c = atom("C"); val f = atom("F"); bond(c, f); tetrahedral(c, listOf(f, Tetrahedral.IMPLICIT_H), Winding.CLOCKWISE) }
        }
        test("a tetrahedral center naming an atom it is not bonded to") {
            refused("needs its four neighbors") {
                val c = atom("C"); val f = atom("F"); val cl = atom("Cl"); val br = atom("Br"); val far = atom("I")
                bond(c, f); bond(c, cl); bond(c, br)
                tetrahedral(c, listOf(f, cl, br, far), Winding.CLOCKWISE)
            }
        }
        test("cis or trans on a single bond") {
            refused("not a double bond") { val a = atom("F"); val b = atom("C"); val c = atom("C"); val d = atom("F"); bond(a, b); val x = bond(b, c); bond(c, d); doubleBondStereo(x, a, d, Config.TOGETHER) }
        }
        test("cis or trans with a reference that is not a neighbor") {
            refused("needs a single-bonded neighbor") { val a = atom("F"); val b = atom("C"); val c = atom("C"); val d = atom("F"); bond(a, b); val x = bond(b, c, BondOrder.DOUBLE); bond(c, d); doubleBondStereo(x, d, a, Config.TOGETHER) }
        }
    }

    test("a stereocenter that is not one is dropped, as the reader drops it") {
        buildMolecule {
            val c = atom("C"); val a = atom("C"); val b = atom("C"); val d = atom("C")
            bond(c, a); bond(c, b); bond(c, d)
            tetrahedral(c, listOf(a, Tetrahedral.IMPLICIT_H, b, d), Winding.CLOCKWISE)
        } shouldBe m("CC(C)C")
    }
})
