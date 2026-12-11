package io.kixi.sci

import io.kotest.assertions.withClue
import io.kotest.core.spec.style.FunSpec
import io.kotest.matchers.shouldBe
import kotlin.random.Random

/** The public view of a molecule: atoms, bonds and stereo in canonical atom order. */
class MoleculeViewTest : FunSpec({

    test("atom i is the i-th atom the canonical SMILES writes, with the atom's own facts") {
        for (s in MOLECULE_CORPUS) {
            val g = SmilesReader.read(s)
            val r = SmilesCanon.canonical(g)
            val m = Molecule.parse(s)
            withClue(s) {
                m.smiles shouldBe r.smiles
                m.atoms.size shouldBe g.n
                for ((i, a) in m.atoms.withIndex()) {
                    val src = g.atoms[r.writeOrder[i]]
                    a.index shouldBe i
                    a.element.number shouldBe src.z
                    a.isotope shouldBe src.isotope.takeIf { it != 0 }
                    a.charge shouldBe src.charge
                    a.hydrogens shouldBe src.hCount
                    a.aromatic shouldBe src.aromatic
                    a.atomClass shouldBe src.atomClass
                }
                // The same bonds, renumbered.
                val at = IntArray(g.n).also { for ((i, old) in r.writeOrder.withIndex()) it[old] = i }
                val want = g.bonds.map { Triple(minOf(at[it.a], at[it.b]), maxOf(at[it.a], at[it.b]), bondOrderOf(it.order)) }.toSet()
                m.bonds.map { Triple(it.a, it.b, it.order) }.toSet() shouldBe want
                m.bonds.size shouldBe m.bondCount
                for ((i, b) in m.bonds.withIndex()) { b.index shouldBe i; (b.a < b.b) shouldBe true }
            }
        }
    }

    test("equal molecules, however written, have identical atoms, bonds and stereo") {
        // Without the pool, so each writing makes its own molecule.
        MoleculePool.enabled = false
        try {
            val random = Random(20261211)
            for (s in MOLECULE_CORPUS) {
                val m = Molecule.parse(s)
                repeat(20) {
                    val other = Molecule.parse(shuffledSmiles(s, random))
                    withClue("$s as ${other.smiles}") {
                        (other === m) shouldBe false
                        other.atoms shouldBe m.atoms
                        other.bonds shouldBe m.bonds
                        other.stereoElements shouldBe m.stereoElements
                    }
                }
            }
        } finally { MoleculePool.enabled = true }
    }

    test("bondBetween and neighbors") {
        val ethanol = Molecule("CCO")
        ethanol.atoms.map { it.element.symbol } shouldBe listOf("C", "C", "O")
        ethanol.atoms.map { it.hydrogens } shouldBe listOf(3, 2, 1)
        ethanol.bondBetween(0, 1)!!.order shouldBe BondOrder.SINGLE
        ethanol.bondBetween(1, 0) shouldBe ethanol.bondBetween(0, 1)
        ethanol.bondBetween(0, 2) shouldBe null
        ethanol.bondBetween(0, 9) shouldBe null
        ethanol.neighbors(1).sorted() shouldBe listOf(0, 2)
        ethanol.bonds[0].other(0) shouldBe 1
        Molecule("C=O").bonds.single().order shouldBe BondOrder.DOUBLE
        Molecule("C#N").bonds.single().order shouldBe BondOrder.TRIPLE
        Molecule("c1ccccc1").bonds.all { it.order == BondOrder.AROMATIC } shouldBe true
    }

    test("hydrogens: counted on their atom, an atom when they carry something") {
        Molecule("[H]C([H])([H])[H]").atoms.single().hydrogens shouldBe 4
        val heavyWater = Molecule("[2H]O[2H]")
        heavyWater.atoms.size shouldBe 3
        heavyWater.atoms.count { it.isotope == 2 && it.element.symbol == "H" } shouldBe 2
        Molecule("[13CH4]").atoms.single().let { it.isotope shouldBe 13; it.hydrogens shouldBe 4 }
        Molecule("[NH4+]").atoms.single().let { it.charge shouldBe 1; it.toString() shouldBe "0:[NH4+]" }
        Molecule("[CH3:1][OH:2]").atoms.map { it.atomClass }.sorted() shouldBe listOf(1, 2)
    }

    test("stereo elements: tetrahedral centers and double bonds") {
        Molecule("CCO").stereoElements shouldBe emptyList()
        val lAla = Molecule("N[C@@H](C)C(=O)O")
        val center = lAla.stereoElements.single() as Tetrahedral
        lAla.atoms[center.center].element.symbol shouldBe "C"
        center.neighbors.size shouldBe 4
        center.neighbors.count { it == Tetrahedral.IMPLICIT_H } shouldBe 1
        center.neighbors.filter { it >= 0 }.sorted() shouldBe lAla.neighbors(center.center).sorted()
        // The mirror image has the other winding over the same neighbors.
        val dAla = Molecule("N[C@H](C)C(=O)O").stereoElements.single() as Tetrahedral
        dAla.center shouldBe center.center
        dAla.neighbors shouldBe center.neighbors
        (dAla.winding == center.winding) shouldBe false

        val sulfoxide = Molecule("C[S@](=O)CC").stereoElements.single() as Tetrahedral
        sulfoxide.neighbors.count { it == Tetrahedral.LONE_PAIR } shouldBe 1

        val trans = Molecule("F/C=C/F")
        val t = trans.stereoElements.single() as DoubleBondStereo
        trans.bonds[t.bond].order shouldBe BondOrder.DOUBLE
        trans.atoms[t.ref1].element.symbol shouldBe "F"
        trans.atoms[t.ref2].element.symbol shouldBe "F"
        trans.bondBetween(trans.bonds[t.bond].a, t.ref1)!!.order shouldBe BondOrder.SINGLE
        trans.bondBetween(trans.bonds[t.bond].b, t.ref2)!!.order shouldBe BondOrder.SINGLE
        t.config shouldBe Config.OPPOSITE
        (Molecule("F/C=C\\F").stereoElements.single() as DoubleBondStereo).config shouldBe Config.TOGETHER
        Molecule("C/C=C/C=C/C").stereoElements.size shouldBe 2
        // The Boolean keeps its meaning.
        trans.stereo shouldBe true
        Molecule("FC=CF").stereo shouldBe false
    }
})
