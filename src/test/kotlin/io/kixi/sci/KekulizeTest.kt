package io.kixi.sci

import io.kotest.assertions.withClue
import io.kotest.core.spec.style.FunSpec
import io.kotest.matchers.nulls.shouldBeNull
import io.kotest.matchers.nulls.shouldNotBeNull
import io.kotest.matchers.shouldBe

/** Kekulization (renderer architecture 3.2): alternating bonds for drawing, the molecule unchanged. */
class KekulizeTest : FunSpec({

    /** For each atom, the double bonds among its bonds that were aromatic. */
    fun doublesOnAromatic(m: Molecule, orders: List<BondOrder>): IntArray {
        val count = IntArray(m.atoms.size)
        for (b in m.bonds) if (b.order == BondOrder.AROMATIC && orders[b.index] == BondOrder.DOUBLE) { count[b.a]++; count[b.b]++ }
        return count
    }

    test("a molecule without aromatic bonds keeps its orders") {
        for (s in listOf("CCO", "C1=CC=CC=C1", "C#N", "[Na+].[Cl-]")) {
            val m = Molecule(s)
            m.kekuleOrders shouldBe m.bonds.map { it.order }
        }
    }

    test("benzene, naphthalene and azulene alternate, every ring carbon with one double bond") {
        for (s in listOf("c1ccccc1", "c1ccc2ccccc2c1", "c1ccc2cccc2cc1", "c1cc2ccc3cccc4ccc(c1)c2c34", "c1ccc2cc3ccccc3cc2c1")) {
            val m = Molecule(s)
            val k = m.kekuleOrders.shouldNotBeNull()
            withClue(s) {
                k.none { it == BondOrder.AROMATIC } shouldBe true
                doublesOnAromatic(m, k).all { it == 1 } shouldBe true
                k.count { it == BondOrder.DOUBLE } shouldBe m.atoms.size / 2
            }
        }
    }

    test("heteroatoms take a double bond only when their valence has room") {
        // atom symbol -> double bonds it should get, for each ring atom that is not carbon
        val cases = mapOf(
            "c1ccncc1" to mapOf(7 to 1),                 // pyridine
            "c1cc[nH]c1" to mapOf(7 to 0),               // pyrrole
            "c1ccoc1" to mapOf(8 to 0),                  // furan
            "c1ccsc1" to mapOf(16 to 0),                 // thiophene
            "c1cc[nH+]cc1" to mapOf(7 to 1),             // pyridinium
            "[O-][n+]1ccccc1" to mapOf(7 to 1),          // pyridine N-oxide
            "c1cc[o+]cc1" to mapOf(8 to 1),              // pyrylium
        )
        for ((s, want) in cases) {
            val m = Molecule(s)
            val k = m.kekuleOrders.shouldNotBeNull()
            val doubles = doublesOnAromatic(m, k)
            withClue(s) {
                for (a in m.atoms) {
                    val expected = want[a.element.number] ?: if (a.aromatic) 1 else 0
                    doubles[a.index] shouldBe expected
                }
            }
        }
    }

    test("imidazole, indole, caffeine, 2-pyridone and the cyclopentadienide anion") {
        for (s in listOf("c1cnc[nH]1", "c1ccc2[nH]ccc2c1", "Cn1cnc2c1c(=O)n(C)c(=O)n2C", "O=c1cccc[nH]1", "[cH-]1cccc1")) {
            val m = Molecule(s)
            withClue(s) {
                val k = m.kekuleOrders.shouldNotBeNull()
                k.none { it == BondOrder.AROMATIC } shouldBe true
            }
        }
        // 2-pyridone: the carbonyl carbon keeps its =O and takes no ring double bond.
        val pyridone = Molecule("O=c1cccc[nH]1")
        val d = doublesOnAromatic(pyridone, pyridone.kekuleOrders!!)
        for (a in pyridone.atoms) if (a.element.number == 6 && pyridone.neighbors(a.index).any { pyridone.atoms[it].element.number == 8 }) d[a.index] shouldBe 0
    }

    test("an aromatic ring that cannot alternate gives null, and the molecule still parses and stays as written") {
        val m = Molecule("c1cccc1")                   // five carbons that each need a double bond
        m.kekuleOrders.shouldBeNull()
        m.smiles shouldBe Molecule("c1cccc1").smiles
        m.bonds.all { it.order == BondOrder.AROMATIC } shouldBe true
    }

    test("kekulization changes no canonical SMILES and leaves non-aromatic bonds alone") {
        for (s in MOLECULE_CORPUS + RING_SET) {
            val m = Molecule(s)
            val before = m.smiles
            val k = m.kekuleOrders ?: continue
            withClue(s) {
                m.smiles shouldBe before
                for (b in m.bonds) if (b.order != BondOrder.AROMATIC) k[b.index] shouldBe b.order
            }
        }
    }
})
