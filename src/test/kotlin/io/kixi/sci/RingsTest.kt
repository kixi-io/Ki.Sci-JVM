package io.kixi.sci

import io.kotest.assertions.withClue
import io.kotest.core.spec.style.FunSpec
import io.kotest.matchers.shouldBe
import kotlin.random.Random

/** Ring perception (renderer architecture 3.1): a minimum cycle basis, ring systems and their kinds. */
class RingsTest : FunSpec({

    fun sizes(s: String) = Molecule(s).rings.map { it.size }

    test("there are always ringCount rings, for every corpus molecule and common compound") {
        for (s in MOLECULE_CORPUS + RING_SET) {
            val m = Molecule(s)
            withClue(s) { m.rings.size shouldBe m.ringCount }
        }
        for (name in CommonCompounds.names) {
            val m = Molecule.named(name)!!
            withClue(name) { m.rings.size shouldBe m.ringCount }
        }
    }

    test("the rings are the smallest ones") {
        sizes("c1ccccc1") shouldBe listOf(6)
        sizes("c1ccc2ccccc2c1") shouldBe listOf(6, 6)                 // naphthalene
        sizes("c1ccc2cc3ccccc3cc2c1") shouldBe listOf(6, 6, 6)        // anthracene
        sizes("c1cc2ccc3cccc4ccc(c1)c2c34") shouldBe listOf(6, 6, 6, 6) // pyrene
        sizes("C1CC2CCC1C2") shouldBe listOf(5, 5)                    // norbornane, not the six-ring around it
        sizes("C1C2CC3CC1CC(C2)C3") shouldBe listOf(6, 6, 6)          // adamantane
        sizes("C12C3C4C1C5C2C3C45") shouldBe listOf(4, 4, 4, 4, 4)    // cubane: five of its six faces
        sizes("C1CC1C1CC1") shouldBe listOf(3, 3)
        sizes("C1CCC2(C1)CCCCC2") shouldBe listOf(5, 6)               // spiro[4.5]decane
        sizes("C1CCCCCCCCCCC1") shouldBe listOf(12)
        sizes("CCO") shouldBe emptyList()
    }

    test("a ring walks from its lowest atom toward that atom's lower neighbor, and its bonds join neighbors in turn") {
        for (s in MOLECULE_CORPUS + RING_SET) {
            val m = Molecule(s)
            for (r in m.rings) withClue("$s $r") {
                r.atoms[0] shouldBe r.atoms.min()
                (r.atoms[1] < r.atoms.last()) shouldBe true
                r.atoms.toSet().size shouldBe r.size
                for (i in 0 until r.size) {
                    val b = m.bonds[r.bonds[i]]
                    setOf(b.a, b.b) shouldBe setOf(r.atoms[i], r.atoms[(i + 1) % r.size])
                }
            }
        }
    }

    test("ring systems and their kinds") {
        fun kinds(s: String) = Molecule(s).ringSystems.map { it.kind }
        kinds("c1ccccc1") shouldBe listOf(RingSystemKind.SINGLE)
        kinds("c1ccccc1-c1ccccc1") shouldBe listOf(RingSystemKind.SINGLE, RingSystemKind.SINGLE)
        kinds("c1ccc2ccccc2c1") shouldBe listOf(RingSystemKind.FUSED)
        kinds("c1cc2ccc3cccc4ccc(c1)c2c34") shouldBe listOf(RingSystemKind.FUSED)
        kinds("C1CCC2(C1)CCCCC2") shouldBe listOf(RingSystemKind.SPIRO)
        kinds("C1CC2CCC1C2") shouldBe listOf(RingSystemKind.BRIDGED)
        kinds("C1C2CC3CC1CC(C2)C3") shouldBe listOf(RingSystemKind.BRIDGED)
        kinds("C12C3C4C1C5C2C3C45") shouldBe listOf(RingSystemKind.BRIDGED)   // cubane: its rings share single bonds but cannot lie flat
        kinds("c1ccc2cccc2cc1") shouldBe listOf(RingSystemKind.FUSED)          // azulene
        kinds("CCO") shouldBe emptyList()
        val tetralinSpiro = Molecule("C1CCC2(CC1)CCc1ccccc12")   // a spiro atom joining a fused system
        tetralinSpiro.ringSystems.single().kind shouldBe RingSystemKind.FUSED
        val ns = Molecule("c1ccc2ccccc2c1")
        ns.ringSystems.single().atoms shouldBe (0 until 10).toList()
        ns.ringSystems.single().bonds.size shouldBe 11
        ns.ringSystems.single().rings shouldBe ns.rings
    }

    test("one molecule has the same rings however it is written") {
        MoleculePool.enabled = false
        try {
            val random = Random(20261211)
            for (s in MOLECULE_CORPUS + RING_SET) {
                val m = Molecule.parse(s)
                repeat(10) {
                    val other = Molecule.parse(shuffledSmiles(s, random))
                    withClue("$s as ${other.smiles}") {
                        other.rings shouldBe m.rings
                        other.ringSystems shouldBe m.ringSystems
                    }
                }
            }
        } finally {
            MoleculePool.enabled = true
        }
    }
})

/** Ring systems of every kind, for the ring, kekulization and layout tests. */
internal val RING_SET: List<String> = listOf(
    "c1ccc2cc3ccccc3cc2c1", "c1cc2ccc3cccc4ccc(c1)c2c34", "C1CC2CCC1C2", "C1C2CC3CC1CC(C2)C3", "C12C3C4C1C5C2C3C45",
    "C1CCC2(C1)CCCCC2", "C1CCCCCCCCCCC1", "C1CCC2(CC1)CCc1ccccc12", "c1ccc2cccc2cc1", "c1ccc2[nH]ccc2c1",
    "Cn1cnc2c1c(=O)n(C)c(=O)n2C", "O=c1cccc[nH]1", "[O-][n+]1ccccc1", "c1cc[nH+]cc1", "c1ccoc1", "c1ccsc1", "c1cnc[nH]1",
    "C1CC/C=C/CCC1", "C1CC/C=C\\CCC1", "C1=CC=CC=CC=C1", "C1CC2CC1C1CCCC21",
)
