package io.kixi.sci

import io.kotest.assertions.withClue
import io.kotest.core.spec.style.FunSpec
import io.kotest.matchers.shouldBe
import io.kotest.matchers.shouldNotBe
import java.math.BigDecimal

/** The names table: every entry's structure agrees with its formula, and names never read as anything else. */
class CommonCompoundsTest : FunSpec({

    test("there are forty names, each with a molecule whose formula is the one written beside it") {
        CommonCompounds.names.size shouldBe 40
        CommonCompounds.names.toSet().size shouldBe 40
        for (name in CommonCompounds.names) withClue(name) {
            val m = CommonCompounds.lookup(name)!!
            val written = CommonCompounds.formulaOf(name)!!
            m.formula shouldBe written                                                // so no mass changes with the structure
            (m.mass.value as BigDecimal).compareTo(written.mass.value as BigDecimal) shouldBe 0
            m.charge shouldBe 0
            CommonCompounds.nameOf(m) shouldBe name
            m.name shouldBe name
            Molecule.named(name) shouldBe m
        }
    }

    test("the formula beside a name is the lab's writing, not Hill order") {
        CommonCompounds.formulaOf("sodium chloride")!!.written shouldBe "NaCl"
        CommonCompounds.formulaOf("sodium chloride")!!.hill shouldBe "ClNa"
        CommonCompounds.formulaOf("ammonium sulfate")!!.written shouldBe "(NH4)2SO4"
        CommonCompounds.formulaOf("Tris")!!.written shouldBe "C4H11NO3"
        CommonCompounds.formulaOf("no such thing") shouldBe null
    }

    test("the masses RevGrid showed before the names had structures") {
        fun mass(name: String) = (CommonCompounds.lookup(name)!!.mass.value as BigDecimal).setScale(3, java.math.RoundingMode.HALF_UP).toPlainString()
        mass("Tris") shouldBe "121.136"
        mass("water") shouldBe "18.015"
        mass("glucose") shouldBe "180.156"
        mass("sodium chloride") shouldBe "58.440"
        mass("HEPES") shouldBe "238.302"
        mass("EDTA") shouldBe "292.244"
    }

    test("names match without regard to case, spaces or hyphens") {
        val tris = CommonCompounds.lookup("Tris")!!
        CommonCompounds.lookup("tris") shouldBe tris
        CommonCompounds.lookup("TRIS") shouldBe tris
        CommonCompounds.lookup(" Tris ") shouldBe tris
        CommonCompounds.lookup("Sodium-Chloride") shouldBe CommonCompounds.lookup("sodium chloride")
        CommonCompounds.lookup("betamercaptoethanol") shouldBe CommonCompounds.lookup("beta-mercaptoethanol")
        CommonCompounds.canonicalName("hepes") shouldBe "HEPES"
        CommonCompounds.canonicalName("NaCl") shouldBe null
        CommonCompounds.lookup("NaCl") shouldBe null
        CommonCompounds.lookup("") shouldBe null
    }

    test("no name reads as a formula or as SMILES, however it is cased or spaced") {
        for (name in CommonCompounds.names) {
            for (v in listOf(name, name.lowercase(), name.uppercase(), name.replace(" ", "").replace("-", ""), name.replaceFirstChar { it.uppercase() }).distinct()) {
                withClue("'$v' as a formula") { Formula.parseOrNull(v) shouldBe null }
                withClue("'$v' as SMILES") { Molecule.parseOrNull(v) shouldBe null }
            }
        }
    }

    test("compounds that share a formula are different molecules") {
        Molecule.named("glucose") shouldNotBe Molecule.named("fructose")
        Molecule.named("glucose")!!.formula shouldBe Molecule.named("fructose")!!.formula
        Molecule.named("DMSO") shouldNotBe Molecule.named("beta-mercaptoethanol")
        Molecule.named("DMSO")!!.formula shouldBe Molecule.named("beta-mercaptoethanol")!!.formula
    }

    test("the chemistry chosen") {
        fun centers(name: String) = Molecule.named(name)!!.stereoElements.count { it is Tetrahedral }
        // D-glucopyranose, as the Sci2-Molecules example writes it; four defined centers, the anomeric one open.
        Molecule.named("glucose") shouldBe Molecule("OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O")
        centers("glucose") shouldBe 4
        centers("fructose") shouldBe 3
        centers("sucrose") shouldBe 9
        centers("IPTG") shouldBe 5
        centers("ampicillin") shouldBe 4
        centers("kanamycin") shouldBe 15
        centers("DTT") shouldBe 0                                                     // the reagent is the racemate
        Molecule.named("sodium chloride") shouldBe Molecule("[Na+].[Cl-]")
        Molecule.named("sodium chloride")!!.components shouldBe 2
        Molecule.named("SDS")!!.formula.count(Elements.bySymbol("Na")!!) shouldBe 1
        Molecule.named("ethanol") shouldBe Molecule("CCO")
        Molecule("CCO").name shouldBe "ethanol"
        Molecule("CCC").name shouldBe null
    }
})
