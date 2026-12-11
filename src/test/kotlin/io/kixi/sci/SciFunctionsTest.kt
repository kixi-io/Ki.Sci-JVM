package io.kixi.sci

import io.kixi.revdb.RevDB
import io.kotest.assertions.throwables.shouldThrow
import io.kotest.assertions.withClue
import io.kotest.core.spec.style.FunSpec
import io.kotest.matchers.shouldBe
import io.kotest.matchers.shouldNotBe
import io.kotest.matchers.string.shouldContain
import io.kotest.matchers.string.shouldNotContain
import io.kotest.matchers.types.shouldBeInstanceOf

/**
 * What text means when a chemical is handed to a function: a formula or a common
 * name, in every function; SMILES only where it is said (`smiles(x)`, `.smiles("…")`).
 * Each function returns what its name says.
 */
class SciFunctionsTest : FunSpec({

    val tris = Molecule.named("Tris")!!

    test("formula(x): a formula, a molecule's formula, or text that is a formula or a common name") {
        SciBag.formulaOf(Formula.parse("H2O")) shouldBe Formula.parse("H2O")
        SciBag.formulaOf(Molecule("CCO")).hill shouldBe "C2H6O"
        SciBag.formulaOf("NaCl").hill shouldBe "ClNa"
        SciBag.formulaOf("NaCl").written shouldBe "NaCl"
        SciBag.formulaOf("Ca(OH)2").hill shouldBe "CaH2O2"
        SciBag.formulaOf("Tris").hill shouldBe "C4H11NO3"
        SciBag.formulaOf("tris") shouldBe tris.formula
        SciBag.formulaOf("sodium chloride").written shouldBe "NaCl"
        // Not a formula and not a name: the formula reader's reason.
        shouldThrow<SciException> { SciBag.formulaOf("CC(=O)O") }.message shouldContain "formula 'CC(=O)O'"
        shouldThrow<SciException> { SciBag.formulaOf(42) }.message shouldContain "Expected a formula"
    }

    test("molecule(x): a molecule, or text that is a common name; always a Molecule") {
        SciBag.moleculeOf(tris) shouldBe tris
        SciBag.moleculeOf("Tris") shouldBe tris
        SciBag.moleculeOf("TRIS") shouldBe tris
        SciBag.moleculeOf("sodium chloride") shouldBe Molecule("[Na+].[Cl-]")
        SciBag.moleculeOf("glucose").shouldBeInstanceOf<Molecule>()
    }

    context("molecule(x) refuses what is not a name, and says what to write") {
        test("formula text") {
            val why = shouldThrow<SciException> { SciBag.moleculeOf("NaCl") }.message
            why shouldContain "\"NaCl\" is a formula"
            why shouldContain "formula(\"NaCl\")"
            why shouldNotContain "smiles(\"NaCl\")"
        }
        test("text that is a formula and also SMILES") {
            for (t in listOf("CCO", "CO")) {
                val why = shouldThrow<SciException> { SciBag.moleculeOf(t) }.message
                why shouldContain "\"$t\" is a formula"
                why shouldContain "formula(\"$t\")"
                why shouldContain "smiles(\"$t\")"
            }
        }
        test("SMILES that is not a formula") {
            val why = shouldThrow<SciException> { SciBag.moleculeOf("CC(=O)O") }.message
            why shouldContain "is not a common name"
            why shouldContain "smiles(\"CC(=O)O\")"
        }
        test("text that is nothing") {
            shouldThrow<SciException> { SciBag.moleculeOf("no such thing") }.message shouldContain "is not a common name"
        }
        test("a formula value") {
            shouldThrow<SciException> { SciBag.moleculeOf(Formula.parse("NaCl")) }.message shouldContain "NaCl is a formula"
        }
        test("anything else") {
            shouldThrow<SciException> { SciBag.moleculeOf(42) }.message shouldContain "Expected a common name"
        }
    }

    test("smiles(x): SMILES text, or a molecule") {
        SciBag.smilesOf("OCC") shouldBe Molecule("CCO")
        SciBag.smilesOf(tris) shouldBe tris
        shouldThrow<SciException> { SciBag.smilesOf("NaCl") }.message shouldContain "brackets"
        shouldThrow<SciException> { SciBag.smilesOf("Tris") }.message shouldContain "SMILES 'Tris'"
        shouldThrow<SciException> { SciBag.smilesOf(42) }.message shouldContain "Expected SMILES text"
    }

    test("mass(x): text is a formula or a common name") {
        SciBag.massOf("NaCl").toString() shouldBe "58.43976928Da"
        SciBag.massOf("Tris") shouldBe tris.mass
        SciBag.massOf("glucose").toString() shouldBe "180.156Da"
        SciBag.massOf("CCO").toString() shouldBe "40.021Da"                           // C2O: text is a formula
        SciBag.massOf(SciBag.smilesOf("CCO")).toString() shouldBe "46.069Da"          // ethanol
        SciBag.massOf("ethanol") shouldBe SciBag.massOf(SciBag.smilesOf("CCO"))
    }

    test("text valid as a formula and as SMILES is a formula everywhere but smiles(x)") {
        for (t in listOf("CCO", "CO", "NO", "CN", "CC", "CC(C)C", "C1CCCCC1")) withClue(t) {
            val asFormula = Formula.parse(t)
            val asSmiles = Molecule.parse(t)
            asSmiles.formula shouldNotBe asFormula                                   // the hydrogens SMILES implies
            SciBag.formulaOf(t) shouldBe asFormula
            SciBag.massOf(t) shouldBe asFormula.mass
            SciBag.smilesOf(t) shouldBe asSmiles
            shouldThrow<SciException> { SciBag.moleculeOf(t) }
        }
    }

    test("in KS") {
        ks("use ki.sci.*\nsay molecule(\"Tris\").name\nsay molecule(\"tris\").formula\nsay molecule(\"Tris\") is Molecule") shouldBe "Tris\nC4H11NO3\ntrue"
        ks("use ki.sci.*\nsay smiles(\"OCC\") == .smiles(\"CCO\")\nsay smiles(\"OCC\") is Molecule\nsay smiles(\"CCO\").name") shouldBe "true\ntrue\nethanol"
        ks("use ki.sci.*\nsay formula(\"NaCl\") is Formula\nsay formula(\"Tris\")\nsay formula(smiles(\"CCO\"))") shouldBe "true\nC4H11NO3\nC2H6O"
        ks("use ki.sci.*\nsay mass(\"CCO\")\nsay mass(smiles(\"CCO\"))\nsay mass(\"ethanol\")\nsay mass(\"Tris\")") shouldBe "40.021Da\n46.069Da\n46.069Da\n121.136Da"
        ks("use ki.sci\nsay sci.smiles(\"CCO\").mass\nsay sci.molecule(\"glucose\").stereo") shouldBe "46.069Da\ntrue"
        ks("say .smiles(\"CCC\").name == nil") shouldBe "true"
        shouldThrow<Exception> { ks("use ki.sci.*\nsay molecule(\"NaCl\")") }.message!! shouldContain "is a formula"
        shouldThrow<Exception> { ks("use ki.sci.*\nsay molecule(\"CCO\")") }.message!! shouldContain "smiles(\"CCO\")"
    }

    test("in KQ") {
        RevDB.inMemory().use { db ->
            db.writeBlocking {
                createCollection("rev:collection compounds { index structure }")
                insert("compounds", "c name=\"ethanol\" structure=.smiles(\"CCO\")")
                insert("compounds", "c name=\"Tris\" structure=.smiles(\"NC(CO)(CO)CO\")")
            }
            db.kq("from c in compounds where c.structure == smiles(\"OCC\") select c.name").map { it.values[0] }.toList() shouldBe listOf("ethanol")
            db.kq("from c in compounds where c.structure == smiles(\$w) select c.name", mapOf("w" to "C(O)C")).map { it.values[0] }.toList() shouldBe listOf("ethanol")
            db.kq("from c in compounds where c.structure == molecule(\"tris\") select c.name").map { it.values[0] }.toList() shouldBe listOf("Tris")
            db.kq("from c in compounds orderby c.name select c.structure.name").map { it.values[0] }.toList() shouldBe listOf("Tris", "ethanol")
            db.kq("from c in compounds select mass(\"Tris\"), formula(\"HEPES\")").first().values.map { it.toString() } shouldBe listOf("121.136Da", "C8H18N2O4S")
        }
    }
})
