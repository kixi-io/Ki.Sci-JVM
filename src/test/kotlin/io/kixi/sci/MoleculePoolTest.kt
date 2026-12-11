package io.kixi.sci

import io.kotest.assertions.withClue
import io.kotest.core.spec.style.FunSpec
import io.kotest.matchers.shouldBe
import java.util.concurrent.ConcurrentHashMap
import java.util.concurrent.Executors
import java.util.concurrent.TimeUnit
import kotlin.random.Random

/** The pool: one instance per molecule in use, from every factory, safely and without leaking. */
class MoleculePoolTest : FunSpec({

    test("equal molecules from parse, build and decode are one instance while referenced") {
        val random = Random(5)
        for (s in MOLECULE_CORPUS) {
            val m = Molecule.parse(s)
            withClue(s) {
                (Molecule.parse(s) === m) shouldBe true
                (Molecule(m.smiles) === m) shouldBe true
                (Molecule.parse(shuffledSmiles(s, random)) === m) shouldBe true
                (m.toBuilder().build() === m) shouldBe true
                (m.edit {} === m) shouldBe true
                (MoleculeType.decode(MoleculeType.encode(m), SciBag.VERSION) === m) shouldBe true
                (MoleculeType.parse(MoleculeType.format(m)) === m) shouldBe true
            }
        }
        (Molecule.named("ethanol") === Molecule("OCC")) shouldBe true
        ((Molecule("[Na+]") + Molecule("[Cl-]")) === Molecule("[Cl-].[Na+]")) shouldBe true
    }

    test("what a molecule derives is computed once and shared") {
        val a = Molecule("CC(=O)Oc1ccccc1C(=O)O")
        val b = Molecule("O=C(C)Oc1ccccc1C(=O)O")
        (a.formula === b.formula) shouldBe true
        (a.atoms === b.atoms) shouldBe true
    }

    test("parsing from many threads at once gives one instance per molecule") {
        val writings = MOLECULE_CORPUS.flatMap { s -> val r = Random(s.hashCode()); List(8) { shuffledSmiles(s, r) } + s }
        val seen = ConcurrentHashMap<String, MutableSet<Int>>()
        val held = ConcurrentHashMap.newKeySet<Molecule>()                           // referenced, so the pool keeps them
        val pool = Executors.newFixedThreadPool(8)
        try {
            val jobs = (0 until 8).map { t ->
                pool.submit {
                    val r = Random(t)
                    repeat(4) {
                        for (w in writings.shuffled(r)) {
                            val m = Molecule.parse(w)
                            held.add(m)
                            seen.getOrPut(m.smiles) { ConcurrentHashMap.newKeySet() }.add(System.identityHashCode(m))
                        }
                    }
                }
            }
            jobs.forEach { it.get(120, TimeUnit.SECONDS) }
        } finally { pool.shutdownNow() }
        seen.size shouldBe MOLECULE_CORPUS.map { Molecule.parse(it).smiles }.toSet().size
        for ((smiles, ids) in seen) withClue(smiles) { ids.size shouldBe 1 }
    }

    test("entries clear once their molecules are unreferenced") {
        // Molecules nothing else holds: long chains with an unusual end.
        val keys = (0 until 40).map { "C".repeat(300 + it) + "[Te]" }.map { Molecule.parse(it).smiles }
        var left = keys.size
        for (attempt in 0 until 100) {
            System.gc()
            Thread.sleep(20)
            left = keys.count { MoleculePool.find(it) != null }
            if (left == 0) break
        }
        withClue("$left of ${keys.size} unreferenced molecules were still pooled") { left shouldBe 0 }
        val before = MoleculePool.size
        MoleculePool.clearCollected()
        Molecule.parse("C")                                                          // any use clears collected entries
        withClue("entries $before, then ${MoleculePool.size}") { (MoleculePool.size <= before) shouldBe true }
        // And a collected molecule comes back as a new, equal one.
        Molecule.parse(keys[0]).smiles shouldBe keys[0]
    }

    test("with the pool off, equal molecules are separate instances and still equal") {
        MoleculePool.enabled = false
        try {
            val a = Molecule.parse("CCO")
            val b = Molecule.parse("OCC")
            (a === b) shouldBe false
            a shouldBe b
            a.hashCode() shouldBe b.hashCode()
        } finally { MoleculePool.enabled = true }
    }

    // A measurement, not a check: run with -Dki.sci.bench=true. A plate collection with many wells and few compounds.
    test("benchmark: decoding many wells of few compounds, pool on and off").config(enabled = System.getProperty("ki.sci.bench") != null) {
        val compounds = MOLECULE_CORPUS.map { Molecule.parse(it) }.filter { it.atoms.size >= 6 }
        val stored = compounds.map { MoleculeType.encode(it) }
        val wells = 384 * 200
        fun run(pooled: Boolean): Triple<Long, Long, Int> {
            MoleculePool.enabled = pooled
            System.gc(); Thread.sleep(100)
            val heapBefore = Runtime.getRuntime().let { it.totalMemory() - it.freeMemory() }
            val start = System.nanoTime()
            val plate = ArrayList<Molecule>(wells)
            for (w in 0 until wells) {
                val m = MoleculeType.decode(stored[w % stored.size], SciBag.VERSION)
                m.formula; m.mass                                                    // what a table of wells shows
                plate.add(m)
            }
            val ms = (System.nanoTime() - start) / 1_000_000
            System.gc(); Thread.sleep(100)
            val heap = Runtime.getRuntime().let { it.totalMemory() - it.freeMemory() } - heapBefore
            return Triple(ms, heap / 1024, plate.toSet().size)
        }
        try {
            run(true); run(false)                                                    // warm up
            val on = run(true)
            val off = run(false)
            println("Pool benchmark: $wells wells, ${stored.size} compounds")
            println("  pool on : ${on.first} ms, ${on.second} KiB retained")
            println("  pool off: ${off.first} ms, ${off.second} KiB retained")
        } finally { MoleculePool.enabled = true }
    }
})
