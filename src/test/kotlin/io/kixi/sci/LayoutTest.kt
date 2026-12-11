package io.kixi.sci

import io.kotest.assertions.throwables.shouldThrow
import io.kotest.assertions.withClue
import io.kotest.core.spec.style.FunSpec
import io.kotest.matchers.doubles.plusOrMinus
import io.kotest.matchers.shouldBe
import kotlin.math.abs
import kotlin.math.acos
import kotlin.math.hypot
import kotlin.random.Random

/** The default 2D layout (renderer architecture 3.3, milestone 1: steps 1 to 4 and 8) and the Layout value. */
class LayoutTest : FunSpec({

    fun dist(l: Layout, i: Int, j: Int) = hypot(l.points[i].x - l.points[j].x, l.points[i].y - l.points[j].y)

    /** The angle at [b] between [a] and [c], in degrees. */
    fun angle(l: Layout, a: Int, b: Int, c: Int): Double {
        val ax = l.points[a].x - l.points[b].x; val ay = l.points[a].y - l.points[b].y
        val cx = l.points[c].x - l.points[b].x; val cy = l.points[c].y - l.points[b].y
        return Math.toDegrees(acos(((ax * cx + ay * cy) / (hypot(ax, ay) * hypot(cx, cy))).coerceIn(-1.0, 1.0)))
    }

    fun everything(): List<String> = MOLECULE_CORPUS + RING_SET + LAYOUT_SET

    test("every atom gets a point, and no point is NaN") {
        for (s in everything()) {
            val m = Molecule(s)
            withClue(s) {
                m.layout.points.size shouldBe m.atoms.size
                m.layout.smiles shouldBe m.smiles
                m.layout.points.none { it.x.isNaN() || it.y.isNaN() } shouldBe true
            }
        }
    }

    test("every bond is one bond length, except in a bridged system, which is rough") {
        for (s in everything()) {
            val m = Molecule(s)
            val l = m.layout
            val bridged = m.ringSystems.any { it.kind == RingSystemKind.BRIDGED }
            withClue(s) {
                l.rough shouldBe bridged
                if (!bridged) for (b in m.bonds) dist(l, b.a, b.b) shouldBe (1.0 plusOrMinus 1e-6)
            }
        }
    }

    test("benzene is a regular hexagon and naphthalene two of them sharing an edge") {
        val benzene = Molecule("c1ccccc1")
        for (r in benzene.rings) for (i in 0 until 6) angle(benzene.layout, r.atoms[i], r.atoms[(i + 1) % 6], r.atoms[(i + 2) % 6]) shouldBe (120.0 plusOrMinus 1e-6)
        val naphthalene = Molecule("c1ccc2ccccc2c1")
        for (r in naphthalene.rings) for (i in 0 until 6) {
            angle(naphthalene.layout, r.atoms[i], r.atoms[(i + 1) % 6], r.atoms[(i + 2) % 6]) shouldBe (120.0 plusOrMinus 1e-6)
        }
        // The two rings lie on opposite sides of the shared bond.
        val (r1, r2) = naphthalene.rings
        val c1x = r1.atoms.sumOf { naphthalene.layout.points[it].x } / 6
        val c2x = r2.atoms.sumOf { naphthalene.layout.points[it].x } / 6
        val c1y = r1.atoms.sumOf { naphthalene.layout.points[it].y } / 6
        val c2y = r2.atoms.sumOf { naphthalene.layout.points[it].y } / 6
        hypot(c1x - c2x, c1y - c2y) shouldBe (Math.sqrt(3.0) plusOrMinus 1e-6)
    }

    test("a chain zig-zags at 120 degrees and a triple bond or an allene is straight") {
        val hexane = Molecule("CCCCCC")
        for (i in 1..4) angle(hexane.layout, i - 1, i, i + 1) shouldBe (120.0 plusOrMinus 1e-6)
        // Zig-zag: atoms two apart are on opposite sides of the bond between them.
        val l = hexane.layout
        for (i in 1..3) {
            fun side(k: Int) = Math.signum((l.points[i + 1].x - l.points[i].x) * (l.points[k].y - l.points[i].y) -
                    (l.points[i + 1].y - l.points[i].y) * (l.points[k].x - l.points[i].x))
            (side(i - 1) * side(i + 2)) shouldBe -1.0
        }
        val butyne = Molecule("CC#CC")
        angle(butyne.layout, 0, 1, 2) shouldBe (180.0 plusOrMinus 1e-6)
        angle(butyne.layout, 1, 2, 3) shouldBe (180.0 plusOrMinus 1e-6)
        val allene = Molecule("CC=C=CC")
        angle(allene.layout, 1, 2, 3) shouldBe (180.0 plusOrMinus 1e-6)
    }

    test("every stereo double bond is drawn with its configuration, in chains, on rings and in large rings") {
        for (s in everything()) {
            val m = Molecule(s)
            for (st in m.stereoElements.filterIsInstance<DoubleBondStereo>()) withClue("$s $st") {
                drawnConfig(m, m.layout, st) shouldBe st.config
            }
        }
    }

    test("cis and trans really differ") {
        val trans = Molecule("F/C=C/F"); val cis = Molecule("F/C=C\\F")
        dist(trans.layout, 0, 3) shouldBe (Math.sqrt(7.0) plusOrMinus 1e-6)   // F and F across: 120, 120 zig-zag
        dist(cis.layout, 0, 3) shouldBe (2.0 plusOrMinus 1e-6)                // a U: four corners of a hexagon
    }

    test("disconnected parts sit side by side, the largest first, apart") {
        val m = Molecule("O.CCO")
        val l = m.layout
        val water = m.atoms.indices.filter { m.neighbors(it).isEmpty() && m.atoms[it].element.symbol == "O" }.single()
        val ethanol = m.atoms.indices.filter { it != water }
        (ethanol.maxOf { l.points[it].x } + 2.0) shouldBe (l.points[water].x plusOrMinus 1e-9)
        val salt = Molecule("[Na+].[Cl-]").layout
        abs(salt.points[0].x - salt.points[1].x) shouldBe (2.0 plusOrMinus 1e-9)
        salt.points[0].y shouldBe salt.points[1].y
        // GR-7.2: alike in size, the positive ion on the left.
        val na = Molecule("[Na+].[Cl-]").atoms.indexOfFirst { it.charge > 0 }
        (salt.points[na].x < salt.points[1 - na].x) shouldBe true
    }

    test("one molecule has the same layout however it is written") {
        MoleculePool.enabled = false
        try {
            val random = Random(20261211)
            for (s in everything()) {
                val m = Molecule.parse(s)
                repeat(5) {
                    val other = Molecule.parse(shuffledSmiles(s, random))
                    withClue("$s as ${other.smiles}") { other.layout shouldBe m.layout }
                }
            }
        } finally {
            MoleculePool.enabled = true
        }
    }

    test("the layout is computed once and kept with the molecule") {
        val m = Molecule("c1ccccc1CCO")
        (m.layout === m.layout) shouldBe true
        (Molecule("OCCc1ccccc1").layout === m.layout) shouldBe true      // the pool: one instance per molecule
    }

    test("rotated turns about the center; flipped mirrors and swaps every wedge") {
        val l = Layout("CC(O)N", listOf(Point2(0.0, 0.0), Point2(1.0, 0.0), Point2(1.5, -0.866), Point2(1.5, 0.866)),
            listOf(Wedge(1, 1, WedgeKind.UP), Wedge(2, 1, WedgeKind.DOWN), Wedge(0, 1, WedgeKind.EITHER)))
        val r = l.rotated(90.0)
        r.bounds.centerX shouldBe (l.bounds.centerX plusOrMinus 1e-9)
        r.bounds.centerY shouldBe (l.bounds.centerY plusOrMinus 1e-9)
        hypot(r.points[0].x - r.points[1].x, r.points[0].y - r.points[1].y) shouldBe (1.0 plusOrMinus 1e-9)
        r.wedges shouldBe l.wedges
        // Clockwise on the page (y down): the point right of center goes below it.
        val two = Layout("CC", listOf(Point2(0.0, 0.0), Point2(2.0, 0.0))).rotated(90.0)
        two.points[1].x shouldBe (1.0 plusOrMinus 1e-9)
        two.points[1].y shouldBe (1.0 plusOrMinus 1e-9)
        val f = l.flipped()
        f.points.map { it.y } shouldBe l.points.map { it.y }
        f.points[0].x shouldBe (l.bounds.maxX plusOrMinus 1e-9)
        f.wedges.map { it.kind } shouldBe listOf(WedgeKind.DOWN, WedgeKind.UP, WedgeKind.EITHER)
        f.flipped() shouldBe l
    }

    test("onto re-maps a layout written in another atom order to the molecule's own") {
        val m = Molecule("OCC")                         // canonical CCO
        val saved = Layout("OCC", listOf(Point2(0.0, 0.0), Point2(1.0, 0.0), Point2(2.0, 0.0)), listOf(Wedge(0, 1, WedgeKind.UP)))
        val mapped = saved.onto(m)
        mapped.smiles shouldBe m.smiles
        for ((i, a) in m.atoms.withIndex()) {
            val want = if (a.element.symbol == "O") 0.0 else if (m.neighbors(i).size == 2) 1.0 else 2.0
            mapped.points[i].x shouldBe want
        }
        val o = m.atoms.indexOfFirst { it.element.symbol == "O" }
        val mid = m.atoms.indices.first { m.neighbors(it).size == 2 }
        mapped.wedges.single().from shouldBe mid
        setOf(m.bonds[mapped.wedges.single().bond].a, m.bonds[mapped.wedges.single().bond].b) shouldBe setOf(o, mid)
        m.layout.onto(m) shouldBe m.layout
        shouldThrow<SciException> { saved.onto(Molecule("CCN")) }
        shouldThrow<SciException> { Layout("CCO", listOf(Point2(0.0, 0.0))).onto(m) }
    }
})

/** The configuration a layout draws a stereo double bond with, read from its points. */
internal fun drawnConfig(m: Molecule, l: Layout, st: DoubleBondStereo): Config? {
    val b = m.bonds[st.bond]
    fun side(k: Int): Double {
        val p = l.points[b.a]; val q = l.points[b.b]; val r = l.points[k]
        return Math.signum((q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x))
    }
    val s1 = side(st.ref1); val s2 = side(st.ref2)
    if (s1 == 0.0 || s2 == 0.0) return null
    return if (s1 == s2) Config.TOGETHER else Config.OPPOSITE
}

/** Molecules for the layout tests beyond the corpus and the ring set: stereo, branches, crowding. */
internal val LAYOUT_SET: List<String> = listOf(
    "CC(C)CC(C)(C)C", "CCCCCC", "CC#CC", "CC=C=CC", "C/C=C/C", "C/C=C\\C", "C/C=C1\\CCCCC1C", "C/C=C1/CCCCC1C",
    "CC(=O)/C=C(/C)c1ccccc1", "CC(=O)/C=C(\\C)c1ccccc1", "C1CCCCCC/C=C/CCC1", "C1CCCCCC/C=C\\CCC1",
    "C1C/C=C/C/C=C/C/C=C/C1", "OC(=O)/C=C\\C(=O)O", "OC(=O)/C=C/C(=O)O", "c1ccc(cc1)/C=C/c1ccccc1",
    "CC(C)(C)c1ccc(cc1)C(C)(C)C", "C1CCC(CC1)C1CCCCC1", "CC1=C(C(=O)OC)C(C)=CC=C1", "[2H]C([2H])([2H])O",
)
