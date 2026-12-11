package io.kixi.sci.layout

import io.kixi.sci.BondOrder
import io.kixi.sci.Config
import io.kixi.sci.DoubleBondStereo
import io.kixi.sci.Layout
import io.kixi.sci.Molecule
import io.kixi.sci.Point2
import io.kixi.sci.Ring
import io.kixi.sci.RingSystem
import io.kixi.sci.RingSystemKind

/**
 * The default 2D layout of a molecule (renderer architecture 3.3; milestone 1 does
 * steps 1 to 4 and 8):
 *
 * 1. **Parts:** the molecule's ring systems, and the chains and substituents
 *    between them.
 * 2. **Ring systems:** the ring that shares atoms with the most others is a regular
 *    polygon; each further ring, the one with the most atoms already placed first,
 *    is closed by an arc of equal bonds between its placed ends, bulging away from
 *    what is placed. For a ring fused across one bond the arc is the regular polygon
 *    on the bond's other side; for a ring that shares a run of atoms (phenalene's
 *    third ring) it is the rest of that polygon. A spiro ring is a regular polygon
 *    pointing away from its shared atom. A bridged system is placed the same way and
 *    then relaxed by a fixed number of spring steps, and the layout is marked rough.
 *    A double bond whose configuration a ring's polygon gets wrong (a trans bond in
 *    a large ring) has one of its atoms turned inward across its ring neighbors.
 * 3. **Chains:** each atom's unplaced neighbors go into the free angle around it: a
 *    chain zig-zags at 120 degrees, triple bonds and cumulated double bonds are
 *    straight, a branch point puts the larger branch where the zig-zag continues,
 *    and a stereo double bond puts each substituent on the side its configuration
 *    says.
 * 4. **Assembly:** start from the largest ring system, or from one end of the
 *    longest chain, and attach the rest outward. A ring system reached across a bond
 *    is laid out on its own and turned so it points away from that bond; of it and
 *    its mirror image, the one that keeps a stereo double bond right, then the one
 *    that crowds less, is used.
 * 8. **Components:** disconnected parts side by side, largest first, and of parts
 *    alike in size the positive one first (GR-7.2).
 *
 * IUPAC 2008's angle rules hold where milestone 1 reaches them: 120 degrees at chain
 * atoms (GR-4.1), straight at triple bonds and allenes (GR-4.1), 120/60/90/90 at a
 * chain atom with two end atoms (GR-4.1.3), a ring substituent on the bisector of the
 * outer angle (GR-4.2.1), two of them 60 degrees apart (GR-4.2.3), and a spiro ring's
 * bisector in line with the other's (GR-4.2.4).
 *
 * Deterministic: atoms, bonds and rings are visited in index order, ties break by
 * index, and the trigonometry is StrictMath's, so every machine gives the same
 * numbers. Coordinates are in bond lengths, x to the right and y down.
 *
 * Provenance: zig-zag chains, polygons fused edge to edge and spiro rings pointing
 * away are the long-standing conventions of structure drawing (IUPAC 2008, GR-1;
 * Helson 1999 surveys them); the arc that closes a ring between placed atoms, the
 * order of placement and the inward turn are our own.
 */
internal class DefaultLayout private constructor(private val m: Molecule) {

    companion object {
        fun of(m: Molecule): Layout = DefaultLayout(m).run()

        /**
         * The space between components' outermost atoms, in bond lengths: room for
         * their labels and about one bond length clear between them (GR-7.3).
         */
        const val COMPONENT_GAP: Double = 2.0

        private const val EPS = 1e-9
        private const val PI = Math.PI
    }

    private val n = m.atoms.size
    private val nbr: Array<IntArray> = Array(n) { a -> m.neighbors(a).sorted().toIntArray() }
    private val x = DoubleArray(n)
    private val y = DoubleArray(n)
    private val placed = BooleanArray(n)
    private val parent = IntArray(n) { -1 }
    private val systems: List<RingSystem> = m.ringSystems
    private val sysOf = IntArray(n) { -1 }.also { arr -> systems.forEachIndexed { i, s -> for (a in s.atoms) arr[a] = i } }
    private val dbStereo: Map<Int, DoubleBondStereo> = m.stereoElements.filterIsInstance<DoubleBondStereo>().associateBy { it.bond }
    private var rough = false
    private val queue = ArrayDeque<Int>()

    private fun run(): Layout {
        if (n == 0) return Layout(m.smiles, emptyList())
        // GR-7.2: the larger part on the left; of parts alike in size, the positive one first.
        val comps = components().sortedWith(compareByDescending<List<Int>> { it.size }
            .thenByDescending { c -> c.sumOf { m.atoms[it].charge } }.thenBy { it[0] })
        var right = 0.0
        for ((i, comp) in comps.withIndex()) {
            layoutComponent(comp)
            val minX = comp.minOf { x[it] }; val maxX = comp.maxOf { x[it] }
            val cy = (comp.minOf { y[it] } + comp.maxOf { y[it] }) / 2
            val dx = (if (i == 0) 0.0 else right + COMPONENT_GAP) - minX
            for (a in comp) { x[a] += dx; y[a] -= cy }
            right = maxX + dx
        }
        // Tidy: no negative zeros, so equal layouts print alike.
        return Layout(m.smiles, (0 until n).map { Point2(x[it] + 0.0, y[it] + 0.0) }, emptyList(), Layout.VERSION, rough)
    }

    private fun components(): List<List<Int>> {
        val seen = BooleanArray(n)
        val out = ArrayList<List<Int>>()
        for (s in 0 until n) {
            if (seen[s]) continue
            val comp = ArrayList<Int>()
            val stack = ArrayDeque<Int>().apply { addLast(s) }
            seen[s] = true
            while (stack.isNotEmpty()) {
                val a = stack.removeLast(); comp.add(a)
                for (b in nbr[a]) if (!seen[b]) { seen[b] = true; stack.addLast(b) }
            }
            comp.sort()
            out.add(comp)
        }
        return out
    }

    private fun layoutComponent(comp: List<Int>) {
        val inComp = BooleanArray(n).also { for (a in comp) it[a] = true }
        val compSystems = systems.indices.filter { inComp[systems[it].atoms[0]] }
        if (compSystems.isNotEmpty()) {
            val seed = compSystems.sortedWith(
                compareByDescending<Int> { systems[it].atoms.size }.thenByDescending { systems[it].rings.size }.thenBy { systems[it].atoms[0] }
            ).first()
            val (lx, ly) = layoutSystem(seed)
            for (a in systems[seed].atoms) { x[a] = lx[a]; y[a] = ly[a]; placed[a] = true }
            for (a in systems[seed].atoms) queue.addLast(a)
        } else {
            val start = chainStart(comp)
            x[start] = 0.0; y[start] = 0.0; placed[start] = true
            queue.addLast(start)
        }
        while (queue.isNotEmpty()) expand(queue.removeFirst())
    }

    /** One end of the longest path of an acyclic component: the lower-indexed end of a diameter. */
    private fun chainStart(comp: List<Int>): Int {
        val u = farthest(comp[0])
        val w = farthest(u)
        return minOf(u, w)
    }

    private fun farthest(from: Int): Int {
        val dist = IntArray(n) { -1 }
        dist[from] = 0
        val q = ArrayDeque<Int>().apply { addLast(from) }
        var best = from
        while (q.isNotEmpty()) {
            val a = q.removeFirst()
            if (dist[a] > dist[best] || (dist[a] == dist[best] && a < best)) best = a
            for (b in nbr[a]) if (dist[b] < 0) { dist[b] = dist[a] + 1; q.addLast(b) }
        }
        return best
    }

    // ---------------------------------------------------------------- expansion

    private fun expand(a: Int) {
        val unplaced = nbr[a].filter { !placed[it] }
        if (unplaced.isEmpty()) return
        val done = nbr[a].filter { placed[it] }
        val order = unplaced.sortedWith(compareByDescending<Int> { sideSize(a, it) }.thenBy { it })
        val angles = anglesFor(a, done, order)
        val tx = DoubleArray(order.size) { x[a] + StrictMath.cos(angles[it]) }
        val ty = DoubleArray(order.size) { y[a] + StrictMath.sin(angles[it]) }
        for ((i, u) in order.withIndex()) {
            if (sysOf[u] >= 0) continue
            x[u] = tx[i]; y[u] = ty[i]; placed[u] = true; parent[u] = a
            queue.addLast(u)
        }
        for ((i, u) in order.withIndex()) {
            if (sysOf[u] < 0 || placed[u]) continue
            attachSystem(sysOf[u], u, a, tx[i], ty[i]) { atom ->
                val k = order.indexOf(atom)
                if (k >= 0 && !placed[atom]) doubleArrayOf(tx[k], ty[k]) else doubleArrayOf(x[atom], y[atom])
            }
        }
    }

    /** The atoms on [u]'s side of the bond [a]-[u] (a bond outside rings, so removing it splits the molecule). */
    private fun sideSize(a: Int, u: Int): Int {
        val seen = BooleanArray(n)
        seen[a] = true; seen[u] = true
        val stack = ArrayDeque<Int>().apply { addLast(u) }
        var count = 0
        while (stack.isNotEmpty()) {
            val v = stack.removeLast(); count++
            for (w in nbr[v]) if (!seen[w]) { seen[w] = true; stack.addLast(w) }
        }
        return count
    }

    /** Directions (radians, y down) from [a] for its unplaced neighbors [order], given its placed neighbors [done]. */
    private fun anglesFor(a: Int, done: List<Int>, order: List<Int>): DoubleArray {
        val k = order.size
        val out = DoubleArray(k)
        if (done.isEmpty()) {
            // The start of a chain: up and to the right, then around.
            for (i in 0 until k) out[i] = -PI / 6 + i * 2 * PI / k
            return out
        }
        if (done.size == 1) {
            val p = done[0]
            val d0 = angleTo(a, p)
            val c1 = d0 + 2 * PI / 3
            val c2 = d0 - 2 * PI / 3
            when (k) {
                1 -> out[0] = if (straight(a, p, order[0])) d0 + PI else chooseSide(p, a, order[0], c1, c2)
                2 -> { out[0] = chooseSide(p, a, order[0], c1, c2); out[1] = if (out[0] == c1) c2 else c1 }
                3 -> {
                    val chain = order.filter { nbr[it].size > 1 }
                    if (chain.size == 1) {
                        // GR-4.1.3: the chain goes on with the zig-zag, the two end atoms 60 degrees apart opposite it.
                        val c = chain[0]
                        val go = chooseSide(p, a, c, c1, c2)
                        val ends = order.filter { it != c }
                        val opposite = if (go == c1) c2 else c1
                        for ((i, u) in order.withIndex()) out[i] = when (u) {
                            c -> go
                            ends[0] -> opposite + PI / 6 * (if (opposite == c1) 1 else -1)
                            else -> opposite - PI / 6 * (if (opposite == c1) 1 else -1)
                        }
                    } else {
                        out[0] = d0 + PI; out[1] = d0 + PI / 2; out[2] = d0 - PI / 2
                    }
                }
                else -> for (i in 0 until k) out[i] = d0 + 2 * PI * (i + 1) / (k + 1)
            }
            return out
        }
        // Into the largest free angle between the placed neighbors.
        val dirs = done.map { norm(angleTo(a, it)) }.sorted()
        var start = dirs.last()
        var gap = dirs[0] + 2 * PI - dirs.last()
        for (i in 0 until dirs.size - 1) {
            val g = dirs[i + 1] - dirs[i]
            if (g > gap + EPS) { gap = g; start = dirs[i] }
        }
        if (k == 2 && sysOf[a] >= 0 && gap > 2 * PI / 3) {
            // GR-4.2.3: two substituents on a ring atom, 60 degrees apart about the outer bisector.
            val mid = start + gap / 2
            out[0] = mid - PI / 6; out[1] = mid + PI / 6
            return out
        }
        for (j in 0 until k) out[j] = start + gap * (j + 1) / (k + 1)
        return out
    }

    /** True when the bonds [a]-[p] and [a]-[u] must be in line: a triple bond, or two double bonds (an allene). */
    private fun straight(a: Int, p: Int, u: Int): Boolean {
        val o1 = m.bondBetween(a, p)!!.order
        val o2 = m.bondBetween(a, u)!!.order
        return o1 == BondOrder.TRIPLE || o2 == BondOrder.TRIPLE || (o1 == BondOrder.DOUBLE && o2 == BondOrder.DOUBLE)
    }

    /** Of the two directions [c1] and [c2] from [a], the one for [u]: the side its stereo needs, else the zig-zag, else the freer. */
    private fun chooseSide(p: Int, a: Int, u: Int, c1: Double, c2: Double): Double {
        val need = requiredSide(p, a, u)
        if (need != null) return if (sideAt(p, a, c1) == need) c1 else c2
        val r = reference(p, a)
        val sr = if (r >= 0) sideOf(p, a, x[r], y[r]) else 0
        var pick = if (sr != 0) { if (sideAt(p, a, c1) == -sr) c1 else c2 } else {
            val x1 = StrictMath.cos(c1); val x2 = StrictMath.cos(c2)
            if (x1 > x2 + EPS) c1 else if (x2 > x1 + EPS) c2 else if (StrictMath.sin(c1) < StrictMath.sin(c2)) c1 else c2
        }
        val other = if (pick == c1) c2 else c1
        if (clearance(a, pick) < 0.6 && clearance(a, other) >= 0.6) pick = other
        return pick
    }

    /**
     * The atom a zig-zag at [a] is measured against, so the chain turns away from it:
     * for a chain atom [p], its own parent; for a ring atom, its ring neighbor with
     * the most bonds (the crowded side), the lower index on a tie.
     */
    private fun reference(p: Int, a: Int): Int {
        if (sysOf[p] < 0 && parent[p] >= 0 && parent[p] != a) return parent[p]
        return nbr[p].filter { it != a && placed[it] }.sortedWith(compareByDescending<Int> { nbr[it].size }.thenBy { it }).firstOrNull() ?: -1
    }

    /**
     * The side of the line [p] to [a] that [u] must be on, when [p]=[a] is a stereo
     * double bond (+1 or -1, as [sideOf] counts), or null.
     */
    private fun requiredSide(p: Int, a: Int, u: Int): Int? {
        val b = m.bondBetween(p, a) ?: return null
        val st = dbStereo[b.index] ?: return null
        val refP = if (b.a == p) st.ref1 else st.ref2
        val refA = if (b.a == p) st.ref2 else st.ref1
        if (!placed[refP]) return null
        val s = sideOf(p, a, x[refP], y[refP])
        if (s == 0) return null
        val want = if (st.config == Config.TOGETHER) s else -s
        return if (u == refA) want else -want
    }

    private fun clearance(a: Int, angle: Double): Double {
        val px = x[a] + StrictMath.cos(angle); val py = y[a] + StrictMath.sin(angle)
        var best = Double.MAX_VALUE
        for (v in 0 until n) if (placed[v] && v != a) best = minOf(best, StrictMath.hypot(x[v] - px, y[v] - py))
        return best
    }

    // ---------------------------------------------------------------- ring systems

    /**
     * Lays out ring system [s] on its own, turns it so [u] (bonded to the placed atom
     * [a]) points back at [a], and puts [u] at ([tx], [ty]). [pos] gives the position
     * of an atom placed or about to be placed by the same expansion.
     */
    private fun attachSystem(s: Int, u: Int, a: Int, tx: Double, ty: Double, pos: (Int) -> DoubleArray) {
        val sys = systems[s]
        val (lx, ly) = layoutSystem(s)
        val inside = nbr[u].filter { sysOf[it] == s }
        val cx = inside.sumOf { lx[it] } / inside.size
        val cy = inside.sumOf { ly[it] } / inside.size
        val out = StrictMath.atan2(ly[u] - cy, lx[u] - cx)
        val turn = StrictMath.atan2(y[a] - ty, x[a] - tx) - out
        val ex = StrictMath.cos(out); val ey = StrictMath.sin(out)
        val ct = StrictMath.cos(turn); val st = StrictMath.sin(turn)

        fun variant(mirror: Boolean): Pair<DoubleArray, DoubleArray> {
            val vx = DoubleArray(n); val vy = DoubleArray(n)
            for (v in sys.atoms) {
                var dx = lx[v] - lx[u]; var dy = ly[v] - ly[u]
                if (mirror) { val d = dx * ex + dy * ey; dx = 2 * d * ex - dx; dy = 2 * d * ey - dy }
                vx[v] = tx + dx * ct - dy * st
                vy[v] = ty + dx * st + dy * ct
            }
            return vx to vy
        }

        val plain = variant(false)
        val mirrored = variant(true)
        val pick = run {
            val okPlain = stereoAcross(a, u, plain, pos)
            val okMirror = stereoAcross(a, u, mirrored, pos)
            if (okPlain != okMirror) return@run if (okPlain) plain else mirrored
            val cPlain = crowding(sys, plain); val cMirror = crowding(sys, mirrored)
            if (cMirror < cPlain - EPS) mirrored else plain
        }
        for (v in sys.atoms) { x[v] = pick.first[v]; y[v] = pick.second[v]; placed[v] = true }
        parent[u] = a
        for (v in sys.atoms) queue.addLast(v)
    }

    /** False when [a]=[u] is a stereo double bond that the system's placement [c] would get wrong. */
    private fun stereoAcross(a: Int, u: Int, c: Pair<DoubleArray, DoubleArray>, pos: (Int) -> DoubleArray): Boolean {
        val b = m.bondBetween(a, u) ?: return true
        val st = dbStereo[b.index] ?: return true
        val refA = if (b.a == a) st.ref1 else st.ref2
        val refU = if (b.a == a) st.ref2 else st.ref1
        if (sysOf[refU] != sysOf[u]) return true
        val ua = c.first[u]; val ub = c.second[u]
        val pa = pos(refA)
        val sA = side(x[a], y[a], ua, ub, pa[0], pa[1])
        val sU = side(x[a], y[a], ua, ub, c.first[refU], c.second[refU])
        if (sA == 0 || sU == 0) return true
        return (sA == sU) == (st.config == Config.TOGETHER)
    }

    private fun crowding(sys: RingSystem, c: Pair<DoubleArray, DoubleArray>): Double {
        var score = 0.0
        for (v in sys.atoms) for (w in 0 until n) {
            if (!placed[w]) continue
            val d = StrictMath.hypot(c.first[v] - x[w], c.second[v] - y[w])
            if (d < 1.0 - EPS) score += 1.0 - d
        }
        return score
    }

    /** Ring system [s] laid out in coordinates of its own: x and y arrays indexed by atom. */
    private fun layoutSystem(s: Int): Pair<DoubleArray, DoubleArray> {
        val sys = systems[s]
        val lx = DoubleArray(n); val ly = DoubleArray(n); val done = BooleanArray(n)
        val rings = sys.rings
        val shares = rings.map { r -> rings.count { o -> o !== r && o.atoms.any { it in r.atoms } } }
        val first = rings.indices.sortedWith(compareByDescending<Int> { shares[it] }.thenByDescending { rings[it].size }.thenBy { it }).first()
        placePolygon(rings[first], 0.0, 0.0, -PI / 2, lx, ly, done)
        val remaining = rings.indices.filter { it != first }.toMutableList()
        while (remaining.isNotEmpty()) {
            val next = remaining.maxWith(compareBy<Int> { i -> rings[i].atoms.count { done[it] } }.thenByDescending { it })
            remaining.remove(next)
            val r = rings[next]
            val have = r.atoms.count { done[it] }
            when {
                have == r.size -> continue
                have == 0 -> placePolygon(r, (sys.atoms.filter { done[it] }.maxOfOrNull { lx[it] } ?: 0.0) + 2.0, 0.0, -PI / 2, lx, ly, done)
                have == 1 -> placeSpiro(r, s, lx, ly, done)
                else -> {
                    val runs = unplacedRuns(r, done)
                    if (runs.size > 1) rough = true
                    for (run in runs) placeArc(r, run, s, lx, ly, done)
                }
            }
        }
        // A bridged system, or any system whose polygons did not close with unit bonds, is relaxed.
        val unequal = sys.bonds.any { b -> StrictMath.abs(StrictMath.hypot(lx[m.bonds[b].a] - lx[m.bonds[b].b], ly[m.bonds[b].a] - ly[m.bonds[b].b]) - 1.0) > 1e-3 }
        if (sys.kind == RingSystemKind.BRIDGED || unequal) { relax(sys, lx, ly); rough = true }
        fixRingDoubleBonds(s, lx, ly)
        return lx to ly
    }

    private fun placePolygon(r: Ring, cx: Double, cy: Double, start: Double, lx: DoubleArray, ly: DoubleArray, done: BooleanArray) {
        val k = r.size
        val radius = 0.5 / StrictMath.sin(PI / k)
        for ((i, a) in r.atoms.withIndex()) {
            val t = start + i * 2 * PI / k
            lx[a] = cx + radius * StrictMath.cos(t); ly[a] = cy + radius * StrictMath.sin(t); done[a] = true
        }
    }

    /** A ring sharing one placed atom: a regular polygon pointing away from what is placed around that atom. */
    private fun placeSpiro(r: Ring, s: Int, lx: DoubleArray, ly: DoubleArray, done: BooleanArray) {
        val shared = r.atoms.first { done[it] }
        val around = nbr[shared].filter { sysOf[it] == s && done[it] }
        val dir = if (around.isEmpty()) 0.0 else
            StrictMath.atan2(ly[shared] - around.sumOf { ly[it] } / around.size, lx[shared] - around.sumOf { lx[it] } / around.size)
        val k = r.size
        val radius = 0.5 / StrictMath.sin(PI / k)
        val cx = lx[shared] + radius * StrictMath.cos(dir)
        val cy = ly[shared] + radius * StrictMath.sin(dir)
        val from = r.atoms.indexOf(shared)
        for (i in 0 until k) {
            val a = r.atoms[(from + i) % k]
            val t = dir + PI + i * 2 * PI / k
            if (!done[a]) { lx[a] = cx + radius * StrictMath.cos(t); ly[a] = cy + radius * StrictMath.sin(t); done[a] = true }
        }
    }

    /** The ring's unplaced atoms as runs in walk order, each between two placed atoms. */
    private fun unplacedRuns(r: Ring, done: BooleanArray): List<List<Int>> {
        val k = r.size
        val start = (0 until k).first { done[r.atoms[it]] }
        val runs = ArrayList<List<Int>>()
        var cur = ArrayList<Int>()
        for (i in 1..k) {
            val a = r.atoms[(start + i) % k]
            if (done[a]) { if (cur.isNotEmpty()) { runs.add(cur); cur = ArrayList() } } else cur.add(a)
        }
        return runs
    }

    /**
     * Places [run], unplaced atoms of ring [r] in walk order, on an arc of unit chords
     * from the placed atom before it to the placed atom after it, bulging away from
     * the placed atoms around those two.
     */
    private fun placeArc(r: Ring, run: List<Int>, s: Int, lx: DoubleArray, ly: DoubleArray, done: BooleanArray) {
        val k = r.size
        val i0 = r.atoms.indexOf(run.first())
        val p = r.atoms[(i0 - 1 + k) % k]
        val q = r.atoms[(i0 + run.size) % k]
        val px = lx[p]; val py = ly[p]; val qx = lx[q]; val qy = ly[q]
        val segments = run.size + 1
        val chord = StrictMath.hypot(qx - px, qy - py)
        if (chord >= segments - 1e-6 || chord < 1e-9) {
            // Too far apart to bend toward (or the same point): a straight line.
            for ((j, a) in run.withIndex()) {
                val t = (j + 1).toDouble() / segments
                lx[a] = px + (qx - px) * t; ly[a] = py + (qy - py) * t; done[a] = true
            }
            rough = true
            return
        }
        // The side away from the placed atoms around p and q.
        val around = (nbr[p].toList() + nbr[q].toList()).filter { it != p && it != q && sysOf[it] == s && done[it] }
        val mx = (px + qx) / 2; val my = (py + qy) / 2
        var nx = -(qy - py) / chord; var ny = (qx - px) / chord
        if (around.isNotEmpty()) {
            val ax = around.sumOf { lx[it] } / around.size - mx
            val ay = around.sumOf { ly[it] } / around.size - my
            if (nx * ax + ny * ay > 0) { nx = -nx; ny = -ny }
        }
        // The circle whose unit chords span the gap: bisection on the radius.
        var lo = 0.5 / StrictMath.sin(PI / segments)
        var hi = 1e6
        repeat(200) {
            val mid = (lo + hi) / 2
            val c = 2 * mid * StrictMath.sin(segments * StrictMath.asin(0.5 / mid))
            if (c < chord) lo = mid else hi = mid
        }
        val radius = (lo + hi) / 2
        val theta = 2 * StrictMath.asin(0.5 / radius)
        val phi = segments * theta
        val ccx = mx - nx * radius * StrictMath.cos(phi / 2)
        val ccy = my - ny * radius * StrictMath.cos(phi / 2)
        val aP = StrictMath.atan2(py - ccy, px - ccx)
        val aA = StrictMath.atan2(ny, nx)
        var diff = aA - aP
        while (diff > PI) diff -= 2 * PI
        while (diff <= -PI) diff += 2 * PI
        val sign = if (diff >= 0) 1.0 else -1.0
        for ((j, a) in run.withIndex()) {
            val t = aP + sign * (j + 1) * theta
            lx[a] = ccx + radius * StrictMath.cos(t); ly[a] = ccy + radius * StrictMath.sin(t); done[a] = true
        }
    }

    /**
     * Spring steps for a bridged system: bonds pull toward one bond length, atoms two
     * bonds apart toward the 120-degree distance, others push apart when closer than
     * two. A fixed number of steps of shrinking size, in index order.
     */
    private fun relax(sys: RingSystem, lx: DoubleArray, ly: DoubleArray) {
        val atoms = sys.atoms
        val bonded = HashSet<Long>()
        val pairs13 = HashSet<Long>()
        fun key(i: Int, j: Int) = minOf(i, j).toLong() shl 32 or maxOf(i, j).toLong()
        for (b in sys.bonds) bonded.add(key(m.bonds[b].a, m.bonds[b].b))
        for (c in atoms) {
            val ns = nbr[c].filter { sysOf[it] == sysOf[c] }
            for (i in ns.indices) for (j in i + 1 until ns.size) pairs13.add(key(ns[i], ns[j]))
        }
        val steps = 600
        val fx = DoubleArray(n); val fy = DoubleArray(n)
        for (step in 0 until steps) {
            for (a in atoms) { fx[a] = 0.0; fy[a] = 0.0 }
            for (i in atoms.indices) for (j in i + 1 until atoms.size) {
                val a = atoms[i]; val b = atoms[j]
                val dx = lx[b] - lx[a]; val dy = ly[b] - ly[a]
                val d = maxOf(StrictMath.hypot(dx, dy), 1e-6)
                val k = key(a, b)
                val f = when {
                    k in bonded -> (d - 1.0) * 1.0
                    k in pairs13 -> (d - StrictMath.sqrt(3.0)) * 0.4
                    d < 2.0 -> (d - 2.0) * 0.3
                    else -> 0.0
                }
                fx[a] += f * dx / d; fy[a] += f * dy / d
                fx[b] -= f * dx / d; fy[b] -= f * dy / d
            }
            val size = 0.02 + 0.3 * (1.0 - step.toDouble() / steps)
            for (a in atoms) {
                lx[a] += (fx[a] * size).coerceIn(-0.2, 0.2)
                ly[a] += (fy[a] * size).coerceIn(-0.2, 0.2)
            }
        }
    }

    /**
     * Stereo double bonds inside ring system [s] that its polygons got wrong (a trans
     * bond in a large ring is cis in a regular polygon): one of the bond's atoms is
     * turned inward, reflected across the line through its two ring neighbors. A
     * substituent outside the ring is always placed opposite the atom's other ring
     * neighbor (the larger free angle), so the check is on ring neighbors alone.
     */
    private fun fixRingDoubleBonds(s: Int, lx: DoubleArray, ly: DoubleArray) {
        for ((bondIndex, st) in dbStereo) {
            val b = m.bonds[bondIndex]
            if (sysOf[b.a] != s || sysOf[b.b] != s || b.index !in systems[s].bonds) continue
            val need = ringConfig(b.a, b.b, st, s) ?: continue
            if (ringConfigNow(b.a, b.b, need.first, need.second, lx, ly) == need.third) continue
            var fixed = false
            for (e in listOf(b.a, b.b).sortedWith(compareBy<Int> { nbr[it].size }.thenBy { it })) {
                val ring = nbr[e].filter { sysOf[it] == s }
                if (ring.size != 2) continue
                val ox = lx[e]; val oy = ly[e]
                reflect(e, ring[0], ring[1], lx, ly)
                if (ringConfigNow(b.a, b.b, need.first, need.second, lx, ly) == need.third) { fixed = true; break }
                lx[e] = ox; ly[e] = oy
            }
            if (!fixed) rough = true
        }
    }

    /**
     * The configuration of ring double bond [a]=[b] stated between ring neighbors:
     * (ring neighbor of a, ring neighbor of b, together?), or null when it cannot be.
     */
    private fun ringConfig(a: Int, b: Int, st: DoubleBondStereo, s: Int): Triple<Int, Int, Boolean>? {
        val bond = m.bondBetween(a, b)!!
        var refA = if (bond.a == a) st.ref1 else st.ref2
        var refB = if (bond.a == a) st.ref2 else st.ref1
        var together = st.config == Config.TOGETHER
        fun inRing(e: Int, other: Int, ref: Int): Int? {
            if (sysOf[ref] == s) return ref
            val ring = nbr[e].filter { it != other && sysOf[it] == s }
            return if (ring.size == 1) ring[0] else null
        }
        val ra = inRing(a, b, refA) ?: return null
        if (ra != refA) together = !together
        refA = ra
        val rb = inRing(b, a, refB) ?: return null
        if (rb != refB) together = !together
        refB = rb
        return Triple(refA, refB, together)
    }

    private fun ringConfigNow(a: Int, b: Int, refA: Int, refB: Int, lx: DoubleArray, ly: DoubleArray): Boolean? {
        val sa = side(lx[a], ly[a], lx[b], ly[b], lx[refA], ly[refA])
        val sb = side(lx[a], ly[a], lx[b], ly[b], lx[refB], ly[refB])
        if (sa == 0 || sb == 0) return null
        return sa == sb
    }

    private fun reflect(e: Int, p: Int, q: Int, lx: DoubleArray, ly: DoubleArray) {
        val dx = lx[q] - lx[p]; val dy = ly[q] - ly[p]
        val len2 = dx * dx + dy * dy
        if (len2 < EPS) return
        val t = ((lx[e] - lx[p]) * dx + (ly[e] - ly[p]) * dy) / len2
        val fx = lx[p] + t * dx; val fy = ly[p] + t * dy
        lx[e] = 2 * fx - lx[e]; ly[e] = 2 * fy - ly[e]
    }

    // ---------------------------------------------------------------- geometry

    private fun angleTo(a: Int, b: Int): Double = StrictMath.atan2(y[b] - y[a], x[b] - x[a])

    private fun norm(t: Double): Double { var r = t % (2 * PI); if (r < 0) r += 2 * PI; return r }

    /** Which side of the line [p] to [a] the point ([qx], [qy]) is on: +1, -1, or 0 on the line. */
    private fun sideOf(p: Int, a: Int, qx: Double, qy: Double): Int = side(x[p], y[p], x[a], y[a], qx, qy)

    private fun sideAt(p: Int, a: Int, angle: Double): Int =
        sideOf(p, a, x[a] + StrictMath.cos(angle), y[a] + StrictMath.sin(angle))

    private fun side(px: Double, py: Double, ax: Double, ay: Double, qx: Double, qy: Double): Int {
        val c = (ax - px) * (qy - py) - (ay - py) * (qx - px)
        return if (c > 1e-7) 1 else if (c < -1e-7) -1 else 0
    }
}
