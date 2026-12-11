package io.kixi.sci.perceive

import io.kixi.sci.Molecule
import io.kixi.sci.Ring
import io.kixi.sci.RingSystem
import io.kixi.sci.RingSystemKind

/**
 * Rings and ring systems (renderer architecture 3.1).
 *
 * 1. Ring bonds are the bonds that are not bridges (removing one leaves its atoms
 *    connected). The ring systems are the connected parts of the ring bonds, so
 *    rings that share only an atom (spiro) are one system.
 * 2. Each system's rings are a minimum cycle basis: the shortest cycles that are
 *    independent over GF(2) (no ring is the sum of others). Candidates are Horton's
 *    cycles: for every atom v and ring bond x-y, the shortest path from v to x, the
 *    bond, and the shortest path from y back to v, kept when the two paths meet only
 *    at v. Shortest paths come from a breadth-first search that visits neighbors in
 *    ascending index order. Candidates are taken shortest first, then by their sorted
 *    atom indexes, and kept when independent of those kept before.
 *
 * Atom indexes are canonical (Molecule.atoms), so every tie breaks the same way for
 * every writing of a molecule. Provenance: Horton (1987), "A polynomial-time algorithm
 * to find the shortest cycle basis of a graph"; GF(2) elimination is textbook linear
 * algebra.
 */
internal object RingPerception {

    class Result(val rings: List<Ring>, val systems: List<RingSystem>)

    fun perceive(m: Molecule): Result {
        val n = m.atoms.size
        val bonds = m.bonds
        if (bonds.isEmpty()) return Result(emptyList(), emptyList())
        val adj = Array(n) { ArrayList<IntArray>() } // (neighbor, bond)
        for (b in bonds) { adj[b.a].add(intArrayOf(b.b, b.index)); adj[b.b].add(intArrayOf(b.a, b.index)) }
        for (l in adj) l.sortWith(compareBy({ it[0] }, { it[1] }))

        val ringBond = ringBonds(n, adj, bonds.size)
        if (ringBond.none { it }) return Result(emptyList(), emptyList())

        // Ring systems: connected parts of the ring bonds.
        val sysOf = IntArray(n) { -1 }
        val systemAtoms = ArrayList<List<Int>>()
        for (s in 0 until n) {
            if (sysOf[s] >= 0 || adj[s].none { ringBond[it[1]] }) continue
            val id = systemAtoms.size
            val atoms = ArrayList<Int>()
            val stack = ArrayDeque<Int>().apply { addLast(s) }
            sysOf[s] = id
            while (stack.isNotEmpty()) {
                val a = stack.removeLast()
                atoms.add(a)
                for (e in adj[a]) if (ringBond[e[1]] && sysOf[e[0]] < 0) { sysOf[e[0]] = id; stack.addLast(e[0]) }
            }
            atoms.sort()
            systemAtoms.add(atoms)
        }

        val allRings = ArrayList<Ring>()
        val perSystem = ArrayList<List<Ring>>()
        for (atoms in systemAtoms) {
            val sysBonds = bonds.filter { ringBond[it.index] && sysOf[it.a] == sysOf[atoms[0]] }.map { it.index }
            val rings = minimumCycleBasis(atoms, sysBonds, adj, ringBond, m)
            perSystem.add(rings)
            allRings.addAll(rings)
        }
        val ringOrder = compareBy<Ring>({ it.size }).thenComparator { a, b -> compareLists(a.atoms.sorted(), b.atoms.sorted()) }
        allRings.sortWith(ringOrder)

        val systems = systemAtoms.mapIndexed { i, atoms ->
            val rings = perSystem[i].sortedWith(ringOrder)
            val sysBonds = bonds.filter { ringBond[it.index] && sysOf[it.a] == i }.map { it.index }
            RingSystem(atoms, sysBonds, rings, kindOf(rings))
        }
        return Result(allRings, systems)
    }

    /** Bonds that lie on a cycle: those that are not bridges (Tarjan's low-link, iterative). */
    private fun ringBonds(n: Int, adj: Array<ArrayList<IntArray>>, bondCount: Int): BooleanArray {
        val disc = IntArray(n) { -1 }
        val low = IntArray(n)
        val bridge = BooleanArray(bondCount)
        var time = 0
        for (root in 0 until n) {
            if (disc[root] >= 0) continue
            // Frames: atom, the bond it was reached by, the next neighbor to look at.
            val atomStack = IntArray(n)
            val viaStack = IntArray(n)
            val nextStack = IntArray(n)
            var top = 0
            atomStack[0] = root; viaStack[0] = -1; nextStack[0] = 0
            disc[root] = time; low[root] = time; time++
            while (top >= 0) {
                val a = atomStack[top]
                if (nextStack[top] < adj[a].size) {
                    val e = adj[a][nextStack[top]++]
                    val to = e[0]; val bond = e[1]
                    if (bond == viaStack[top]) continue
                    if (disc[to] < 0) {
                        disc[to] = time; low[to] = time; time++
                        top++
                        atomStack[top] = to; viaStack[top] = bond; nextStack[top] = 0
                    } else {
                        low[a] = minOf(low[a], disc[to])
                    }
                } else {
                    val via = viaStack[top]
                    top--
                    if (top >= 0) {
                        val parent = atomStack[top]
                        low[parent] = minOf(low[parent], low[a])
                        if (low[a] > disc[parent]) bridge[via] = true
                    }
                }
            }
        }
        return BooleanArray(bondCount) { !bridge[it] }
    }

    private fun minimumCycleBasis(
        atoms: List<Int>, sysBonds: List<Int>, adj: Array<ArrayList<IntArray>>, ringBond: BooleanArray, m: Molecule,
    ): List<Ring> {
        val rank = sysBonds.size - atoms.size + 1
        val local = HashMap<Int, Int>() // global bond -> bit
        for ((i, b) in sysBonds.withIndex()) local[b] = i
        val words = (sysBonds.size + 63) / 64

        class Candidate(val bits: LongArray, val length: Int, val sortedAtoms: List<Int>)
        val seen = HashSet<List<Long>>()
        val candidates = ArrayList<Candidate>()
        val n = m.atoms.size
        val dist = IntArray(n)
        val parentAtom = IntArray(n)
        val parentBond = IntArray(n)
        for (v in atoms) {
            // Breadth-first search over ring bonds from v, neighbors ascending.
            for (a in atoms) { dist[a] = -1; parentAtom[a] = -1; parentBond[a] = -1 }
            dist[v] = 0
            val queue = ArrayDeque<Int>().apply { addLast(v) }
            while (queue.isNotEmpty()) {
                val a = queue.removeFirst()
                for (e in adj[a]) {
                    if (!ringBond[e[1]] || dist[e[0]] >= 0) continue
                    dist[e[0]] = dist[a] + 1; parentAtom[e[0]] = a; parentBond[e[0]] = e[1]
                    queue.addLast(e[0])
                }
            }
            for (b in sysBonds) {
                val bond = m.bonds[b]
                val x = bond.a; val y = bond.b
                if (parentBond[x] == b || parentBond[y] == b) continue
                // The two paths to v must meet only at v.
                val onX = HashSet<Int>()
                var p = x
                while (p != v) { onX.add(p); p = parentAtom[p] }
                var q = y
                var disjoint = true
                while (q != v) { if (q in onX) { disjoint = false; break }; q = parentAtom[q] }
                if (!disjoint) continue
                val bits = LongArray(words)
                val cycleAtoms = ArrayList<Int>()
                fun set(bond: Int) { val i = local[bond]!!; bits[i / 64] = bits[i / 64] or (1L shl (i % 64)) }
                set(b)
                p = x; while (p != v) { set(parentBond[p]); cycleAtoms.add(p); p = parentAtom[p] }
                q = y; while (q != v) { set(parentBond[q]); cycleAtoms.add(q); q = parentAtom[q] }
                cycleAtoms.add(v)
                if (!seen.add(bits.toList())) continue
                candidates.add(Candidate(bits, dist[x] + dist[y] + 1, cycleAtoms.sorted()))
            }
        }
        candidates.sortWith(compareBy<Candidate>({ it.length }).thenComparator { a, b -> compareLists(a.sortedAtoms, b.sortedAtoms) })

        // Greedy over GF(2): keep a candidate when it is not a sum of those kept.
        val basis = HashMap<Int, LongArray>() // pivot bit -> row
        val kept = ArrayList<LongArray>()
        for (c in candidates) {
            if (kept.size == rank) break
            val v = c.bits.copyOf()
            while (true) {
                val pivot = highestBit(v)
                if (pivot < 0) break
                val row = basis[pivot] ?: run { basis[pivot] = v; kept.add(c.bits); null } ?: break
                for (i in v.indices) v[i] = v[i] xor row[i]
            }
        }
        return kept.map { bits -> ringOf(bits, sysBonds, m) }
    }

    private fun highestBit(v: LongArray): Int {
        for (i in v.indices.reversed()) if (v[i] != 0L) return i * 64 + 63 - java.lang.Long.numberOfLeadingZeros(v[i])
        return -1
    }

    /** The ring a cycle's bonds make, in walk order from its lowest atom toward that atom's lower ring neighbor. */
    private fun ringOf(bits: LongArray, sysBonds: List<Int>, m: Molecule): Ring {
        val cycleBonds = sysBonds.filterIndexed { i, _ -> bits[i / 64] and (1L shl (i % 64)) != 0L }
        val next = HashMap<Int, MutableList<Pair<Int, Int>>>() // atom -> (neighbor, bond)
        for (b in cycleBonds) {
            val bond = m.bonds[b]
            next.getOrPut(bond.a) { ArrayList() }.add(bond.b to b)
            next.getOrPut(bond.b) { ArrayList() }.add(bond.a to b)
        }
        val start = next.keys.min()
        val atoms = ArrayList<Int>()
        val bonds = ArrayList<Int>()
        var prev = -1
        var cur = start
        while (true) {
            atoms.add(cur)
            val options = next[cur]!!.sortedBy { it.first }
            val step = if (prev < 0) options[0] else options.first { it.first != prev }
            bonds.add(step.second)
            prev = cur
            cur = step.first
            if (cur == start) break
        }
        return Ring(atoms, bonds)
    }

    /**
     * The hardest way any two rings of a system meet; and a system whose rings share
     * single bonds but cannot lie flat as regular polygons is bridged too. Flat means
     * no bond is in more than two rings, and the ring angles at each atom (a regular
     * k-gon's is 180 - 360/k degrees) add to at most 360, and to exactly 360 at an
     * atom whose bonds are all shared: pyrene's middle atoms have three hexagons
     * (360), cubane's have three squares (270), so cubane is a cage.
     */
    private fun kindOf(rings: List<Ring>): RingSystemKind {
        if (rings.size <= 1) return RingSystemKind.SINGLE
        var kind = RingSystemKind.SINGLE
        for (i in rings.indices) for (j in i + 1 until rings.size) {
            val sharedAtoms = rings[i].atoms.count { it in rings[j].atoms }
            if (sharedAtoms == 0) continue
            val sharedBonds = rings[i].bonds.count { it in rings[j].bonds }
            val k = when {
                sharedAtoms == 1 -> RingSystemKind.SPIRO
                sharedAtoms == 2 && sharedBonds == 1 -> RingSystemKind.FUSED
                else -> RingSystemKind.BRIDGED
            }
            if (k > kind) kind = k
        }
        if (kind == RingSystemKind.FUSED && !flat(rings)) kind = RingSystemKind.BRIDGED
        return kind
    }

    private fun flat(rings: List<Ring>): Boolean {
        val bondRings = HashMap<Int, Int>()
        for (r in rings) for (b in r.bonds) bondRings[b] = (bondRings[b] ?: 0) + 1
        if (bondRings.values.any { it > 2 }) return false
        val angle = HashMap<Int, Double>()
        val bondsAt = HashMap<Int, MutableSet<Int>>()
        for (r in rings) {
            val a = 180.0 - 360.0 / r.size
            for ((i, atom) in r.atoms.withIndex()) {
                angle[atom] = (angle[atom] ?: 0.0) + a
                val set = bondsAt.getOrPut(atom) { HashSet() }
                set.add(r.bonds[i]); set.add(r.bonds[(i - 1 + r.size) % r.size])
            }
        }
        for ((atom, sum) in angle) {
            if (sum > 360.0 + 1e-6) return false
            val interior = bondsAt[atom]!!.all { bondRings[it] == 2 }
            if (interior && sum < 360.0 - 1e-6) return false
        }
        return true
    }

    private fun compareLists(a: List<Int>, b: List<Int>): Int {
        for (i in 0 until minOf(a.size, b.size)) { val c = a[i].compareTo(b[i]); if (c != 0) return c }
        return a.size.compareTo(b.size)
    }
}
