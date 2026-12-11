package io.kixi.sci.perceive

import io.kixi.sci.BondOrder
import io.kixi.sci.Molecule

/**
 * Kekulization (renderer architecture 3.2, the study's P3 step A): alternating single
 * and double bonds for the aromatic bonds of a molecule, for drawing.
 *
 * 1. Each atom with an aromatic bond either takes a double bond from its aromatic
 *    bonds or not. It takes one when its valence has room for one more bond: the
 *    bonds it already has (an aromatic bond counts one) and its hydrogens, against
 *    the smallest normal valence of its element at its charge that is not below
 *    them. So pyridine's `n` takes one and pyrrole's `[nH]` does not; furan's `o` and
 *    thiophene's `s` do not; `[n+]` (pyridinium) does; `[cH-]` (cyclopentadienide)
 *    does not; a ring carbon with an exocyclic `=O` (2-pyridone's) does not.
 * 2. The aromatic bonds between atoms that take one are matched: a maximum matching
 *    by augmenting paths (Edmonds' blossoms, so odd rings such as azulene's work),
 *    from a first matching made greedily, atoms and bonds visited in index order.
 * 3. A perfect matching gives every aromatic bond its order (matched: double, the
 *    rest single). Without one the molecule cannot be kekulized and the result is
 *    null; the molecule itself is unchanged, and parsing never fails for it.
 *
 * Nothing here changes a canonical SMILES. Provenance: the valence rule follows
 * OpenSMILES's reading of aromatic atoms; the matching is Edmonds (1965), "Paths,
 * trees, and flowers", in its usual textbook form.
 */
internal object Kekulizer {

    fun kekulize(m: Molecule): List<BondOrder>? {
        val orders = m.bonds.map { it.order }
        if (orders.none { it == BondOrder.AROMATIC }) return orders
        val n = m.atoms.size
        val aromaticBonds = IntArray(n)
        val otherOrders = IntArray(n)
        for (b in m.bonds) {
            if (b.order == BondOrder.AROMATIC) { aromaticBonds[b.a]++; aromaticBonds[b.b]++ }
            else { val o = numeric(b.order); otherOrders[b.a] += o; otherOrders[b.b] += o }
        }
        val needs = BooleanArray(n) { a ->
            aromaticBonds[a] > 0 && takesDouble(m.atoms[a].element.number, m.atoms[a].charge,
                aromaticBonds[a] + otherOrders[a] + m.atoms[a].hydrogens)
        }
        val local = IntArray(n) { -1 }
        val members = ArrayList<Int>()
        for (a in 0 until n) if (needs[a]) { local[a] = members.size; members.add(a) }
        val adj = Array(members.size) { ArrayList<Int>() }
        val bondAt = HashMap<Long, Int>()
        for (b in m.bonds) {
            if (b.order != BondOrder.AROMATIC || !needs[b.a] || !needs[b.b]) continue
            val x = local[b.a]; val y = local[b.b]
            adj[x].add(y); adj[y].add(x)
            bondAt[key(x, y)] = b.index
        }
        for (l in adj) l.sort()
        val match = Matching(adj).maximum()
        if (match.any { it < 0 }) return null
        val out = orders.toMutableList()
        for ((i, b) in m.bonds.withIndex()) if (b.order == BondOrder.AROMATIC) out[i] = BondOrder.SINGLE
        for (x in match.indices) {
            val y = match[x]
            if (x < y) out[bondAt[key(x, y)]!!] = BondOrder.DOUBLE
        }
        return out
    }

    private fun key(x: Int, y: Int): Long = minOf(x, y).toLong() shl 32 or maxOf(x, y).toLong()

    private fun numeric(o: BondOrder): Int = when (o) {
        BondOrder.SINGLE -> 1; BondOrder.DOUBLE -> 2; BondOrder.TRIPLE -> 3; BondOrder.QUADRUPLE -> 4; BondOrder.AROMATIC -> 1
    }

    /** True when an atom of element [z] and [charge], whose bonds and hydrogens add to [used], has room for one more bond. */
    internal fun takesDouble(z: Int, charge: Int, used: Int): Boolean {
        val valences = valences(z, charge) ?: return false
        val v = valences.firstOrNull { it >= used } ?: return false
        return v > used
    }

    /** Normal valences of the elements that can be written aromatic, shifted by charge as their isoelectronic neighbors' are. */
    private fun valences(z: Int, q: Int): IntArray? = when (z) {
        6 -> intArrayOf(4 - Math.abs(q))                                   // C+ and C- are three-valent
        5 -> intArrayOf(3 - q)                                             // B- is four-valent
        7, 15, 33 -> if (q > 0) intArrayOf(3 + q, 5 + q) else if (q < 0) intArrayOf(3 + q) else intArrayOf(3, 5)
        8 -> intArrayOf(2 + q)                                             // O+ three, O- one
        16, 34, 52 -> if (q > 0) intArrayOf(2 + q, 4 + q, 6 + q) else if (q < 0) intArrayOf(2 + q) else intArrayOf(2, 4, 6)
        else -> null
    }.takeIf { v -> v != null && v.all { it >= 0 } }

    /** A maximum matching in a general graph: greedy first, then augmenting paths with blossoms contracted. */
    private class Matching(val adj: Array<ArrayList<Int>>) {
        val n = adj.size
        val match = IntArray(n) { -1 }
        val parent = IntArray(n)
        val base = IntArray(n)
        val used = BooleanArray(n)
        val blossom = BooleanArray(n)

        fun maximum(): IntArray {
            for (v in 0 until n) {
                if (match[v] >= 0) continue
                for (u in adj[v]) if (match[u] < 0) { match[v] = u; match[u] = v; break }
            }
            for (v in 0 until n) {
                if (match[v] >= 0) continue
                var u = findPath(v)
                while (u >= 0) {
                    val pv = parent[u]
                    val ppv = match[pv]
                    match[u] = pv; match[pv] = u
                    u = ppv
                }
            }
            return match
        }

        private fun lca(a0: Int, b0: Int): Int {
            val seen = BooleanArray(n)
            var a = a0
            while (true) {
                a = base[a]; seen[a] = true
                if (match[a] < 0) break
                a = parent[match[a]]
            }
            var b = b0
            while (true) {
                b = base[b]
                if (seen[b]) return b
                b = parent[match[b]]
            }
        }

        private fun markPath(v0: Int, b: Int, child0: Int) {
            var v = v0
            var child = child0
            while (base[v] != b) {
                blossom[base[v]] = true; blossom[base[match[v]]] = true
                parent[v] = child
                child = match[v]
                v = parent[match[v]]
            }
        }

        private fun findPath(root: Int): Int {
            used.fill(false); parent.fill(-1)
            for (i in 0 until n) base[i] = i
            used[root] = true
            val queue = ArrayDeque<Int>().apply { addLast(root) }
            while (queue.isNotEmpty()) {
                val v = queue.removeFirst()
                for (to in adj[v]) {
                    if (base[v] == base[to] || match[v] == to) continue
                    if (to == root || (match[to] >= 0 && parent[match[to]] >= 0)) {
                        val cur = lca(v, to)
                        blossom.fill(false)
                        markPath(v, cur, to)
                        markPath(to, cur, v)
                        for (i in 0 until n) {
                            if (blossom[base[i]]) {
                                base[i] = cur
                                if (!used[i]) { used[i] = true; queue.addLast(i) }
                            }
                        }
                    } else if (parent[to] < 0) {
                        parent[to] = v
                        if (match[to] < 0) return to
                        used[match[to]] = true
                        queue.addLast(match[to])
                    }
                }
            }
            return -1
        }
    }
}
