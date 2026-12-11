package io.kixi.sci

/**
 * A molecule being built or edited: the mutable form of [Molecule]. It is not a
 * Molecule; [build] makes one. Usually it is the receiver of [buildMolecule] or
 * [Molecule.edit]:
 *
 * ```
 * val ethanol = buildMolecule { val c1 = atom("C"); val c2 = atom("C"); val o = atom("O"); bond(c1, c2); bond(c2, o) }
 * val ethylamine = ethanol.edit { setElement(2, "N") }
 * ```
 *
 * Atoms and bonds are numbered from 0 in the order they are added; a builder made
 * from a molecule numbers them as [Molecule.atoms] and [Molecule.bonds] do.
 * Removing one renumbers those after it, as a list does.
 *
 * ## Hydrogens
 *
 * An atom's hydrogens are a count, not atoms. Left unset (null), the count follows
 * SMILES: an atom of the organic subset (B, C, N, O, P, S, F, Cl, Br, I) with no
 * charge, isotope or atom class has the hydrogens its bonds leave room for, and
 * every other atom has none (as `[Na]`, `[13C]` and `[N+]` have none in SMILES, so
 * `[13CH4]` is `atom("C", isotope = 13, hydrogens = 4)`).
 *
 * ## What it accepts
 *
 * [build] accepts exactly what SMILES can say and Ki.Sci's reader accepts: it
 * writes the structure as SMILES and reads that, so a built molecule and a parsed
 * one cannot differ, and what the reader refuses is refused here with its message.
 *
 * A builder belongs to its maker: it is never shared between threads or pooled.
 */
public class MoleculeBuilder {

    private class BAtom(var z: Int, var charge: Int, var hydrogens: Int?, var isotope: Int?, var aromatic: Boolean, var atomClass: Int)
    private class BBond(var a: Int, var b: Int, var order: BondOrder)
    private class BTetra(var center: Int, val neighbors: MutableList<Int>, val winding: Winding)
    private class BDouble(var bond: Int, var ref1: Int, var ref2: Int, val config: Config)

    private val atoms = ArrayList<BAtom>()
    private val bonds = ArrayList<BBond>()
    private val tetra = ArrayList<BTetra>()
    private val doubles = ArrayList<BDouble>()

    /** The atoms so far. */
    public val atomCount: Int get() = atoms.size

    /** The bonds so far. */
    public val bondCount: Int get() = bonds.size

    private fun checkAtom(a: Int) { if (a !in atoms.indices) throw SciException("There is no atom $a (the builder has ${atoms.size})") }
    private fun checkBond(b: Int) { if (b !in bonds.indices) throw SciException("There is no bond $b (the builder has ${bonds.size})") }

    /** Adds an atom and returns its index. [hydrogens] left null follows SMILES (see the class description). */
    public fun atom(
        element: Element, charge: Int = 0, hydrogens: Int? = null, isotope: Int? = null,
        aromatic: Boolean = false, atomClass: Int = 0,
    ): Int {
        if (hydrogens != null && hydrogens < 0) throw SciException("An atom cannot have $hydrogens hydrogens")
        atoms.add(BAtom(element.number, charge, hydrogens, isotope, aromatic, atomClass))
        return atoms.size - 1
    }

    /** [atom] with the element named by its symbol (`"C"`, `"Na"`). */
    public fun atom(
        symbol: String, charge: Int = 0, hydrogens: Int? = null, isotope: Int? = null,
        aromatic: Boolean = false, atomClass: Int = 0,
    ): Int = atom(element(symbol), charge, hydrogens, isotope, aromatic, atomClass)

    private fun element(symbol: String): Element = Elements.bySymbol(symbol) ?: throw SciException("Unknown element '$symbol'")

    /** Bonds the atoms [a] and [b] and returns the bond's index. */
    public fun bond(a: Int, b: Int, order: BondOrder = BondOrder.SINGLE): Int {
        checkAtom(a); checkAtom(b)
        if (a == b) throw SciException("An atom cannot bond to itself (atom $a)")
        if (bonds.any { (it.a == a && it.b == b) || (it.a == b && it.b == a) }) throw SciException("Atoms $a and $b are already bonded")
        bonds.add(BBond(a, b, order))
        return bonds.size - 1
    }

    /** Removes the atom [a], its bonds, and the stereochemistry that involved it. Later atoms move down by one. */
    public fun removeAtom(a: Int) {
        checkAtom(a)
        for (i in bonds.indices.reversed()) if (bonds[i].a == a || bonds[i].b == a) removeBond(i)
        tetra.removeAll { it.center == a || a in it.neighbors }
        doubles.removeAll { it.ref1 == a || it.ref2 == a }
        atoms.removeAt(a)
        fun down(x: Int) = if (x > a) x - 1 else x
        for (b in bonds) { b.a = down(b.a); b.b = down(b.b) }
        for (t in tetra) { t.center = down(t.center); for (k in t.neighbors.indices) t.neighbors[k] = down(t.neighbors[k]) }
        for (d in doubles) { d.ref1 = down(d.ref1); d.ref2 = down(d.ref2) }
    }

    /** Removes the bond [b] and the stereochemistry that involved it (at either of its atoms). Later bonds move down by one. */
    public fun removeBond(b: Int) {
        checkBond(b)
        val x = bonds[b].a
        val y = bonds[b].b
        tetra.removeAll { it.center == x || it.center == y }
        doubles.removeAll { d ->
            val db = bonds[d.bond]
            d.bond == b || ((db.a == x || db.b == x || db.a == y || db.b == y) && (d.ref1 == x || d.ref1 == y || d.ref2 == x || d.ref2 == y))
        }
        bonds.removeAt(b)
        for (d in doubles) if (d.bond > b) d.bond--
    }

    /** Makes the atom [a] the element [e]. */
    public fun setElement(a: Int, e: Element) { checkAtom(a); atoms[a].z = e.number }

    /** Makes the atom [a] the element with this [symbol]. */
    public fun setElement(a: Int, symbol: String) { setElement(a, element(symbol)) }

    /** Sets the charge of the atom [a]. */
    public fun setCharge(a: Int, c: Int) { checkAtom(a); atoms[a].charge = c }

    /** Sets the hydrogens of the atom [a]; null follows SMILES again (see the class description). */
    public fun setHydrogens(a: Int, h: Int?) {
        checkAtom(a)
        if (h != null && h < 0) throw SciException("An atom cannot have $h hydrogens")
        atoms[a].hydrogens = h
    }

    /** Sets the isotope of the atom [a] by mass number; null for none. */
    public fun setIsotope(a: Int, massNumber: Int?) { checkAtom(a); atoms[a].isotope = massNumber }

    /** Sets the order of the bond [b]. */
    public fun setOrder(b: Int, order: BondOrder) { checkBond(b); bonds[b].order = order }

    /**
     * Makes the atom [center] a tetrahedral stereocenter (see [Tetrahedral]):
     * [neighbors] are its four neighbors, with [Tetrahedral.IMPLICIT_H] for its one
     * hydrogen or [Tetrahedral.LONE_PAIR] for a lone pair, and looking from the
     * first, the other three turn in the [winding] direction. Replaces what the
     * center had.
     */
    public fun tetrahedral(center: Int, neighbors: List<Int>, winding: Winding) {
        checkAtom(center)
        for (n in neighbors) if (n != Tetrahedral.IMPLICIT_H && n != Tetrahedral.LONE_PAIR) checkAtom(n)
        tetra.removeAll { it.center == center }
        tetra.add(BTetra(center, neighbors.toMutableList(), winding))
    }

    /**
     * Gives the double bond [bond] a configuration (see [DoubleBondStereo]): [ref1]
     * is a single-bonded neighbor of the bond's first atom, [ref2] one of its
     * second, and [config] says whether they are on the same side. Replaces what the
     * bond had.
     */
    public fun doubleBondStereo(bond: Int, ref1: Int, ref2: Int, config: Config) {
        checkBond(bond); checkAtom(ref1); checkAtom(ref2)
        doubles.removeAll { it.bond == bond }
        doubles.add(BDouble(bond, ref1, ref2, config))
    }

    /** Removes the tetrahedral stereochemistry of the atom [center], if it has any. */
    public fun clearTetrahedral(center: Int) { checkAtom(center); tetra.removeAll { it.center == center } }

    /** Removes the configuration of the double bond [bond], if it has one. */
    public fun clearDoubleBondStereo(bond: Int) { checkBond(bond); doubles.removeAll { it.bond == bond } }

    /**
     * Copies the molecule [m] in, unbonded to what is here, and returns where its
     * atoms went: `result[i]` is the index here of `m.atoms[i]`.
     */
    public fun add(m: Molecule): IntArray {
        val base = atoms.size
        val bondBase = bonds.size
        for (a in m.atoms) {
            atoms.add(BAtom(a.element.number, a.charge, if (m.hydrogensImplied(a.index)) null else a.hydrogens, a.isotope, a.aromatic, a.atomClass))
        }
        for (b in m.bonds) bonds.add(BBond(base + b.a, base + b.b, b.order))
        for (s in m.stereoElements) when (s) {
            is Tetrahedral -> tetra.add(BTetra(base + s.center, s.neighbors.map { if (it >= 0) base + it else it }.toMutableList(), s.winding))
            is DoubleBondStereo -> doubles.add(BDouble(bondBase + s.bond, base + s.ref1, base + s.ref2, s.config))
        }
        return IntArray(m.atoms.size) { base + it }
    }

    /**
     * Copies [fragment] in and bonds the atom [at] here to the fragment's atom
     * [from] (an index into `fragment.atoms`). Returns where the fragment's atoms
     * went, as [add] does.
     */
    public fun attach(fragment: Molecule, at: Int, from: Int, order: BondOrder = BondOrder.SINGLE): IntArray {
        checkAtom(at)
        if (from !in fragment.atoms.indices) throw SciException("The fragment has no atom $from (it has ${fragment.atoms.size})")
        val map = add(fragment)
        bond(at, map[from], order)
        return map
    }

    /**
     * The molecule built: checked, put in canonical form, and the instance in use
     * for that molecule when there is one. Throws [SciException] with the reason when
     * the structure is not one SMILES can say.
     */
    public fun build(): Molecule {
        if (atoms.isEmpty()) throw SciException("A molecule has at least one atom")
        val sBonds = bonds.map { SBond(it.a, it.b, bondOrderNumber(it.order)) }
        val ordersAt = Array(atoms.size) { ArrayList<Int>() }
        val nbrAt = Array(atoms.size) { ArrayList<Int>() }
        for (b in sBonds) { ordersAt[b.a].add(b.order); ordersAt[b.b].add(b.order); nbrAt[b.a].add(b.b); nbrAt[b.b].add(b.a) }
        val sAtoms = atoms.mapIndexed { i, a ->
            val probe = SAtom(a.z, a.aromatic, a.isotope ?: 0, a.charge, 0, true, a.atomClass, 0, false)
            val implied = a.charge == 0 && a.isotope == null && a.atomClass == 0 && ORGANIC_VALENCES.containsKey(a.z)
            val h = a.hydrogens ?: if (implied) implicitHydrogens(probe, ordersAt[i]) else 0
            SAtom(a.z, a.aromatic, a.isotope ?: 0, a.charge, h, true, a.atomClass, 0, false)
        }
        for (t in tetra) {
            val atom = sAtoms[t.center]
            val real = t.neighbors.filter { it >= 0 }
            val hs = t.neighbors.count { it == Tetrahedral.IMPLICIT_H }
            val lone = t.neighbors.count { it == Tetrahedral.LONE_PAIR }
            val ok = t.neighbors.size == 4 && real.toSet().size == real.size && real.toSet() == nbrAt[t.center].toSet() &&
                    hs == atom.hCount && hs <= 1 && lone <= 1 && t.neighbors.all { it >= 0 || it == Tetrahedral.IMPLICIT_H || it == Tetrahedral.LONE_PAIR }
            if (!ok) throw SciException(
                "The tetrahedral center at atom ${t.center} needs its four neighbors: the atoms bonded to it (${nbrAt[t.center].sorted()}), " +
                        "IMPLICIT_H for its one hydrogen (it has ${atom.hCount}) or LONE_PAIR; it was given ${t.neighbors}")
            atom.chiral = if (t.winding == Winding.ANTICLOCKWISE) 1 else 2
            atom.order.addAll(t.neighbors)
        }
        val stereo = doubles.map { d ->
            val bond = sBonds[d.bond]
            if (bond.order != DOUBLE) throw SciException("Bond ${d.bond} is not a double bond, so it has no cis or trans")
            fun subs(end: Int, other: Int) = sBonds.filter { it.order == SINGLE && (it.a == end || it.b == end) }.map { it.other(end) }.filter { it != other }
            val s1 = subs(bond.a, bond.b)
            val s2 = subs(bond.b, bond.a)
            if (d.ref1 !in s1 || d.ref2 !in s2 || s1.size > 2 || s2.size > 2) throw SciException(
                "The double bond ${d.bond} (atoms ${bond.a} and ${bond.b}) needs a single-bonded neighbor of atom ${bond.a} (one of $s1) " +
                        "and one of atom ${bond.b} (one of $s2); it was given ${d.ref1} and ${d.ref2}")
            val together = d.config == Config.TOGETHER
            DbStereo(d.bond, bond.a, bond.b, s1.associateWith { it == d.ref1 }, s2.associateWith { (it == d.ref2) == together })
        }
        val g = SGraph(sAtoms, sBonds, stereo)
        return Molecule.parse(SmilesWriter(g, IntArray(g.n) { it }).write().smiles)
    }
}
