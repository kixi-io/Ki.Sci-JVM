package io.kixi.sci

import io.kixi.sci.layout.DefaultLayout
import io.kixi.sci.perceive.Kekulizer
import io.kixi.sci.perceive.RingPerception
import io.kixi.uom.MolarMass
import io.kixi.uom.Quantity
import java.math.BigDecimal
import io.kixi.uom.Unit as KiUnit

/**
 * A molecular structure, read from SMILES: its atoms (element, isotope, charge,
 * hydrogens, aromatic flag, atom class), bonds and stereochemistry (tetrahedral
 * centers and double bonds).
 *
 * ## Equality
 *
 * Two molecules are equal when their canonical SMILES ([smiles]) are, so
 * `OCC` and `C(O)C` are one molecule, and so are `F/C=C/F` and `F\C=C\F`. The
 * canonical form keeps the structure as written: aromatic benzene (`c1ccccc1`) and
 * a Kekulé form (`C1=CC=CC=C1`) are different values, because Ki.Sci has no
 * aromaticity model yet. Explicit hydrogens that carry
 * nothing of their own (`[H]`) are counted on their neighbors, so `[H]C([H])([H])[H]`
 * is `C`.
 *
 * Stereochemistry that is not there is dropped: a center with two equivalent
 * neighbors (`C[C@H](C)C` is `CC(C)C`) and a double bond with two equivalent
 * substituents at one end. An unwritten bond between aromatic atoms outside a ring
 * is single (`c1ccccc1c1ccccc1` is biphenyl), as RDKit, Open Babel and CDK read it.
 * For a three-connected center written first (`[S@](C)(=O)CC`) the lone pair takes
 * the implicit hydrogen's place, first, as Open Babel reads it (RDKit puts it last).
 *
 * Not read: wildcard atoms (`*`), chirality other than tetrahedral (`@`, `@@`,
 * `@TH1`, `@TH2`), and the cis/trans of cumulenes (`F/C=C=C=C/F` reads as
 * `FC=C=C=CF`).
 *
 * ## Masses
 *
 * [mass] is the molar mass from the standard atomic weights (an atom written with an
 * isotope, `[13C]`, counts that isotope's mass), electrons not counted;
 * [monoisotopicMass] uses each element's main isotope and counts the electrons of
 * the net charge, as a mass spectrometer sees the ion.
 *
 * ## Structure
 *
 * A molecule is immutable and always has a structure: [atoms], [bonds] and
 * [stereoElements], in the order the canonical SMILES writes the atoms, so two
 * equal molecules have identical lists however each was written. Edit one with
 * [edit] or [toBuilder], which work on a copy ([MoleculeBuilder]); make one from
 * nothing with [buildMolecule]. A chemical without a structure is a [Formula].
 *
 * ## One instance per molecule
 *
 * [parse], [MoleculeBuilder.build] and RevDB's decoding return the instance already
 * in use for a molecule when there is one (held weakly, so unused molecules are
 * collected). What a molecule derives (formula, masses, name) is computed once.
 * Equality is by value: never compare molecules with `===`.
 *
 * As a value of the `sci` type bag it is written `.smiles("CCO")`, stored as its
 * canonical SMILES, and indexed in the order of that text.
 */
public class Molecule private constructor(
    /** The canonical SMILES. */
    public val smiles: String,
    /** The graph read from [smiles]: its atom i is the i-th atom that text writes. */
    private val g: SGraph,
) {
    /** The atoms, in the order the canonical SMILES writes them. */
    public val atoms: List<Atom> by lazy {
        g.atoms.mapIndexed { i, a ->
            Atom(i, Elements.byNumber(a.z)!!, a.isotope.takeIf { it != 0 }, a.charge, a.hCount, a.aromatic, a.atomClass)
        }
    }

    /** The bonds between [atoms] (not those to counted hydrogens), in the order the canonical SMILES makes them. */
    public val bonds: List<Bond> by lazy {
        g.bonds.mapIndexed { i, b -> Bond(i, minOf(b.a, b.b), maxOf(b.a, b.b), bondOrderOf(b.order)) }
    }

    /** The stereochemistry: tetrahedral centers by atom, then stereo double bonds by bond. */
    public val stereoElements: List<Stereo> by lazy {
        val out = ArrayList<Stereo>()
        for ((i, a) in g.atoms.withIndex()) {
            if (a.chiral != 0) out.add(Tetrahedral(i, a.order.toList(), if (a.chiral == 1) Winding.ANTICLOCKWISE else Winding.CLOCKWISE))
        }
        for (st in g.stereo.sortedBy { it.bond }) {
            val low = bonds[st.bond].a
            val sideA = if (st.d1 == low) st.side1 else st.side2
            val sideB = if (st.d1 == low) st.side2 else st.side1
            val ref1 = sideA.keys.min()
            val ref2 = sideB.keys.min()
            out.add(DoubleBondStereo(st.bond, ref1, ref2, if (sideA[ref1] == sideB[ref2]) Config.TOGETHER else Config.OPPOSITE))
        }
        out
    }

    /** The bond between the atoms [a] and [b], or null when they are not bonded. */
    public fun bondBetween(a: Int, b: Int): Bond? {
        if (a !in 0 until g.n || b !in 0 until g.n) return null
        val i = g.bondBetween(a, b)
        return if (i < 0) null else bonds[i]
    }

    /** The atoms bonded to [atom], in bond order. */
    public fun neighbors(atom: Int): List<Int> = g.nbr[atom].toList()

    /** The common name of this molecule ([CommonCompounds]: Tris, glucose), or null when it has none there. */
    public val name: String? by lazy { CommonCompounds.nameOf(this) }

    /** The molecular formula: every atom, hydrogens included, and the net charge. Isotopes are not part of a formula. */
    public val formula: Formula by lazy {
        val counts = HashMap<Element, Int>()
        val h = Elements.byNumber(1)!!
        for (a in g.atoms) {
            val e = Elements.byNumber(a.z)!!
            counts[e] = (counts[e] ?: 0) + 1
            if (a.hCount > 0) counts[h] = (counts[h] ?: 0) + a.hCount
        }
        Formula.of(counts, charge)
    }

    /** The net charge. */
    public val charge: Int get() = g.atoms.sumOf { it.charge }

    /** The molar mass, in Da: standard atomic weights, isotope masses where an atom names one, no electrons. */
    public val mass: Quantity<MolarMass> get() = Quantity(massValue, KiUnit.Da)

    internal val massValue: BigDecimal by lazy {
        val h = Elements.byNumber(1)!!.weightValue
        g.atoms.fold(BigDecimal.ZERO) { sum, a ->
            val atom = if (a.isotope != 0) Isotopes.find(a.z, a.isotope)!!.massValue else Elements.byNumber(a.z)!!.weightValue
            sum + atom + h.multiply(BigDecimal(a.hCount))
        }
    }

    /** The monoisotopic mass, in Da: main isotopes (or the isotope an atom names), less the electrons of a positive charge. */
    public val monoisotopicMass: Quantity<MolarMass> get() = Quantity(monoisotopicValue, KiUnit.Da)

    internal val monoisotopicValue: BigDecimal by lazy {
        val h = Elements.byNumber(1)!!.monoisotopicValue
        g.atoms.fold(BigDecimal.ZERO) { sum, a ->
            val atom = if (a.isotope != 0) Isotopes.find(a.z, a.isotope)!!.massValue else Elements.byNumber(a.z)!!.monoisotopicValue
            sum + atom + h.multiply(BigDecimal(a.hCount))
        } - Formula.ELECTRON_MASS_U.multiply(BigDecimal(charge))
    }

    /** Every atom, hydrogens included. */
    public val atomCount: Int get() = g.atoms.size + g.atoms.sumOf { it.hCount }

    /** The atoms other than hydrogen. */
    public val heavyAtomCount: Int get() = g.atoms.count { it.z != 1 }

    /** The bonds between written atoms (bonds to counted hydrogens are not included). */
    public val bondCount: Int get() = g.bonds.size

    /** The disconnected parts (`[Na+].[Cl-]` has two). */
    public val components: Int by lazy {
        val parent = IntArray(g.n) { it }
        fun find(x: Int): Int { var r = x; while (parent[r] != r) { parent[r] = parent[parent[r]]; r = parent[r] }; return r }
        for (b in g.bonds) { val x = find(b.a); val y = find(b.b); if (x != y) parent[x] = y }
        (0 until g.n).count { find(it) == it }
    }

    /** The number of rings (the cycle rank: bonds − atoms + components). */
    public val ringCount: Int get() = g.bonds.size - g.n + components

    /** True when any atom is written aromatic. */
    public val aromatic: Boolean get() = g.atoms.any { it.aromatic }

    /** True when the molecule has stereochemistry: a tetrahedral center or a stereo double bond. */
    public val stereo: Boolean get() = g.atoms.any { it.chiral != 0 } || g.stereo.isNotEmpty()

    private val perceivedRings by lazy { RingPerception.perceive(this) }

    /**
     * The rings: a minimum cycle basis (the smallest set of shortest rings from which
     * every ring of the molecule can be made), shortest first, then by their lowest
     * atom indexes. Naphthalene has two six-membered rings, norbornane two five-membered
     * ones. There are always [ringCount] of them.
     */
    public val rings: List<Ring> get() = perceivedRings.rings

    /** The [rings] grouped where they share atoms, in the order of their lowest atom. */
    public val ringSystems: List<RingSystem> get() = perceivedRings.systems

    /**
     * The bond orders with every [BondOrder.AROMATIC] bond made single or double, so
     * that `c1ccccc1` can be drawn with alternating bonds; for each bond, in [bonds]
     * order. Null when the aromatic atoms cannot be given alternating bonds (a
     * molecule written with an impossible aromatic ring). Only a drawing uses this:
     * the molecule, its canonical SMILES and its equality are unchanged.
     */
    public val kekuleOrders: List<BondOrder>? by lazy { Kekulizer.kekulize(this) }

    /**
     * The default 2D layout: computed from the structure the first time it is asked
     * for, then kept with the molecule, so a molecule shown many times (one compound
     * in many wells) is laid out once. Written in [smiles], so `layout.points[i]` is
     * where `atoms[i]` sits. See [Layout].
     */
    public val layout: Layout by lazy { DefaultLayout.of(this) }

    override fun equals(other: Any?): Boolean = other is Molecule && other.smiles == smiles
    override fun hashCode(): Int = smiles.hashCode()
    override fun toString(): String = smiles

    /** A copy of this molecule with [block]'s changes: `m.edit { setElement(0, "N") }`. */
    public fun edit(block: MoleculeBuilder.() -> Unit): Molecule = toBuilder().apply(block).build()

    /**
     * A builder holding a copy of this molecule, its atoms and bonds numbered as
     * [atoms] and [bonds] are. An atom whose hydrogens are the ones SMILES would
     * imply keeps following that rule as bonds change; one written with its own
     * count (`[NH4+]`, `[13CH4]`) keeps the count.
     */
    public fun toBuilder(): MoleculeBuilder = MoleculeBuilder().also { it.add(this) }

    /** This molecule and [other] as one, as disconnected components: a salt, a mixture. */
    public operator fun plus(other: Molecule): Molecule = parse("$smiles.${other.smiles}")

    /** True when [atom]'s hydrogens are the ones SMILES implies for an atom written without brackets. */
    internal fun hydrogensImplied(atom: Int): Boolean {
        val a = g.atoms[atom]
        return a.isotope == 0 && a.charge == 0 && a.atomClass == 0 && ORGANIC_VALENCES.containsKey(a.z) &&
                a.hCount == implicitHydrogens(g, atom)
    }

    public companion object {

        /** `Molecule("CCO")`: the same as [parse]. */
        @JvmStatic
        public operator fun invoke(smiles: String): Molecule = parse(smiles)

        /** Reads SMILES and puts it in canonical form. Throws [SciException] saying where and why. */
        @JvmStatic
        public fun parse(smiles: String): Molecule {
            // Text that is a molecule in use's canonical form is that molecule.
            MoleculePool.find(smiles)?.let { return it }
            return ofCanonical(SmilesCanon.canonical(SmilesReader.read(smiles)).smiles)
        }

        /** [parse], or null. */
        @JvmStatic
        public fun parseOrNull(smiles: String): Molecule? = try { parse(smiles) } catch (e: SciException) { null }

        /** The molecule with the common name [name] ([CommonCompounds]), or null. */
        @JvmStatic
        public fun named(name: String): Molecule? = CommonCompounds.lookup(name)

        /**
         * A molecule from a string this library wrote as canonical SMILES (RevDB's
         * stored form): the instance in use when there is one, otherwise read, but
         * not searched again. A change to the canonical form raises the bag's
         * version, so stored strings stay canonical for their version.
         */
        internal fun ofCanonical(smiles: String): Molecule =
            MoleculePool.intern(smiles) { Molecule(smiles, SmilesReader.read(smiles)) }
    }
}

/** A molecule built by [block]: `buildMolecule { val c = atom("C"); val o = atom("O"); bond(c, o) }` is methanol. */
public fun buildMolecule(block: MoleculeBuilder.() -> Unit): Molecule = MoleculeBuilder().apply(block).build()
