package io.kixi.sci

/*
 * The read-only view of a molecule's structure: its atoms, bonds and
 * stereochemistry, in the molecule's canonical atom order. Everything here is
 * immutable, and made only by Molecule.
 */

/**
 * One atom of a [Molecule]. [index] is its place in [Molecule.atoms], which is the
 * order the canonical SMILES writes the atoms in.
 *
 * @property isotope The mass number of an atom written with one (`[13C]`), or null.
 * @property hydrogens The hydrogens counted on this atom: the implicit ones, and
 *   explicit ones that carried nothing of their own (`[H]`). A hydrogen that carries
 *   something (an isotope, a charge) is an atom itself.
 * @property aromatic True when the atom is written aromatic (`c`).
 * @property atomClass The SMILES atom class (`[CH3:1]`); 0 for none.
 */
public class Atom internal constructor(
    public val index: Int,
    public val element: Element,
    public val isotope: Int?,
    public val charge: Int,
    public val hydrogens: Int,
    public val aromatic: Boolean,
    public val atomClass: Int,
) {
    override fun equals(other: Any?): Boolean = other is Atom && other.index == index && other.element == element &&
            other.isotope == isotope && other.charge == charge && other.hydrogens == hydrogens &&
            other.aromatic == aromatic && other.atomClass == atomClass

    override fun hashCode(): Int = listOf(index, element.number, isotope, charge, hydrogens, aromatic, atomClass).hashCode()

    /** The atom as SMILES would write it in brackets, with its index: `2:[13CH3]`. */
    override fun toString(): String = buildString {
        append(index).append(":[")
        if (isotope != null) append(isotope)
        append(if (aromatic) element.symbol.lowercase() else element.symbol)
        if (hydrogens > 0) { append('H'); if (hydrogens > 1) append(hydrogens) }
        if (charge != 0) { append(if (charge > 0) '+' else '-'); if (charge != 1 && charge != -1) append(Math.abs(charge)) }
        if (atomClass != 0) append(':').append(atomClass)
        append(']')
    }
}

/** The order of a [Bond]. [AROMATIC] is a bond between two aromatic atoms in a ring. */
public enum class BondOrder { SINGLE, DOUBLE, TRIPLE, QUADRUPLE, AROMATIC }

/**
 * One bond of a [Molecule], between the atoms [a] and [b] (indexes into
 * [Molecule.atoms], [a] the lower). [index] is its place in [Molecule.bonds].
 * Bonds to counted hydrogens ([Atom.hydrogens]) are not bonds here.
 */
public class Bond internal constructor(
    public val index: Int,
    public val a: Int,
    public val b: Int,
    public val order: BondOrder,
) {
    /** The atom at the other end from [atom]. */
    public fun other(atom: Int): Int = if (atom == a) b else a

    override fun equals(other: Any?): Boolean = other is Bond && other.index == index && other.a == a && other.b == b && other.order == order
    override fun hashCode(): Int = listOf(index, a, b, order).hashCode()
    override fun toString(): String = "$index:$a${when (order) { BondOrder.SINGLE -> "-"; BondOrder.DOUBLE -> "="; BondOrder.TRIPLE -> "#"; BondOrder.QUADRUPLE -> "$"; BondOrder.AROMATIC -> ":" }}$b"
}

/** One element of a molecule's stereochemistry: a [Tetrahedral] center or a [DoubleBondStereo]. */
public sealed interface Stereo

/** The way the last three neighbors of a [Tetrahedral] center turn, seen from the first. */
public enum class Winding { CLOCKWISE, ANTICLOCKWISE }

/** Whether the two reference atoms of a [DoubleBondStereo] are on the same side of the bond (cis) or opposite sides (trans). */
public enum class Config { TOGETHER, OPPOSITE }

/**
 * A tetrahedral stereocenter at the atom [center]. [neighbors] are its four
 * neighbors: atom indexes, with [IMPLICIT_H] in place of a counted hydrogen and
 * [LONE_PAIR] in place of the lone pair of a three-connected center (a sulfoxide's
 * sulfur). Looking from `neighbors[0]` toward the center, the other three, in their
 * order, turn in the [winding] direction. SMILES's `@` is [Winding.ANTICLOCKWISE]
 * and `@@` is [Winding.CLOCKWISE].
 */
public class Tetrahedral internal constructor(
    public val center: Int,
    public val neighbors: List<Int>,
    public val winding: Winding,
) : Stereo {
    override fun equals(other: Any?): Boolean = other is Tetrahedral && other.center == center && other.neighbors == neighbors && other.winding == winding
    override fun hashCode(): Int = listOf(center, neighbors, winding).hashCode()
    override fun toString(): String = "Tetrahedral($center, $neighbors, $winding)"

    public companion object {
        /** In [neighbors]: the hydrogen counted on the center. */
        public const val IMPLICIT_H: Int = -1

        /** In [neighbors]: the lone pair of a center with three neighbors. */
        public const val LONE_PAIR: Int = -2
    }
}

/**
 * The configuration of the double bond [bond] (an index into [Molecule.bonds]).
 * [ref1] is a single-bonded neighbor of the bond's atom `a`, [ref2] one of its atom
 * `b`; [config] says whether the two are on the same side of the bond
 * ([Config.TOGETHER], cis) or on opposite sides ([Config.OPPOSITE], trans).
 */
public class DoubleBondStereo internal constructor(
    public val bond: Int,
    public val ref1: Int,
    public val ref2: Int,
    public val config: Config,
) : Stereo {
    override fun equals(other: Any?): Boolean = other is DoubleBondStereo && other.bond == bond && other.ref1 == ref1 && other.ref2 == ref2 && other.config == config
    override fun hashCode(): Int = listOf(bond, ref1, ref2, config).hashCode()
    override fun toString(): String = "DoubleBondStereo(bond $bond, $ref1, $ref2, $config)"
}

internal fun bondOrderOf(order: Int): BondOrder = when (order) {
    SINGLE -> BondOrder.SINGLE
    DOUBLE -> BondOrder.DOUBLE
    TRIPLE -> BondOrder.TRIPLE
    QUADRUPLE -> BondOrder.QUADRUPLE
    else -> BondOrder.AROMATIC
}

internal fun bondOrderNumber(order: BondOrder): Int = when (order) {
    BondOrder.SINGLE -> SINGLE
    BondOrder.DOUBLE -> DOUBLE
    BondOrder.TRIPLE -> TRIPLE
    BondOrder.QUADRUPLE -> QUADRUPLE
    BondOrder.AROMATIC -> AROMATIC
}
