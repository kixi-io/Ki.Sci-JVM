package io.kixi.sci

/*
 * The rings of a molecule, as Molecule.rings and Molecule.ringSystems give them.
 * Perception is in io.kixi.sci.perceive.
 */

/**
 * One ring of a [Molecule]: its atoms in walk order and the bonds between them.
 * [atoms] starts at the ring's lowest atom index and goes toward the lower of that
 * atom's two neighbors in the ring; `bonds[i]` joins `atoms[i]` and `atoms[i + 1]`
 * (the last joins the last atom and the first). Indexes are into [Molecule.atoms]
 * and [Molecule.bonds].
 */
public class Ring internal constructor(
    public val atoms: List<Int>,
    public val bonds: List<Int>,
) {
    /** The number of atoms (and of bonds). */
    public val size: Int get() = atoms.size

    override fun equals(other: Any?): Boolean = other is Ring && other.atoms == atoms && other.bonds == bonds
    override fun hashCode(): Int = atoms.hashCode() * 31 + bonds.hashCode()
    override fun toString(): String = "Ring$atoms"
}

/**
 * How the rings of a [RingSystem] meet, from simplest to hardest to draw; a system
 * is the hardest kind any two of its rings make.
 */
public enum class RingSystemKind {
    /** One ring. */
    SINGLE,

    /** Rings that share one atom (spiro[4.5]decane). */
    SPIRO,

    /** Rings that share one bond and lie flat as regular polygons (naphthalene, pyrene). */
    FUSED,

    /** Rings that share more than one bond (norbornane, adamantane), or that cannot lie flat (cubane). */
    BRIDGED,
}

/**
 * Rings that share atoms, taken together: naphthalene's two rings are one system,
 * biphenyl's are two. [atoms] and [bonds] are ascending; [rings] are in the order of
 * [Molecule.rings].
 */
public class RingSystem internal constructor(
    public val atoms: List<Int>,
    public val bonds: List<Int>,
    public val rings: List<Ring>,
    public val kind: RingSystemKind,
) {
    override fun equals(other: Any?): Boolean = other is RingSystem && other.atoms == atoms && other.bonds == bonds &&
            other.rings == rings && other.kind == kind
    override fun hashCode(): Int = listOf(atoms, bonds, rings, kind).hashCode()
    override fun toString(): String = "RingSystem($kind, $atoms)"
}
