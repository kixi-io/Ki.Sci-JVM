package io.kixi.sci

/**
 * A point of a 2D [Layout], in bond lengths: a typical bond is 1.0 long. x grows to
 * the right and y grows down, as on a page and in SVG, so a drawing is never
 * mirrored on its way to the screen.
 */
public class Point2(public val x: Double, public val y: Double) {
    override fun equals(other: Any?): Boolean = other is Point2 && other.x == x && other.y == y
    override fun hashCode(): Int = x.hashCode() * 31 + y.hashCode()
    override fun toString(): String = "($x, $y)"
}

/** What a [Wedge] says about the bond's far end: toward the viewer, away, or not known. */
public enum class WedgeKind {
    /** A solid wedge: the far atom is above the plane. */
    UP,

    /** A hashed wedge: the far atom is below the plane. */
    DOWN,

    /** A wavy bond: the configuration is not known. */
    EITHER,
}

/** A stereo bond of a [Layout]: [bond] is drawn as [kind], its narrow end at the atom [from]. */
public class Wedge(public val bond: Int, public val from: Int, public val kind: WedgeKind) {
    override fun equals(other: Any?): Boolean = other is Wedge && other.bond == bond && other.from == from && other.kind == kind
    override fun hashCode(): Int = listOf(bond, from, kind).hashCode()
    override fun toString(): String = "Wedge($bond from $from, $kind)"
}

/**
 * Where a molecule's atoms sit in a 2D drawing: a geometry value, separate from the
 * molecule (renderer architecture 3.3).
 *
 * [points] follow the atom order of [smiles], which the layout carries so that it
 * describes itself: a change to canonical order never breaks a saved layout, and
 * [onto] re-maps it to a molecule's own order. The default layout,
 * [Molecule.layout], is written in the molecule's canonical SMILES, so its
 * `points[i]` is `molecule.atoms[i]`.
 *
 * Coordinates are in bond lengths, not Ångströms and not points; whoever draws the
 * layout scales it. x grows to the right and y down.
 *
 * [wedges] say how stereocenters are drawn (from milestone 3; empty until then).
 * [version] is the version of the algorithm that made a computed layout
 * ([VERSION]); scene caches and snapshot files key on it. [rough] is true when part
 * of the drawing was placed by a fallback that does not promise a clean picture (a
 * bridged ring system with no template).
 */
public class Layout(
    public val smiles: String,
    public val points: List<Point2>,
    public val wedges: List<Wedge> = emptyList(),
    public val version: Int = VERSION,
    public val rough: Boolean = false,
) {
    /** The smallest box holding every point. */
    public val bounds: Bounds by lazy {
        if (points.isEmpty()) Bounds(0.0, 0.0, 0.0, 0.0)
        else Bounds(points.minOf { it.x }, points.minOf { it.y }, points.maxOf { it.x }, points.maxOf { it.y })
    }

    /**
     * This layout turned in the plane by [degrees], clockwise as seen on the page,
     * about the center of its [bounds]. A turn in the plane never changes what the
     * drawing shows, so wedges stay as they are.
     */
    public fun rotated(degrees: Double): Layout {
        val r = StrictMath.toRadians(degrees)
        val c = StrictMath.cos(r); val s = StrictMath.sin(r)
        val cx = bounds.centerX; val cy = bounds.centerY
        return Layout(smiles, points.map {
            val dx = it.x - cx; val dy = it.y - cy
            Point2(cx + dx * c - dy * s, cy + dx * s + dy * c)
        }, wedges, version, rough)
    }

    /**
     * This layout turned over: mirrored left to right about the center of its
     * [bounds], with every wedge swapped between [WedgeKind.UP] and
     * [WedgeKind.DOWN]. A flip is a half turn out of the plane, so what was in front
     * is now behind, and the drawing still shows the same molecule, never its mirror
     * image (renderer architecture 5.4). This is the only way to mirror a drawing.
     */
    public fun flipped(): Layout {
        val sx = bounds.minX + bounds.maxX
        return Layout(smiles, points.map { Point2(sx - it.x, it.y) }, wedges.map {
            Wedge(it.bond, it.from, when (it.kind) { WedgeKind.UP -> WedgeKind.DOWN; WedgeKind.DOWN -> WedgeKind.UP; WedgeKind.EITHER -> WedgeKind.EITHER })
        }, version, rough)
    }

    /**
     * This layout in [molecule]'s canonical atom order, written in its canonical
     * SMILES. Throws [SciException] when the layout is of another molecule or its
     * points do not match its atoms.
     */
    public fun onto(molecule: Molecule): Layout {
        if (smiles == molecule.smiles) {
            if (points.size != molecule.atoms.size) throw SciException("A layout of ${molecule.smiles} has ${points.size} points for ${molecule.atoms.size} atoms")
            return this
        }
        val g = SmilesReader.read(smiles)
        if (g.n != points.size) throw SciException("A layout of $smiles has ${points.size} points for ${g.n} atoms")
        val canon = SmilesCanon.canonical(g)
        if (canon.smiles != molecule.smiles) throw SciException("A layout of $smiles is not a layout of ${molecule.smiles}")
        val order = canon.writeOrder               // canonical atom k is the layout's atom order[k]
        val at = IntArray(g.n).also { for ((k, old) in order.withIndex()) it[old] = k }
        val mapped = order.map { points[it] }
        val mappedWedges = wedges.map { w ->
            val b = g.bonds[w.bond]
            val nb = molecule.bondBetween(at[b.a], at[b.b]) ?: throw SciException("A wedge of $smiles names a bond that $molecule lacks")
            Wedge(nb.index, at[w.from], w.kind)
        }
        return Layout(molecule.smiles, mapped, mappedWedges, version, rough)
    }

    override fun equals(other: Any?): Boolean = other is Layout && other.smiles == smiles && other.points == points &&
            other.wedges == wedges && other.version == version && other.rough == rough
    override fun hashCode(): Int = listOf(smiles, points, wedges, version, rough).hashCode()
    override fun toString(): String = "Layout($smiles, ${points.size} points${if (rough) ", rough" else ""})"

    /** A box in layout coordinates. */
    public class Bounds(public val minX: Double, public val minY: Double, public val maxX: Double, public val maxY: Double) {
        public val width: Double get() = maxX - minX
        public val height: Double get() = maxY - minY
        public val centerX: Double get() = (minX + maxX) / 2
        public val centerY: Double get() = (minY + maxY) / 2
        override fun toString(): String = "Bounds($minX, $minY, $maxX, $maxY)"
    }

    public companion object {
        /**
         * The version of the default layout's algorithm. It changes whenever the
         * default layout of any molecule changes, so caches and snapshots made by an
         * older version are not mistaken for current ones.
         */
        public const val VERSION: Int = 1
    }
}
