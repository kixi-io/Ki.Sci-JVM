package io.kixi.sci

import java.lang.ref.ReferenceQueue
import java.lang.ref.WeakReference
import java.util.concurrent.ConcurrentHashMap

/**
 * The molecules in use, by canonical SMILES, held weakly: every factory of
 * [Molecule] ends here, so equal molecules made while one is referenced are one
 * instance, and what a molecule derives is computed once. Entries whose molecule
 * was collected are cleared as the pool is used.
 */
internal object MoleculePool {

    /** Off only for measuring what the pool saves. */
    @Volatile
    var enabled: Boolean = true

    private class Ref(m: Molecule, val key: String, queue: ReferenceQueue<Molecule>) : WeakReference<Molecule>(m, queue)

    private val map = ConcurrentHashMap<String, Ref>()
    private val queue = ReferenceQueue<Molecule>()

    /** The molecule in use whose canonical SMILES is [smiles], or null. */
    fun find(smiles: String): Molecule? = if (enabled) map[smiles]?.get() else null

    /** The molecule in use for [smiles], or the one [make] makes, which then is. */
    fun intern(smiles: String, make: () -> Molecule): Molecule {
        if (!enabled) return make()
        clearCollected()
        map[smiles]?.get()?.let { return it }
        val made = make()
        val ref = Ref(made, smiles, queue)
        while (true) {
            val old = map.putIfAbsent(smiles, ref) ?: return made
            old.get()?.let { return it }
            map.remove(smiles, old)
        }
    }

    /** Entries held, collected ones included until the next use clears them. */
    val size: Int get() = map.size

    /** Removes the entries whose molecules were collected. */
    fun clearCollected() {
        while (true) {
            val ref = queue.poll() as Ref? ?: return
            map.remove(ref.key, ref)
        }
    }
}
