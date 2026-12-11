# Provenance

Where each algorithm's idea came from (molecule renderer architecture, rule 4: clean room). No code here is translated from another toolkit, whatever its licence. Entries start with the molecule renderer (2026-12); the earlier SMILES and canonical-form code is described in the KDoc of `Smiles.kt` and `SmilesCanon.kt`.

| Algorithm | Where | Source of the idea |
|---|---|---|
| Ring bonds: bonds that are not bridges, by depth-first low-link numbers | `perceive/RingPerception.kt` | Tarjan (1974), "A note on finding the bridges of a graph"; textbook |
| Minimum cycle basis: Horton's candidate cycles (shortest path to each end of a bond, meeting only at the root), shortest first, kept when independent over GF(2) | `perceive/RingPerception.kt` | Horton (1987), "A polynomial-time algorithm to find the shortest cycle basis of a graph"; Gaussian elimination over GF(2) is textbook linear algebra |
| Ring system kinds, and the flatness test (ring angles at an atom add to at most 360 degrees, and to exactly 360 where all its bonds are shared) | `perceive/RingPerception.kt` | Our own; the angle sum is the elementary condition for regular polygons to tile around a point |
| Which aromatic atoms take a double bond: room in the smallest normal valence at the atom's charge | `perceive/Kekulizer.kt` | OpenSMILES's reading of aromatic atoms and its valences; charged valences by isoelectronic analogy (N+ like C, O+ like N) |
| Kekulé form as a perfect matching, greedy then augmenting paths with blossoms | `perceive/Kekulizer.kt` | Edmonds (1965), "Paths, trees, and flowers", in its usual textbook form |
| Default layout: regular polygons, fused rings across the shared bond, spiro rings pointing away, chains in a 120-degree zig-zag, straight triple bonds and allenes | `layout/DefaultLayout.kt` | The conventions of structure drawing: IUPAC 2008 (Brecher et al.) GR-3.3 and GR-4; surveyed by Helson (1999), "Structure Diagram Generation" |
| Closing a ring with an arc of unit chords between two placed atoms (bisection on the radius) | `layout/DefaultLayout.kt` | Our own |
| Substituent angles: GR-4.1.3 (120/60/90/90), GR-4.2.1 (outer bisector), GR-4.2.3 (two substituents 60 degrees apart), GR-4.2.4 (spiro bisectors in line) | `layout/DefaultLayout.kt` | IUPAC 2008 |
| Stereo double bonds: each substituent on the side its configuration says; a ring atom turned inward when a ring polygon gets a configuration wrong | `layout/DefaultLayout.kt` | Our own; IUPAC 2008 GR-3.3.2 and GR-4.1 require the configuration to be kept |
| Bridged systems: a fixed number of spring steps (bonds, 1-3 distances, repulsion) | `layout/DefaultLayout.kt` | The general idea of force-directed placement (Eades 1984; Fruchterman and Reingold 1991); the forces and steps are our own |
| Components side by side, the larger first, the positive first among equals | `layout/DefaultLayout.kt` | IUPAC 2008 GR-7.2 and GR-7.3 |
