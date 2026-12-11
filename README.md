# Ki.Sci-JVM

The `sci` type bag: the models of matter that the physics, chemistry and biology
bags build on, for KD, KS, KQ and RevDB. A type bag is a library that adds value
types, functions and constants to every Ki layer at once (the Ki type bags design,
in Ki.Docs). Ki.Sci depends on Ki.Core alone.

```kd
compound name="ethanol" structure=.smiles("CCO") formula=.formula(C2H6O) inchi=.inchi("InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3")
```

```ks
use ki.sci.*
let m = .smiles("OCC")
say m == .smiles("CCO")       // true: compared by canonical SMILES
say m.formula                 // C2H6O
say m.mass                    // 46.069Da
say mass("NaCl")              // 58.43976928Da
say molecule("Tris").formula  // C4H11NO3: a common name gives a molecule
say .element(Fe).group        // 8
```

```kotlin
val ethanol = Molecule("CCO")                              // the same as Molecule.parse
val ethylamine = ethanol.edit { setElement(2, "N") }       // a copy with the change
val salt = Molecule("[Na+]") + Molecule("[Cl-]")           // [Cl-].[Na+]
val methanol = buildMolecule { val c = atom("C"); val o = atom("O"); bond(c, o) }
ethanol.atoms.map { it.element.symbol to it.hydrogens }    // [(C, 3), (C, 2), (O, 1)]
```

```kq
from c in compounds where c.structure.formula == .formula(C2H6O) select c.name
```

## Types

| Type | Literal | Orders by |
|---|---|---|
| `Element` | `.element(Na)` (symbol, name or number) | atomic number |
| `Isotope` | `.isotope(13C)` (also `C-13`, `D`, `T`) | atomic number, then mass number |
| `Formula` | `.formula(C6H12O6)` (groups, hydrates, charges) | Hill text |
| `Molecule` | `.smiles("CCO")` | canonical SMILES |
| `InChI` | `.inchi("InChI=1S/…")` | text |

- **Elements**: the 118, with CIAAW 2021 standard atomic weights, their
  uncertainties and intervals, IUPAC's abridged weights, group, period and block.
- **Isotopes**: every nuclide in AME2020 (2,939), with natural abundances from
  CIAAW 2021. The data are in `src/main/resources/io/kixi/sci/isotopes.txt`.
- **Formulas**: Hill order, molar mass (standard weights, electrons not counted)
  and monoisotopic mass (main isotopes, electrons counted), composition.
- **Molecules**: SMILES (OpenSMILES; not wildcards, non-tetrahedral chirality or
  cumulene cis/trans) read to a graph with tetrahedral and double-bond
  stereochemistry, written back as canonical SMILES, which is what equality
  compares. Explicit hydrogens fold into counts (`[H]/C(F)=C/F` is `F/C=C\F`),
  stereo marks on atoms that are not stereocenters are dropped (`C[C@H](C)C` is
  `CC(C)C`), and an unwritten bond between aromatic rings is single
  (`c1ccccc1c1ccccc1`), as RDKit, Open Babel and CDK read them. There is no
  aromaticity model yet: aromatic and Kekulé forms of one molecule are different
  values. Up to 5,000 atoms.
- **InChI**: checked and kept as text. Ki.Sci does not compute InChIs or their
  keys yet.

## The molecule model

- **`Molecule` is immutable and always has a structure.** `atoms`, `bonds` and
  `stereoElements` (`Tetrahedral`, `DoubleBondStereo`) are a read-only view in
  the order the canonical SMILES writes the atoms, so equal molecules have
  identical lists however each was written. Hydrogens are counts on their atoms
  (`Atom.hydrogens`). A chemical without a structure is a `Formula`.
- **`MoleculeBuilder` is the mutable form**, and is not a Molecule: it is the
  receiver of `buildMolecule { }` and `m.edit { }`, and `m.toBuilder()` starts
  one from a copy. `build()` accepts exactly what the SMILES reader accepts, so
  a built molecule and a parsed one cannot differ. `m1 + m2` puts two molecules
  together as disconnected components (a salt, a mixture).
- **One instance per molecule in use.** The factories (`Molecule("…")`, `parse`,
  `build()`, RevDB's decoding) keep the molecules in use in a pool by canonical
  SMILES, held weakly, so what a molecule derives is computed once. Equality is
  by value; `===` is not part of the API.
- **Common names.** `CommonCompounds` holds forty lab reagents (Tris, HEPES,
  EDTA, glucose, sodium chloride) with their structures from PubChem and their
  formulas as a lab writes them. `Molecule.named("Tris")`, and `m.name` for a
  molecule that is in the table.
- **A formula keeps how it was written.** `Formula.parse("NaCl").written` is
  `NaCl`, for showing; equality, ordering, the literal and the stored form stay
  the Hill text (`ClNa`).

## Rings, Kekulé forms and 2D layout

What a drawing needs, derived from the structure and computed once per molecule
(the molecule renderer, milestone 1; Ki.Viz draws them). None of it changes a
canonical SMILES or a stored value.

```kotlin
val naphthalene = Molecule("c1ccc2ccccc2c1")
naphthalene.rings.map { it.size }                 // [6, 6]: a minimum cycle basis
naphthalene.ringSystems.single().kind             // FUSED
naphthalene.kekuleOrders                          // each bond SINGLE or DOUBLE, for drawing
val layout = naphthalene.layout                   // points[i] is where atoms[i] sits, in bond lengths
layout.rotated(30.0); layout.flipped()            // new layouts; a flip swaps wedges
```

- **`rings`**: the smallest rings from which every ring can be made (norbornane
  has two five-membered rings, cubane five four-membered ones), always
  `ringCount` of them. **`ringSystems`** groups them where they share atoms, as
  `SINGLE`, `SPIRO`, `FUSED` or `BRIDGED` (rings that share more than one bond, or
  cannot lie flat, as cubane's).
- **`kekuleOrders`**: alternating single and double bonds for the aromatic bonds
  (`c1ccccc1` drawn with three double bonds); null when a ring cannot alternate.
  The molecule itself keeps its aromatic bonds.
- **`layout`**: the default 2D layout, a `Layout` value. Rings are regular
  polygons, fused rings share an edge, chains zig-zag at 120 degrees, and a stereo
  double bond is drawn with its configuration. x grows to the right and y down, as
  on a page. A layout carries the SMILES its points follow, so a saved layout is
  re-mapped to a molecule with `onto(molecule)`. `Layout.VERSION` names the
  algorithm's version. Templates, refinement, orientation and wedges come in the
  renderer's later milestones; a bridged system is laid out roughly
  (`layout.rough`).

The algorithms and where their ideas came from are in `docs/PROVENANCE.md`.

## Functions

One rule for text: **it is a formula or a common name, in every function.**
SMILES always says so: the literal `.smiles("CCO")`, or `smiles(text)`.

| Function | Returns | Text is read as |
|---|---|---|
| `formula(x)` | Formula | a formula, then a common name |
| `molecule(x)` | Molecule | a common name |
| `smiles(x)` | Molecule | SMILES |
| `mass(x)` | Quantity (Da) | a formula, then a common name |
| `element(x)` | Element | a symbol, a name or an atomic number |
| `isotope(x)`, `isotope(element, massNumber)` | Isotope | `13C`, `C-13`, `D` |

So `mass("CCO")` is C2O's mass; ethanol is `mass(smiles("CCO"))` or
`mass("ethanol")`. `molecule("NaCl")` is refused, because a formula has no
structure, and says to write `formula("NaCl")`. Each also takes the values it
can turn into its result (`formula(m)` is a molecule's formula).

Constants (CODATA
2022, as quantities): `speedOfLight`, `electronMass`, `protonMass`,
`neutronMass`. The constants
whose units Ki.Core does not have yet (Avogadro, Boltzmann, Planck, the gas
constant, Faraday, the elementary charge) wait for those units.

## Build

A composite build with the sibling checkouts `../Ki.Core-JVM`, `../Ki.KD-JVM`,
`../Ki.KS-JVM` and `../RevDB-JVM` (the last three for the tests only). Kotlin
2.3.0, Kotest 6.0.7, JDK 21.

```
./gradlew test
```

The canonical SMILES tests write every molecule of a corpus, and of two random
fuzz sets, in many random atom orders and check that each reads back to the same
canonical form. The corpus round trip puts every sample value through KD, KS
and RevDB. `MoleculePoolTest` has a benchmark that is skipped unless
`-Dki.sci.bench=true` is set: decoding many wells of few compounds with the
pool on and off.

MIT license. The element and isotope data are from IUPAC/CIAAW and the AME2020
evaluation, by way of the public-domain `periodictable` package.
