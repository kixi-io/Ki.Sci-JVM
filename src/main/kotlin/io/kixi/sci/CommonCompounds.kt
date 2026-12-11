package io.kixi.sci

/**
 * Common lab reagents by name: `Molecule.named("Tris")`, and in scripts
 * `molecule("Tris")`, `formula("HEPES")`, `mass("glucose")`. Names are matched
 * without regard to case, spaces or hyphens.
 *
 * Each entry is a structure (SMILES, as PubChem gives it) and the formula as a lab
 * writes it (`NaCl`, `(NH4)2SO4`), which is what is shown beside the name. Every
 * entry is the anhydrous free form unless its name says otherwise; hydrates are
 * written as formulas (`CuSO4·5H2O`).
 *
 * The chemistry chosen where a name leaves a choice:
 * - glucose and fructose are PubChem's D forms, as their rings (D-glucopyranose,
 *   D-fructopyranose), the anomeric center unspecified;
 * - salts are their separate ions (`[Na+].[Cl-]`), and SDS is its sodium salt;
 * - kanamycin is kanamycin A;
 * - DTT has no stereochemistry, because the reagent is the racemate (DL);
 * - imidazole and the phenyl rings are Kekulé forms, as PubChem writes them
 *   (Ki.Sci has no aromaticity model yet, so `c1cnc[nH]1` is a different value).
 *
 * No name reads as a formula, so "a formula, then a common name" never picks the
 * wrong one; `CommonCompoundsTest` holds that.
 */
public object CommonCompounds {

    private class Entry(val name: String, val formula: String, val smiles: String)

    private val table: List<Entry> = listOf(
        Entry("water", "H2O", "O"),
        Entry("Tris", "C4H11NO3", "C(C(CO)(CO)N)O"),
        Entry("HEPES", "C8H18N2O4S", "C1CN(CCN1CCO)CCS(=O)(=O)O"),
        Entry("EDTA", "C10H16N2O8", "C(CN(CC(=O)O)CC(=O)O)N(CC(=O)O)CC(=O)O"),
        Entry("MOPS", "C7H15NO4S", "C1COCCN1CCCS(=O)(=O)O"),
        Entry("MES", "C6H13NO4S", "C1COCCN1CCS(=O)(=O)O"),
        Entry("PIPES", "C8H18N2O6S2", "C1CN(CCN1CCS(=O)(=O)O)CCS(=O)(=O)O"),
        Entry("Tricine", "C6H13NO5", "C(C(=O)O)NC(CO)(CO)CO"),
        Entry("Bicine", "C6H13NO4", "C(CO)N(CCO)CC(=O)O"),
        Entry("glycine", "C2H5NO2", "C(C(=O)O)N"),
        Entry("imidazole", "C3H4N2", "C1=CN=CN1"),
        Entry("glucose", "C6H12O6", "C([C@@H]1[C@H]([C@@H]([C@H](C(O1)O)O)O)O)O"),
        Entry("fructose", "C6H12O6", "C1[C@H]([C@H]([C@@H](C(O1)(CO)O)O)O)O"),
        Entry("sucrose", "C12H22O11", "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@]2([C@H]([C@@H]([C@H](O2)CO)O)O)CO)O)O)O)O"),
        Entry("urea", "CH4N2O", "C(=O)(N)N"),
        Entry("glycerol", "C3H8O3", "C(C(CO)O)O"),
        Entry("ethanol", "C2H6O", "CCO"),
        Entry("methanol", "CH4O", "CO"),
        Entry("isopropanol", "C3H8O", "CC(C)O"),
        Entry("DMSO", "C2H6OS", "CS(=O)C"),
        Entry("ethylene glycol", "C2H6O2", "C(CO)O"),
        Entry("acetic acid", "C2H4O2", "CC(=O)O"),
        Entry("citric acid", "C6H8O7", "C(C(=O)O)C(CC(=O)O)(C(=O)O)O"),
        Entry("SDS", "C12H25NaO4S", "CCCCCCCCCCCCOS(=O)(=O)[O-].[Na+]"),
        Entry("DTT", "C4H10O2S2", "C(C(C(CS)O)O)S"),
        Entry("beta-mercaptoethanol", "C2H6OS", "C(CS)O"),
        Entry("IPTG", "C9H18O5S", "CC(C)S[C@H]1[C@@H]([C@H]([C@H]([C@H](O1)CO)O)O)O"),
        Entry("PMSF", "C7H7FO2S", "C1=CC=C(C=C1)CS(=O)(=O)F"),
        Entry("ampicillin", "C16H19N3O4S", "CC1([C@@H](N2[C@H](S1)[C@@H](C2=O)NC(=O)[C@@H](C3=CC=CC=C3)N)C(=O)O)C"),
        Entry("kanamycin", "C18H36N4O11",
            "C1[C@H]([C@@H]([C@H]([C@@H]([C@H]1N)O[C@@H]2[C@@H]([C@H]([C@@H]([C@H](O2)CN)O)O)O)O)O[C@@H]3[C@@H]([C@H]([C@@H]([C@H](O3)CO)O)N)O)N"),
        Entry("guanidine hydrochloride", "CH6ClN3", "C(=N)(N)N.Cl"),
        Entry("sodium acetate", "C2H3NaO2", "CC(=O)[O-].[Na+]"),
        Entry("sodium chloride", "NaCl", "[Na+].[Cl-]"),
        Entry("potassium chloride", "KCl", "[K+].[Cl-]"),
        Entry("magnesium chloride", "MgCl2", "[Mg+2].[Cl-].[Cl-]"),
        Entry("calcium chloride", "CaCl2", "[Ca+2].[Cl-].[Cl-]"),
        Entry("sodium hydroxide", "NaOH", "[OH-].[Na+]"),
        Entry("ammonium sulfate", "(NH4)2SO4", "[NH4+].[NH4+].[O-]S(=O)(=O)[O-]"),
        Entry("sodium phosphate dibasic", "Na2HPO4", "OP(=O)([O-])[O-].[Na+].[Na+]"),
        Entry("sodium phosphate monobasic", "NaH2PO4", "OP(=O)(O)[O-].[Na+]"),
    )

    private fun key(name: String): String = name.lowercase().filter { it.isLetterOrDigit() }

    private val byKey: Map<String, Entry> = table.associateBy { key(it.name) }

    /** Each entry's molecule, made once and kept, so the table's molecules stay in use. */
    private val molecules: Map<String, Molecule> by lazy { table.associate { it.name to Molecule.parse(it.smiles) } }

    private val nameBySmiles: Map<String, String> by lazy { molecules.entries.associate { it.value.smiles to it.key } }

    /** Every name, in the table's order, for a help listing. */
    public val names: List<String> get() = table.map { it.name }

    /** The name as the table writes it (`tris` is `Tris`), or null when [name] is not one. */
    @JvmStatic
    public fun canonicalName(name: String): String? = byKey[key(name)]?.name

    /** The molecule called [name], or null. */
    @JvmStatic
    public fun lookup(name: String): Molecule? = byKey[key(name)]?.let { molecules[it.name] }

    /** The formula of the compound called [name], as a lab writes it (`NaCl`, not Hill order's `ClNa`), or null. */
    @JvmStatic
    public fun formulaOf(name: String): Formula? = byKey[key(name)]?.let { Formula.parse(it.formula) }

    /** The common name of [m], or null when it is not in the table. */
    @JvmStatic
    public fun nameOf(m: Molecule): String? = nameBySmiles[m.smiles]
}
