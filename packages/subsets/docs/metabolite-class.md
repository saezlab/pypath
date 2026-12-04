# Metabolite classes

The subset `metabolite_class` answers one question: is this molecule a
metabolite? Network datasets use the answer to keep the relations of
metabolites and leave out those of other chemicals, such as drug candidates and
screening compounds.

The code is in `packages/subsets/omnipath_subsets/metabolite_class/`. The rules
are in one file there, `metabolite_class.yaml`. The plan behind it is
`saezverse/projects/omnipath/plans/2026-11-metabolite-classification-logic.md`.

## How a molecule gets its class

The release holds 3.6 million chemicals. Most come from drug and screening
catalogues. No single database lists every metabolite, so the subset asks three
sources in a fixed order. The first that says yes sets the class.

| Order | Class | The molecule is in the class when… |
|---|---|---|
| 1 | `hmdb` | the Human Metabolome Database (HMDB) has a record of it |
| 2 | `chebi_role` | ChEBI gives it the role "metabolite" or a role below it, such as "human metabolite" |
| 3 | `metabolic_network` | a reaction in KEGG, Rhea, Recon3D or Human-GEM (metatlas) uses it or makes it |
| — | `none` | no source says yes. The molecule has no row |

**Forms of one molecule share a class.** A salt, a charged form or a
stereoisomer of a molecule has its own InChIKey, so the release holds it as a
separate molecule. The subset groups molecules whose InChIKeys share the first
14 characters, which describe the skeleton without charge or stereochemistry.
Each member of a group takes the best class of the group. For example, KEGG
records a stereoisomer of cortisol that HMDB does not list. It shares the
skeleton of HMDB's cortisol, so it is in `hmdb` too.

## Drugs and other chemicals that are not metabolites

HMDB lists many drugs, and reactions take part in breaking drugs down. A filter
removes these molecules after the three sources have spoken. It has two steps:

1. **Clinical drugs.** ChEMBL records a clinical trial of the molecule, phase
   1 to 4. "Unknown" and "early phase 1" do not count.
2. **Other uses.** ChEBI gives the molecule a role below "application": drugs,
   pesticides, dyes, solvents, food additives and fragrances.

**What protects a molecule.** A molecule stays when ChEBI calls it a metabolite,
that is when it is in `chebi_role`. This keeps drugs that the body also makes,
such as cortisol and estradiol. A reaction does not protect a drug: aspirin and
methotrexate take part in the reactions that break them down.

**The whole group moves together.** If any member of a group is a drug, every
member is. If any member has a ChEBI metabolite role, the filter keeps
every member.

**What it costs.** The filter also removes a few molecules that a scientist
would call a metabolite. These are mostly natural products from plants and
bacteria, which ChEBI marks with a drug role, such as ginkgolide B. There is no
keep list to bring them back.

**What it lets through.** Some molecules stay that are not human metabolites:

- Drugs that ChEBI calls a plant or bacterial metabolite, such as nicotine and
  colchicine. A metabolite role of any organism protects a molecule.
- Pollutants that HMDB lists, such as DDT and PCBs. They have no clinical
  trial and no ChEBI role, so neither step catches them.

## The figures

A build over release 2026.12.01 with every rule on:

| Class | Molecules | Of these, forms added through a group | Of these, without an InChIKey |
|---|---|---|---|
| `hmdb` | 262,687 | 49,452 | 21 |
| `chebi_role` | 11,912 | 2,730 | 947 |
| `metabolic_network` | 15,873 | 3,038 | 5,876 |
| **All** | **290,472** | | |

The filter removes 7,217 molecules from `hmdb` in step 1 and 2,469 in step 2.
It also takes 400 molecules out of `metabolic_network`.

A third of `metabolic_network` has no InChIKey. Some of these are real
molecules that no chemical database matched. Others are general participants of
a reaction, such as "an acyl-CoA", a protein or a residue of a protein. Filter
on `inchikey IS NOT NULL` to keep only defined molecules.

The published subset of release 2026.12.01 holds these figures.

**An example.** For the glucocorticoid receptor NR3C1, the class `hmdb` keeps
the body's own steroids, such as cortisol, aldosterone and progesterone. It
leaves out synthetic steroid drugs, such as dexamethasone and budesonide.

## What the tables hold

**`metabolite_class`**: one row per molecule with a class.

| Column | Content |
|---|---|
| `entity_key` | The molecule in the release |
| `label` | A name: the HMDB name, else the ChEBI name, else the release label |
| `inchikey` | The InChIKey, or empty |
| `hmdb` | The molecule's own HMDB accession, for example `HMDB0000063`, or empty |
| `metabolite_class` | The class |
| `match_kind` | `entity`: a source named this molecule. `structure_key`: it took the class from its group |
| `via_entity_key` | For a `structure_key` row, the group member that set the class |
| `supported_by` | Every resource that says yes to the molecule itself, for example `[hmdb, chebi, rhea]` |
| `build_id` | The digest of the release the build read |

**`metabolite_class_report`**: the figures of each build, one row per figure.
Each row has a `kind`, a class, a count `n` and details as JSON.

- `class_size`: the molecules in each class.
- `overlap`: the molecules each combination of sources claims.
- `shared_key`: the groups that brought in other forms.
- `no_key`: the molecules without an InChIKey.
- `excluded`: the molecules each filter step removed, with their names (up to
  1,000).

## Using it

The table sits next to the other subsets of a release:

```
<data_root>/subsets/<release>/metabolite_class/metabolite_class.parquet
```

**In SQL,** join the chemical end of your relations to it and choose the
classes:

```sql
SELECT r.*
FROM my_relations r
JOIN metabolite_class m ON m.entity_key = r.chemical_entity_key
WHERE m.metabolite_class IN ('hmdb', 'chebi_role');
```

**In the query layer and the API,** every relation query takes the filter
`metabolite_classes` (`metaboliteClasses` in the API). A relation passes when
one of its ends is in a named class:

```python
client.relations('NR3C1', metabolite_classes = ['hmdb'])
```

A misspelt class name gives an empty result rather than the whole network, so
a typo shows at once. A release without this subset refuses the filter.

The table counts relations of the MetaLinksDB kind on release 2026.12.01. Each
has a chemical in the named classes, a protein or gene on the other end, and an
interaction:

| Classes | Relations |
|---|---|
| `hmdb` | 899,114 |
| `hmdb`, `chebi_role` | 931,006 |
| `hmdb`, `chebi_role`, `metabolic_network` | 966,435 |
| `metabolic_network` | 35,456 |

**Things to keep in mind:**

- The class names only the first source that says yes. So a molecule in a
  reaction that HMDB lists is in `hmdb`. `supported_by` gives every source.
- Add `m.match_kind = 'entity'` to leave out the forms added through a group.
- `hmdb` includes HMDB's predicted and expected entries, not only measured ones.
- The chemicals carry no species. A class does not say whether a molecule
  occurs in humans.

## Changing the rules

Each source and each filter step is one row of `metabolite_class.yaml`.
Comment a row out to switch it off. The file explains each kind of row.

The tests are in `packages/subsets/tests/test_metabolite_class.py`. They build
the subset over a small made-up release and need no database. Each rule has a
test whose name states the rule. A further test compares the output with the
frozen rows in `tests/golden/metabolite_class.json`. When a change to the
output is deliberate, rewrite them:

```sh
UPDATE_GOLDEN=1 uv run pytest packages/subsets/tests/test_metabolite_class.py
```

The tests of the filter in the query layer and the API are
`packages/query/python/tests/test_metabolite_classes.py` and
`packages/api/tests/test_metabolite_classes_filter.py`.
