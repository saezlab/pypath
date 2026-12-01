# Drugs in the HMDB part of the metabolite classes

2026-12-01

## Summary

The `metabolite_class` subset treats every molecule in HMDB as a metabolite.
HMDB also lists many drugs. This report asks two questions. How many drugs get
into the subset through HMDB? How much of the filtered network do they bring?

**Answer.** About 1 molecule in 35 that HMDB lets in is a drug with no other
sign that it is a metabolite. These drugs are few, but they have many
connections. They bring in one quarter of the relations that pass the HMDB
filter.

| Measure | Count | Share |
|---|---|---|
| Molecules that HMDB lets in | 272,373 | 100% |
| Molecules with drug evidence | 12,849 | 4.7% |
| Drugs with no other metabolite evidence ("drug only") | 7,746 | 2.8% |
| Relations that pass the HMDB filter | 1,349,547 | 100% |
| Relations that pass only because of a "drug only" molecule | 338,787 | 25% |

**The HMDB status does not remove the drugs well.** Most of the "drug only"
molecules have the status `detected`. That status sits near the top of the
four HMDB statuses. A filter that keeps only `detected` and `quantified`
molecules keeps most of the drugs.

This report gives figures and does not decide. The section "What
this means for the decisions" lists what the figures suggest.

## Background for readers new to this

**HMDB** (the Human Metabolome Database) is a list of small molecules found in
or expected in the human body. It includes molecules from food, the
environment and medicines, so it lists many drugs.

**The metabolite classes.** The `metabolite_class` subset decides for each
molecule whether it counts as a metabolite. It asks three sources in turn:
HMDB first, then ChEBI, then the reaction databases. On release 2026.11.27,
HMDB is the only source in use. A dataset such as MetaLinksDB can then keep
only the relations where one end is a metabolite. This report calls that
step "the HMDB filter".

**HMDB status.** HMDB gives each molecule one of four statuses. From strongest
to weakest evidence:

| Status | Meaning |
|---|---|
| `quantified` | Measured in human samples, with a concentration |
| `detected` | Found in human samples, without a concentration |
| `expected` | Not yet found, but expected in the body, for example from food or a medicine |
| `predicted` | Predicted by computer from known chemistry, never found |

**Connectivity group.** Many molecules exist in more than one form, for
example as different mirror-image forms or charge states. The subset puts the
forms of one molecule into a group. A group shares the first 14 characters of
its InChIKey, a standard code for a chemical structure. In this report, a
molecule counts as a drug when it or any other member of its group has drug
evidence.

## How we found the drugs

We used two independent sources of drug evidence:

1. **ChEBI drug role.** ChEBI is a chemical dictionary. It gives molecules
   roles such as "antihypertensive agent" or "antineoplastic agent". All of
   these roles sit below the role "drug" (`CHEBI:23888`). A molecule counts
   when it has the role "drug" or any role below it. This gives 287 roles and
   5,616 ChEBI molecules.
2. **ChEMBL clinical phase.** ChEMBL is a database of drug-like molecules. It
   records how far each molecule got in clinical trials. Phase 1 to 3 are
   trials in people, and phase 4 means that a regulator approved the drug. A molecule counts
   when it reached phase 1 or higher.

Some drugs are also natural metabolites. Examples are estradiol and ATP. So
we also looked for **other metabolite
evidence**. This is evidence that the molecule is a metabolite for a reason
other than HMDB:

- ChEBI gives it the role "metabolite" or a role below it, or
- a reaction in KEGG, Rhea, Recon3D or metatlas uses it or makes it.

A molecule with drug evidence and no other metabolite evidence is "drug only"
in this report.

**The relations.** We counted the relations that a MetaLinksDB-style network
keeps. These are relations between a chemical and a partner, such as a
protein, with the predicate `interacts_with`, `affects` or `associated_with`.
The total, 1,349,547, is the same as in the report
`metabolite-class-hmdb-status-20261127.md`. So the two reports count the same
relations. A relation counts as "drug only" when every HMDB-admitted end of it
is a "drug only" molecule. Without those molecules, the relation would not
pass the filter.

## Results

### Drugs by HMDB status

| HMDB status | Molecules | ChEBI drug role | ChEMBL phase 1–4 | ChEMBL phase 4 (approved) | Any drug evidence | Also other metabolite evidence | Drug only | Drug-only share |
|---|---|---|---|---|---|---|---|---|
| `quantified` | 10,031 | 1,349 | 1,336 | 724 | 1,906 | 1,824 | 82 | 0.8% |
| `detected` | 37,292 | 3,882 | 5,347 | 1,940 | 6,992 | 1,887 | 5,105 | 13.7% |
| `expected` | 128,993 | 3,086 | 2,840 | 2,259 | 3,944 | 1,386 | 2,558 | 2.0% |
| `predicted` | 96,057 | 7 | 2 | 2 | 7 | 6 | 1 | 0.0% |
| **All** | 272,373 | 8,324 | 9,525 | 4,925 | 12,849 | 5,103 | 7,746 | 2.8% |

A molecule without its own HMDB record takes the best status in its group.

The two drug sources agree on 5,000 molecules. ChEBI alone finds 3,324 more
and ChEMBL alone finds 4,525 more.

**What the table shows:**

- **`detected` has the most drugs.** One in seven `detected` molecules is a
  drug with no other metabolite evidence. Of the 1,118 `detected` HMDB records
  with a DrugBank identifier, 982 are in one block of records, HMDB0240000 to
  HMDB0260000. This looks like one addition of drugs that studies found in
  human samples.
- **`quantified` has few drugs, and most are also metabolites.** The 82 drugs
  that remain are common medicines that studies measured in people, such as
  ibuprofen, celecoxib and gabapentin.
- **`predicted` has almost no drugs.** Removing the `predicted` molecules
  does not remove drugs.

### Relations by HMDB status

The status of a relation is the best status of its HMDB-admitted ends.

| HMDB status | Relations | Drug only | Drug-only share |
|---|---|---|---|
| `quantified` | 472,296 | 11,325 | 2.4% |
| `detected` | 479,387 | 162,369 | 33.9% |
| `expected` | 396,987 | 165,093 | 41.6% |
| `predicted` | 877 | 0 | 0% |
| **All** | 1,349,547 | 338,787 | 25.1% |

### Relations by source database

The drug databases depend most on the drugs that HMDB lets in.

| Database | Relations that pass the HMDB filter | Drug only | Drug-only share |
|---|---|---|---|
| DrugCentral | 17,470 | 13,968 | 80.0% |
| CancerDrugsDB | 4,622 | 3,138 | 67.9% |
| IntAct | 6,010 | 3,933 | 65.4% |
| ChEMBL | 101,760 | 58,702 | 57.7% |
| BindingDB | 36,301 | 20,457 | 56.4% |
| Guide to Pharmacology | 7,931 | 4,253 | 53.6% |
| DGIdb | 6,141 | 2,268 | 36.9% |
| SIGNOR | 3,743 | 1,206 | 32.2% |
| STITCH | 465,521 | 117,116 | 25.2% |
| Pathway Commons | 482,118 | 98,494 | 20.4% |
| BRENDA | 144,888 | 14,459 | 10.0% |
| TCDB | 11,320 | 393 | 3.5% |

### Examples

**"Drug only" molecules with the most relations.** Most are clear drugs.
Copper sulfate and heparin are not, as the section "Limits of this analysis"
explains.

| Molecule | HMDB status | Relations |
|---|---|---|
| Sunitinib | `expected` | 8,252 |
| Copper sulfate | `expected` | 6,309 |
| Dexamethasone | `expected` | 4,149 |
| Fulvestrant | `detected` | 4,093 |
| Vorinostat | `expected` | 3,680 |
| Temozolomide | `expected` | 3,253 |
| Entinostat | `detected` | 3,165 |
| Heparin | `quantified` | 3,147 |

**Drugs that are also metabolites.** Their other metabolite evidence keeps
them out of "drug only". These are correct: ATP, 17beta-estradiol, octanoic
acid (FA 8:0), resveratrol, quercetin and hydrogen peroxide.

## Limits of this analysis

- **The drug sources catch some molecules that are not drugs.** ChEBI gives a
  drug role to copper sulfate, magnesium and bisphenol A. Heparin and
  "estrogen" count as "drug only", but the body makes both. So the "drug
  only" count is a little too high.
- **The other metabolite evidence is broad.** The ChEBI role "metabolite"
  includes metabolites of bacteria and plants. So doxorubicin and
  trichostatin A, which microbes make, do not count as "drug only". This makes
  the "drug only" count a little too low.
- **A group shares its evidence.** A flag on one form of a molecule applies to
  all forms. For example, ATP gets a ChEMBL phase from a related entry.
- **No one checked the molecules by hand.** The examples above look right,
  but this report did not check a random sample.
- **The ChEBI drug role is not in the release.** The ChEBI build skips the
  branch of ChEBI roles called "application", and "drug" is below it. The
  release has the term "drug" with only 3 molecules and no roles below it. So
  this report read the roles from the raw ChEBI file instead. If the subset
  uses this signal in the future, the ChEBI build must keep the drug roles.

## HMDB's own drug fields

HMDB has no single "this is a drug" field. A scan of the raw HMDB file found
three fields that come close. The build does not keep the last two.

| Field | HMDB records |
|---|---|
| A DrugBank identifier | 3,258 |
| The role "drug" or "pharmaceutical" in HMDB's own ontology (ChemFOnt) | 2,454 |
| The role "drug metabolite" in ChemFOnt | 948 |
| Any of the three | 4,473 |

These fields are less reliable than ChEBI and ChEMBL. DrugBank lists many
nutrients and hormones, and ChemFOnt gives water the role "drug". They also
cover fewer drugs than the two sources above.

## What this means for the decisions

The report `metabolite-class-hmdb-status-20261127.md` left one decision open:
should the HMDB source keep only some statuses? These figures add to that
decision:

- **A status filter does not remove drugs well.** Keeping only `quantified`
  and `detected` removes `expected` drugs, but keeps the 5,105 `detected`
  drugs. It also removes many real metabolites.
- **A drug filter would act on the problem directly.** A rule such as "drug
  evidence and no other metabolite evidence" would target 7,746 molecules and
  338,787 relations. It could apply in the subset or in the network filter.
  Before such a rule, the ChEBI build must keep the drug roles. A check of a
  random sample by hand should also confirm the counts.

## Inputs

| Item | Value |
|---|---|
| Release | `2026.11.27`, from `/workspace/instances/metsig1/data-2026.11.19` |
| Subset | The published `metabolite_class` of the release (stage one, HMDB only) |
| HMDB | `hmdb` at `2026.11.27`. Status from the annotation `hmdb:status` |
| ChEMBL | `chembl` at `2026.11.19`, the version the release uses. Phase from the annotation `chembl:max_phase` |
| ChEBI, molecules | `chebi` at `2026.11.27`. The ChEBI number links a ChEBI ID to a release molecule |
| ChEBI, drug roles | The raw `chebi.obo.gz` in the pypath cache, version 252 of 2026-05-01. The "has role" link is `RO:0000087` there |
| HMDB fields | The raw `hmdb_metabolites.xml` in the pypath cache |
| Code | `pypath` at `4aa1c8fbe`. The analysis used DuckDB on the release Parquet files and did not change the build |

We did not keep the analysis scripts. To repeat the measurement, follow the
section "How we found the drugs" with DuckDB on the release files.
