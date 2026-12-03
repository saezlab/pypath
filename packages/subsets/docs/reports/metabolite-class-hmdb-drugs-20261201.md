# Drugs in the HMDB part of the metabolite classes

2026-12-01

## Summary

The `metabolite_class` subset treats every molecule in HMDB as a metabolite.
HMDB also lists many drugs. This report asks two questions. How many drugs get
into the subset through HMDB? How much of the filtered network do they bring?

**Answer.** About 1 molecule in 33 that HMDB lets in is a drug that ChEBI
does not also call a metabolite. These drugs are few, but they have many
connections. They bring in almost one third of the relations that pass the
HMDB filter.

| Measure | Count | Share |
|---|---|---|
| Molecules that HMDB lets in | 272,373 | 100% |
| Molecules with drug evidence | 12,849 | 4.7% |
| Drugs with no other metabolite evidence ("drug only") | 8,368 | 3.1% |
| Relations that pass the HMDB filter | 1,349,547 | 100% |
| Relations that pass only because of a "drug only" molecule | 418,635 | 31% |

**The HMDB status does not remove the drugs well.** Most of the "drug only"
molecules have the status `detected`. That status sits near the top of the
four HMDB statuses. A filter that keeps only `detected` and `quantified`
molecules keeps most of the drugs.

**ChEMBL alone finds most of the drugs.** It finds 86% of the "drug only"
molecules, and it is already in the release. The section "Follow-up 1" gives
the details.

**Few drugs are true metabolites.** About 490 "drug only" molecules are also
something else, such as a salt, a pesticide or a food additive. Most of these
are not metabolites either. The body makes only a small number of them, such
as heparin. The section "Follow-up 2" gives the details.

The section "What this means for the decisions" lists what the figures
suggest. The section "The decisions taken" gives the filter that the plan
adopted, with its figures.

**Step 1 of the filter is now built.** It removes 7,217 drug molecules from
the HMDB part of the subset, 2.6% of it. The section "Step 1 in practice"
gives the details.

**Step 2 of the filter is now built too.** It removes 2,469 more molecules,
which ChEBI gives a use such as a drug, a pesticide or a dye. Together, the
two steps remove 9,686 molecules, 3.6% of the HMDB part. The section "Step 2
in practice" gives the details.

**This version of the report.** The first version counted a reaction in KEGG,
Rhea, Recon3D or metatlas as evidence that a drug is also a metabolite. The
plan decided against this: a reaction that breaks down a drug does not make
the drug a metabolite. So only ChEBI counts as other evidence now. The first
version found 7,746 "drug only" molecules and 338,787 relations.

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
we also looked for **other metabolite evidence**: ChEBI gives the molecule the
role "metabolite" or a role below it. This includes the roles for metabolites
of other species and the xenobiotic roles, such as "drug metabolite". A
molecule counts when it or another member of its group has such a role.

A reaction in KEGG, Rhea, Recon3D or metatlas does not count. Many drugs
take part in reactions that break them down, for example methotrexate,
aspirin, metformin and tamoxifen.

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
| `quantified` | 10,031 | 1,349 | 1,336 | 724 | 1,906 | 1,718 | 188 | 1.9% |
| `detected` | 37,292 | 3,882 | 5,347 | 1,940 | 6,992 | 1,555 | 5,437 | 14.6% |
| `expected` | 128,993 | 3,086 | 2,840 | 2,259 | 3,944 | 1,202 | 2,742 | 2.1% |
| `predicted` | 96,057 | 7 | 2 | 2 | 7 | 6 | 1 | 0.0% |
| **All** | 272,373 | 8,324 | 9,525 | 4,925 | 12,849 | 4,481 | 8,368 | 3.1% |

A molecule without its own HMDB record takes the best status in its group.

The two drug sources agree on 5,000 molecules. ChEBI alone finds 3,324 more
and ChEMBL alone finds 4,525 more.

**What the table shows:**

- **`detected` has the most drugs.** One in seven `detected` molecules is a
  drug with no other metabolite evidence. Of the 1,118 `detected` HMDB records
  with a DrugBank identifier, 982 are in one block of records, HMDB0240000 to
  HMDB0260000. This looks like one addition of drugs that studies found in
  human samples.
- **`quantified` has few drugs, and most are also metabolites.** The 188
  drugs that remain are mostly common medicines that studies measured in
  people, such as aspirin, metformin, simvastatin, ibuprofen and celecoxib.
  A few are other chemicals that people take in, such as bisphenol A,
  triclosan and toluene.
- **`predicted` has almost no drugs.** Removing the `predicted` molecules
  does not remove drugs.

### Relations by HMDB status

The status of a relation is the best status of its HMDB-admitted ends.

| HMDB status | Relations | Drug only | Drug-only share |
|---|---|---|---|
| `quantified` | 472,296 | 50,783 | 10.8% |
| `detected` | 479,387 | 180,596 | 37.7% |
| `expected` | 396,987 | 187,256 | 47.2% |
| `predicted` | 877 | 0 | 0% |
| **All** | 1,349,547 | 418,635 | 31.0% |

### Relations by source database

The drug databases depend most on the drugs that HMDB lets in.

| Database | Relations that pass the HMDB filter | Drug only | Drug-only share |
|---|---|---|---|
| DrugCentral | 17,470 | 14,894 | 85.3% |
| CancerDrugsDB | 4,622 | 3,692 | 79.9% |
| IntAct | 6,010 | 3,944 | 65.6% |
| ChEMBL | 101,760 | 62,410 | 61.3% |
| BindingDB | 36,301 | 21,238 | 58.5% |
| Guide to Pharmacology | 7,931 | 4,495 | 56.7% |
| DGIdb | 6,141 | 2,397 | 39.0% |
| SIGNOR | 3,743 | 1,275 | 34.1% |
| Pathway Commons | 482,118 | 143,871 | 29.8% |
| STITCH | 465,521 | 135,416 | 29.1% |
| BRENDA | 144,888 | 23,189 | 16.0% |
| TCDB | 11,320 | 697 | 6.2% |

MatrixDB has only 149 relations that pass the HMDB filter, and all are "drug
only".

### Examples

**"Drug only" molecules with the most relations.** Most are drugs or
chemicals from outside the body. Copper sulfate and magnesium are
borderline, as the section "Limits of this analysis" explains.

| Molecule | HMDB status | Relations |
|---|---|---|
| Valproic acid (HMDB calls it "FA 8:0") | `quantified` | 15,723 |
| Bisphenol A | `quantified` | 11,578 |
| Sunitinib | `expected` | 8,252 |
| Copper sulfate | `expected` | 6,309 |
| Magnesium | `quantified` | 5,977 |
| Edetic acid (EDTA) | `expected` | 4,331 |
| Dexamethasone | `expected` | 4,149 |
| Fulvestrant | `detected` | 4,093 |

HMDB names valproic acid by its lipid shorthand "FA 8:0", a fatty acid with
8 carbons. It is not octanoic acid, which has the same shorthand. The first
version of this report kept valproic acid through a reaction and listed it
wrongly as octanoic acid.

**Drugs that are also metabolites.** Their ChEBI metabolite role keeps them
out of "drug only". These are correct: ATP, 17beta-estradiol, resveratrol,
quercetin and hydrogen peroxide.

## Limits of this analysis

- **The drug sources catch some molecules that are not drugs.** ChEBI gives a
  drug role to copper sulfate, magnesium and bisphenol A. Heparin and
  "estrogen" count as "drug only", but the body makes both. Magnesium is an
  ion that the body uses. So the "drug only" count is a little too high.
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

## Follow-up 1: can ChEMBL alone find the drugs?

ChEBI and ChEMBL agree on 5,000 molecules, about 40% of the molecules that
either source flags. Each source finds molecules that the other does not:

| Found by | Molecules | Drug only | Relations that pass only because of these molecules |
|---|---|---|---|
| Both | 5,000 | 3,533 | 276,732 |
| ChEMBL only | 4,525 | 3,684 | 79,376 |
| ChEBI only | 3,324 | 1,151 | 62,527 |

**What ChEMBL finds alone.** These are mostly compounds in clinical trials
that ChEBI does not yet give a drug role, for example cediranib, entinostat
and pictilisib. Most have the HMDB status `detected`.

**What ChEBI finds alone.** These are mostly not medicines. They never
reached a clinical trial, so ChEMBL gives them no phase. They fall into four
kinds:

- laboratory research compounds, such as U0126, KN-93 and MG132
- salts, such as copper sulfate and sodium chloride
- pesticides, such as clothianidin
- toxic chemicals, such as ethyl methanesulfonate

**ChEMBL alone is a good first step.** It finds 86% of the "drug only"
molecules (7,217 of 8,368). It finds 85% of their relations (356,108 of
418,635). ChEMBL is already in the release with its phases. The ChEBI drug
role needs a change to the ChEBI build first.

The molecules that ChEMBL alone misses are not metabolites either. If the aim
is to remove medicines, ChEMBL alone is enough. If the aim is to remove
everything that is not a metabolite, ChEBI adds real value.

ChEMBL has its own odd entries. Its "approved" phase includes potassium
chloride, tromethamine (a buffer) and malathion (an approved treatment for
lice). A molecule can also take a phase from another form in its group. ATP
gets phase 2 in this way.

## Follow-up 2: drugs that are also something else

Some molecules with drug evidence are also something else. Heparin is an
example: it is a medicine, but the body also makes it. To find these
molecules, we sorted the 8,368 "drug only" molecules into groups. The groups
use the ChEBI roles of each molecule and the HMDB chemical kingdom (organic or
inorganic). Each molecule goes into the first group that fits.

| Group | Molecules | Relations at these molecules | Examples |
|---|---|---|---|
| Inorganic salt or element | 39 | 15,526 | Copper sulfate, magnesium, sodium chloride, potassium chloride |
| Hormone-like (ChEBI role "hormone" or "vitamin") | 159 | 26,869 | Bisphenol A, fulvestrant, ethinylestradiol, levonorgestrel |
| Food additive or nutrient | 30 | 427 | Saccharin, aspartame, sucralose, calcium citrate |
| Pesticide or farm chemical | 144 | 13,606 | Triclosan, diazinon, aspirin, malathion, DEET |
| Industrial or laboratory chemical, or toxic chemical | 116 | 16,066 | Toluene, ethyl methanesulfonate, tromethamine, and cancer drugs that ChEBI calls mutagens, such as temozolomide |
| Laboratory research compound (ChEBI drug role, no clinical phase) | 1,025 | 27,806 | U0126, KN-93, MG132, heparin |
| Approved drug, nothing else known | 3,549 | 225,678 | Valproic acid, sunitinib, dexamethasone, methotrexate |
| Compound in clinical trials, nothing else known | 3,306 | 92,674 | Edetic acid, entinostat, bortezomib, cediranib |

A relation with "drug only" molecules at both ends counts once for each
molecule. So this column adds up to more than 418,635.

**About 490 molecules have a second identity.** These are the first five
groups. Another 1,025 molecules are laboratory research compounds. The groups
are not all alike:

- **Most of the second identities are not metabolites either.** Salts,
  sweeteners, pesticides, solvents and toxic chemicals do not belong in a
  metabolite network. A drug filter can remove them without harm.
- **The "hormone-like" group holds man-made hormones.** ChEBI gives a role by
  what a molecule does, so a synthetic hormone gets a hormone role. Almost all
  159 molecules in this group are man-made medicines or chemicals that act
  like hormones, such as bisphenol A. The body's own hormones, such as
  estradiol and testosterone, have a ChEBI metabolite role. So they are not
  in this table.
- **True mistakes like heparin are rare.** No source marks them well. The
  only sign that the body makes heparin is the HMDB source tag "Endogenous".
  ChEBI gives heparin only the role "anticoagulant". The HMDB tag is not
  reliable: it also marks phenobarbital, amphetamine, propofol and docetaxel
  as endogenous. Among the molecules with this tag, only a few are likely made
  by the body: heparin, dimethyltryptamine and perhaps 4-phenylbutyric acid.
  The inorganic ions that the body uses, such as sodium chloride and
  phosphates, are also borderline.

**What this means.** A rule "drug evidence and no other metabolite evidence"
would wrongly remove only a small number of molecules like heparin. A short
list of molecules to keep, written by hand, could cover them. The plan
decided against such a list, because it is hard to maintain.

**Limits of these groups.** The groups depend on the ChEBI roles, and no one
checked the molecules by hand. One placement is wrong: teniposide, a cancer
drug, is in the inorganic group. Another member of its group probably has an
HMDB record marked inorganic.

## What this means for the decisions

The report `metabolite-class-hmdb-status-20261127.md` left one decision open:
should the HMDB source keep only some statuses? These figures add to that
decision:

- **A status filter does not remove drugs well.** Keeping only `quantified`
  and `detected` removes `expected` drugs, but keeps the 5,437 `detected`
  drugs. It also removes many real metabolites.
- **A drug filter would act on the problem directly.** A rule such as "drug
  evidence and no other metabolite evidence" would target 8,368 molecules and
  418,635 relations. It could apply in the subset or in the network filter.
  A check of a random sample by hand should confirm the counts first.
- **ChEMBL alone is enough to start.** It finds most of the drugs and needs
  no change to the build. The ChEBI drug role can follow later. It needs the
  ChEBI build to keep the drug roles.
- **A short keep list protects the rare true metabolites.** Heparin is the
  clearest case.

## The decisions taken

The plan `saezverse/projects/omnipath/plans/2026-11-metabolite-classification-logic.md`
took these decisions on 2026-12-01:

- **A "non-metabolite filter" removes molecules from the subset.** A molecule
  goes when ChEMBL records it at phase 1 or higher (step 1), or when ChEBI
  gives it a role in the "application" branch (step 2). That branch holds
  drugs, pesticides, dyes, solvents, food additives and fragrances.
- **Only a ChEBI metabolite role protects a molecule.** This includes the
  xenobiotic roles. A reaction does not protect a molecule.
- **No keep list.** The filter accepts the loss of heparin and similar
  molecules.
- **No status filter.** The plan does not narrow `hmdb` by HMDB status.

The filter removes these amounts from release 2026.11.27:

| | Molecules removed | Relations removed |
|---|---|---|
| Step 1, ChEMBL | 7,217 | 356,108 |
| Step 2 adds, ChEBI application | 2,123 | 89,975 |
| Both | 9,340 | 446,083 |

Both steps remove 3.4% of the molecules and 33% of the relations that pass
the HMDB filter. Step 1 removes the same molecules as the "ChEMBL" rows of
follow-up 1.

**What step 2 adds beyond drugs.** Of its 2,123 molecules, 972 have no drug
evidence. They are mostly pesticides, food additives, dyes, solvents and
fragrances, for example atrazine, sodium sulfite, DAPI, benzene and
galaxolide. A few are made by plants or by the body, and have no ChEBI
metabolite role: beta-ionone, 2-ethylpyrazine, potassium acetate and
nitrogen.

**The xenobiotic roles.** ChEBI has six xenobiotic metabolite roles. If
these roles did not protect a molecule, the filter would remove 196 more,
among them resolvin E1, maresin 1 and 25-hydroxyvitamin D2. So they keep
protecting. A rule that removes molecules with only a xenobiotic role would
catch 404 molecules beyond ChEMBL, against 2,123 for step 2, so it cannot
replace step 2.

## Step 1 in practice

Step 1 of the filter, the ChEMBL clinical phase, is now in the code (`pypath`
commits `903f1b739`, `d0de1d722` and `9f7ced338`). We built the subset with it
over release 2026.11.27, as a trial. The published subset of that release does
not change. The filter reaches the data in the next release.

**The filter removes 7,217 drug molecules.** Before the filter, the HMDB part
of the subset holds 272,373 molecules. After it, 265,156 remain. The removed
molecules are 2.6% of the HMDB part. They bring in 356,108 of the 1,349,547
relations that pass the HMDB filter, about one relation in four.

| | Molecules |
|---|---|
| In the HMDB part before the filter | 272,373 |
| Removed by the filter | 7,217 |
| In the HMDB part after the filter | 265,156 |

The removed molecules are of two kinds:

- 3,328 have their own HMDB record.
- 3,889 are other forms of these molecules, such as a salt, a charged form or
  a mirror-image form. They were in the subset only because they share a
  structure with an HMDB molecule, so they go with it.

**Most removed molecules are approved drugs.** All of them reached at least
phase 1 of clinical trials:

| Highest clinical phase in ChEMBL | Molecules removed |
|---|---|
| Phase 4, approved | 3,776 |
| Phase 3 | 1,043 |
| Phase 2 | 2,186 |
| Phase 1 | 212 |
| **All** | **7,217** |

**Most have the HMDB status `detected`.** 4,623 are `detected`, 2,443
`expected`, 150 `quantified` and 1 `predicted`.

**The filter keeps the drugs that are also metabolites.** The HMDB part holds
9,525 molecules that reached a clinical trial. The filter keeps 2,308 of them,
because ChEBI calls them metabolites. Examples are cortisol and estradiol.

**The build agrees with this report.** The molecules that the build removes
are exactly the 7,217 molecules that the section "Follow-up 1" counts for
ChEMBL. No other molecule changes its class.

**A check by hand confirms the result.** We drew 50 removed molecules at
random and checked each one. 46 are not metabolites. They are man-made
medicines, their salts and charged forms, and man-made copies of natural
molecules. Two are natural products that are also drugs: ingenol mebutate,
from a plant, and exendin-4, from the venom of a lizard. Two are forms of
plant alkaloids whose structure is not clear. The plan asked for at least 45
of 50, so the filter passes.

## Step 2 in practice

Step 2 of the filter, the ChEBI role "application" (`CHEBI:33232`), is now in
the code and switched on (`pypath` commit `7696bec78`). It needs a ChEBI build
that keeps the "application" branch of the ChEBI roles. Release 2026.11.27 has
no such build. So we built ChEBI again from the same ChEBI file. Then we
published release 2026.12.01. That release differs from 2026.11.27 only in ChEBI. The
new ChEBI build adds 20 role terms, completes 260 others and adds 352 links
between roles. It loses no molecule. The walk from `CHEBI:33232` reaches 502
roles and 14,109 ChEBI molecules.

**Step 2 removes 2,469 molecules more than step 1.** We built the subset over
release 2026.12.01 twice: with step 1 only, and with both steps. Step 1 gives
the same result as on release 2026.11.27.

| | Molecules in the HMDB part |
|---|---|
| Before the filter | 272,373 |
| After step 1 | 265,156 |
| After steps 1 and 2 | 262,687 |
| **Removed by step 1** | **7,217** |
| **Removed by step 2** | **2,469** |
| **Removed by both steps** | **9,686** |

Step 2 removes about a third as many molecules as step 1. Most drugs that
ChEBI knows also have a clinical phase in ChEMBL, so step 1 removes them first.
No molecule changes its class, and no molecule joins the subset.

The 2,469 molecules are of two kinds:

- 1,353 have their own HMDB record.
- 1,116 are other forms of these molecules, such as a salt or a charged form.

They fall into 1,310 connectivity groups (molecules with the same
connectivity of atoms). The ChEBI roles of these groups:

| ChEBI roles of the group | Groups |
|---|---|
| Drug roles only | 632 |
| Other uses only, such as pesticides, dyes, solvents and flavourings | 576 |
| Both | 102 |
| **All** | **1,310** |

The most frequent roles are "antineoplastic agent" (193 groups),
"agrochemical" (125), "herbicide" (81), "antifungal agrochemical" (65),
"cardiovascular drug" (53) and "fluorochrome" (48).

**Most have the HMDB status `detected`.** 1,766 are `detected`, 623
`expected` and 80 `quantified`.

**About 94,300 relations go with them.** These relations use the three
predicates of the HMDB filter. Step 2 removes their metabolite end, and their
other end is not in the subset either.

**A sample shows what step 2 removes.** We drew 50 removed molecules at random.
43 are not metabolites: man-made medicines, pesticides, dyes, plasticisers and
solvents. Five are natural products with a drug role in ChEBI: scutellarin,
triptonide and ginkgolide B from plants, and oligomycin A and destomysin from
bacteria. One is a volatile in food, 3-nonen-2-one. One the body makes,
S-nitrosocysteine, but ChEBI gives it no metabolite role.

## Inputs

| Item | Value |
|---|---|
| Release | `2026.11.27`, from `/workspace/instances/metsig1/data-2026.11.19` |
| Subset | The published `metabolite_class` of the release (stage one, HMDB only) |
| HMDB | `hmdb` at `2026.11.27`. Status from the annotation `hmdb:status` |
| ChEMBL | `chembl` at `2026.11.19`, the version the release uses. Phase from the annotation `chembl:max_phase` |
| ChEBI, molecules | `chebi` at `2026.11.27`. The ChEBI number links a ChEBI ID to a release molecule |
| ChEBI, drug roles | The raw `chebi.obo.gz` in the pypath cache, version 252 of 2026-05-01. The "has role" link is `RO:0000087` there |
| HMDB fields | The raw `hmdb_metabolites.xml` in the pypath cache: DrugBank identifier, chemical formula, chemical kingdom, and the source and role tags of ChemFOnt |
| ChEBI, all roles | Every role of each molecule in the raw `chebi.obo.gz`, with the roles above it. Used for the groups of follow-up 2 and for the "application" branch (`CHEBI:33232`) of step 2 |
| ChEBI, metabolite roles | The walk from `CHEBI:25212` in the release, as signal 2 of the subset does |
| Step 2 | Release `2026.12.01`: release `2026.11.27` with `chebi` at `2026.12.01`, built from the `chebi.obo.gz` of 2026-11-27 with the parser that keeps the "application" branch |
| Code | `pypath` at `4aa1c8fbe`. The analysis used DuckDB on the release Parquet files and did not change the build |

We did not keep the analysis scripts. To repeat the measurement, follow the
section "How we found the drugs" with DuckDB on the release files.
