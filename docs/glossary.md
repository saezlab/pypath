# Glossary

The terms we use in code, documentation and discussion. The key terms come
first. Read those before the other pages. When two words could mean the same
thing, this page says which one we use. [Names to retire](#names-to-retire)
lists the words that the code still uses but that we replace.

## Key terms

### Resource
One upstream data provider as built by us, for example SIGNOR or ChEBI. A
resource can contain several datasets.

### Resource version
One immutable, numbered directory of Parquets for a resource, for example
`resources/signor/1.0.0/`. Independent of the provider's own release number.

### Release
A JSON manifest pinning one version of each included resource, plus the digest
of each build manifest, for example `2026.09`. Immutable once published.

### Latest
The API default: the highest numeric version of each resource, including newly
added resources. Changes as builds are published.

### Common schema
The flat, uniform tables that every resource maps to: entities, relations,
identifiers, annotations and evidence (`omnipath_core/schema.py`). Two kinds of
data use it: the [resource tables](#resource-tables) of one resource version and
the [integrated tables](#integrated-tables) of a release. It is the only
interface between build, serving and PostgreSQL, and it is published as Parquet.
Its version is the [serving schema version](#serving-schema-version).

### Collection
A table set that an expert designs for one application and that the build
derives from the integrated tables, for example MetSigDB, the exclusion
metabolites, COSMOS, MetalinksDB or intercell. Each collection has its own
manifest and pins its release. A collection can contain named sets. Some
collections are defined by a [preset](#preset).

### Entity
One row of the `entity` table: a typed thing such as a protein, gene, chemical,
complex or ontology class. Identified by its [entity key](#entity-key).

### Entity type
The Biolink type reported by the source, for example `protein` or `gene`.
Resolution never changes it.

### Reference entity key
The shared grouping reference of an entity, normally `entrez:<GeneID>`. A
protein, a gene and an RNA of the same gene share it while keeping separate
entity keys. Also called *gene reference*.

### Molecular form
The occurrence-level description of what exactly was observed: product
pointer, isoform, sequence identifiers, modifications and variants. Missing
fields mean unspecified.

### Relation
A subject–predicate–object row of the common schema, with its qualifiers and
evidence. Ontology links (`is_a`, `part_of`) are relations too. The column
`statement_kind` says which: `relation` or `ontology`. In PostgreSQL, `relation`
is the graph triple (subject, predicate, object), and several qualified
relations can share one triple.

### Interaction
The integrated record of molecular interactions, made from the relations of all
resources: one row per interaction or reaction event, with its
[participants](#participant). The interactions API serves it. Ontology links are
relations but not interactions.

### Evidence
One source occurrence supporting an entity or relation:
`{source, dataset, row_id, upstream_id, annotations, molecular forms}`.
Evidence is a multiset, so identical occurrences are kept.

### Reference library
What matching reads during resource builds: the hub indexes plus the identity
library (`omnipath-identity-v2`) of identity decisions. Built offline from hubs.
Also called the identity layer.

### Anchor
An identifier that defines identity on its own: the full InChIKey for
chemicals, the Goslin name for lipids without a structure, the primary UniProt
accession for proteins, the NCBI GeneID for genes and the Rhea master reaction
for reactions. Reference entities are built around anchors.

### Abstain
Resolution's choice to leave an observation unresolved because its evidence is
missing, conflicting or ambiguous. Deliberate behavior, not a failure.

### Build phase
One of the seven steps from the sources to the served database. Each phase has
one output.

| Phase | What it does | Output |
|---|---|---|
| Reference | Builds the identity and translation data from reference resources | reference library |
| Extraction | Downloads and parses a resource (`raw()`) | source rows |
| Harmonization | Maps to Biolink and vocabularies, flattens, resolves identifiers against the reference library | resource tables |
| Integration | Merges the resources: one identity and one label per entity, merged relations, level mappings | integrated tables |
| Derivation | Builds the collections from the integrated tables | collections |
| Publication | Pins, hashes and publishes a release | release manifest and Parquet files |
| Loading | Copies a release into PostgreSQL and builds the indexes | serving database |

## Naming rules

### Slugs
Every value that we control is a lowercase `snake_case` slug: variable, column,
argument and table names, identifier types, resource names, entity types and
every stored vocabulary value. No spaces, hyphens, CamelCase or source-specific
capitals. A source's own spelling, such as `NCBI_TaxID` or `UniProtKB-AC`, is
allowed only where we read the source. The mapper converts it to our slug at
once.

### Identifier type names
Each [ID type](#id-type) has one canonical slug, in its explicit form, for
example `refseq_protein` or `uniprot_trembl`. The short traditional names, such
as `refseqp` or `trembl`, stay valid as synonyms. Inputs accept the canonical
slug and its synonyms. Outputs always use the canonical slug. The one list of
slugs and synonyms is `id_types.yaml`.

### Resource names
A resource has three names: the slug (`lipidmaps`, stored and used in code),
the short name (`LIPID MAPS`, shown to users) and the full name. Store the
slug. Read the other two from the resource metadata.

### Interaction partners
Use `source` and `target` for the partners of a directed interaction, and `a`
and `b` for an undirected one. Enzyme–substrate relations use `enzyme` and
`substrate`. Hyperedges use [participants](#participant) with roles.

### Table names
Table names are singular: `entity`, `relation`, `interaction`.

### Abbreviations
These short forms are allowed in names, with these meanings only: `ac`
accession, `cv` controlled vocabulary, `ecm` extracellular matrix, `lig`
ligand, `lncrna` long non-coding RNA, `mirna` microRNA, `pre` and `mat`
precursor and mature, `pri` and `sec` primary and secondary, `ptm`
post-translational modification, `rec` receptor, `tf` transcription factor.

## Other terms

### Aggregator knowledge source
A resource that passes on data from another resource, for example a database
that imports SIGNOR. The Biolink slot `aggregator_knowledge_source`. The
resource that first made the statement is the
[primary knowledge source](#primary-knowledge-source).

### Ambiguous
More than one candidate entity survives resolution, so matching abstains.

### Annotation
A `{term, value, quantity, source, dataset}` attribute attached to an entity,
relation or evidence occurrence. Terms are Biolink slots or ontology CURIEs.
On relations, `scope` says whether it describes the relation, subject or object.

### Arity
The number of participants of an interaction: 2 for a binary interaction, more
for a [hyperedge](#hyperedge).

### Base checkpoint
The point in a PostgreSQL load where all base tables, constraints and indexes
are committed and validated. Later checkpoints resume from here.

### Binary edge
An interaction with exactly two participants: a subject and an object, or `a`
and `b` when it is undirected. Most resources assert binary edges. A binary edge
can also be a [projection](#projection) of a [hyperedge](#hyperedge).

### Biolink
The [Biolink Model](https://biolink.github.io/biolink-model/) supplies our entity
types, predicates, qualifiers and annotation slots.

### Build manifest
`build_manifest.json` in each resource version: versions, row counts, sizes and
SHA-256 checksums of the resource tables, plus build provenance.

### Candidate
An entity in the reference library that a lookup key points to. Matching
intersects the candidates of all votes.

### Checkpoint
A durable, separately committed step of a PostgreSQL load: the base, a shared
derivation or a collection. Recorded in `parquet_phase`.

### Complex
An entity made of several molecules, usually proteins, with an optional
stoichiometry. A complex is one entity. Its members are linked by membership.

### Component
A connected group of anchorless hub records without a cross-reference to an
anchored record, linked by cross-references. It becomes one entity only if it
holds at most one record per hub. Otherwise every record stays its own entity.

### Connectivity
The first 14-character block of an InChIKey, which encodes the molecular
skeleton without stereochemistry or charge. Used to group chemicals at query time.

### Consensus
The direction or sign of an interaction that most of its resources assert:
`consensus_direction`, `consensus_stimulation` and `consensus_inhibition`.

### Curation effort
The number of distinct resource and reference pairs that support an
interaction. A measure of how much curation an interaction has.

### Entity key
SHA-256 of `(entity_type, id_type, identifier)`. Two rows with the same
identifier but different types have different keys.

### Enzyme–substrate
A relation in which an enzyme modifies a substrate at a residue, for example a
kinase that phosphorylates a protein. The modification is a
[PTM](#ptm).

### Evidence payload
The raw source record as JSON, stored in `evidence_payloads.parquet` and linked
to evidence by `row_id`.

### Fallback
The result when resolution cannot establish a reference: the observation keeps
its own native identifier (or reported product), with annotations explaining why.
Also called a *native identity*.

### Gene reference
See [reference entity key](#reference-entity-key).

### Gene mapping status
`resolved`, `ambiguous`, `conflict` or `missing`: the outcome of gene-level
resolution for one occurrence. Anything but `resolved` is stored as the
`omnipath:gene_mapping_status` annotation.

### Generation
One complete, immutable identity library, named by the fingerprint of its hub
indexes and rules code. Each resource build pins one and records it.

### Hot column
A typed, indexed column of a serving table, used for filters, sorting and
ranges. An attribute that most queries do not need stays in the
[long tail](#long-tail).

### Hub
A normalized export of a reference database (UniProt, NCBI Gene, ChEBI,
PubChem, …): rows of *record carries identifier*, used to build the reference library.

### Hyperedge
An interaction with more than two participants, for example a reaction or the
assembly of a complex. Stored as one interaction, not as pairs. Its
[binary edges](#binary-edge) are a [projection](#projection).

### ID type
The kind of an identifier, for example `uniprot`, `entrez` or `chebi`. The
column name is `id_type`. See [identifier type names](#identifier-type-names).

### inputs_v2
The pypath module that parses source resources into typed entities and
relations. It is the input of every resource build.

### Integrated tables
The common-schema tables of one release, with all resources merged. The output
of the Integration [build phase](#build-phase).

### Intercell
A collection that describes the roles of proteins in intercellular
communication, for example ligand, receptor or extracellular matrix, and their
localization.

### Interaction class
The type of an interaction in the build, for example `signaling`, `tf_target`,
`ligand_receptor` or `transport`. The predicate of a relation sets its class.

### Long tail
The attributes that are too sparse for a [hot column](#hot-column). PostgreSQL
keeps them in one `jsonb` column. Moving an attribute from the long tail to a
hot column is a mechanical change.

### Mapped records
What a resource's mapper yields: typed entity and relation records in Biolink
terms, before identifier resolution. In memory only, never published.

### Mapping
Translation of identifiers from one ID type to another, for example from
UniProt to Entrez. Provided by `omnipath_utils`.

### NCBI taxonomy ID
The NCBI Taxonomy number of an organism, for example `9606` for human. The
column name is `ncbi_tax_id`, and the value is an integer. Empty when the
assertions conflict. Use `organism` only for an argument that also accepts
names, such as `human` or `Homo sapiens`.

### Occurrence
A single appearance of an entity or relation in a source row. Each occurrence
becomes one [evidence](#evidence) item.

### Orthology
Translation of genes and proteins from one organism to another, for example
from human to mouse. Provided by `omnipath_utils`.

### Participant
One party to an interaction: an entity in a role (for example `subject`,
`object`, `reactant`, `product` or `enzyme`), with an optional side,
stoichiometry and compartment.

### Policy
The per-entity-type matching rules: which library is used, which ID types
vote, which need a taxon and how labels are chosen.

### Predicate
The Biolink relationship of a relation, for example `affects` or `physically_interacts_with`.

### Preset
A stored, named query over the interaction record: the resources, interaction
classes, evidence and attributes to include. The API runs it at request time.
A preset is one way to define a [collection](#collection). It is not a
collection by itself.

### Primary knowledge source
The resource that first made a statement, as opposed to a resource that only
passes it on. The Biolink slot `primary_knowledge_source`. See
[aggregator knowledge source](#aggregator-knowledge-source).

### Product
A gene product with its own reusable entity row: a primary UniProt protein or a
specifically reported transcript. Referenced from molecular forms. Do not use
"product" for a [collection](#collection).

### Projection
The [binary edges](#binary-edge) that the build or the API derives from a
[hyperedge](#hyperedge), for example substrate to product or enzyme to
substrate of a reaction. The projection rules say which role pairs give an
edge and which currency metabolites, such as water or ATP, to leave out. A
projection is derived again from the hyperedge every time. It is not a second
source of truth.

### PTM
Post-translational modification: a chemical change of a protein at a residue,
for example phosphorylation of a serine.

### Qualifier
A Biolink annotation that changes what a relation means (for example direction
or aspect). Qualifiers are part of the relation key.

### Quarantined
A hub record that claims more than one anchor. It stays its own entity and
never joins others. In matching, its identifier votes for every anchor it
claims, so the other identifiers decide.

### Reference list
A complete list of the identifiers of one ID type for one organism, for
example all reviewed human UniProt accessions. Used to recognize and check
identifiers.

### Resource tables
The common-schema tables of one resource version. The output of the
Harmonization [build phase](#build-phase).

### Serving schema version
The version of the common schema (currently 5). Separate from the
build-manifest `schema_version` (1).

### Sign and direction
`is_directed`, `is_stimulation` and `is_inhibition` have three values: true,
false and empty. Empty means that no resource asserts the attribute. That is
different from false, which a resource asserts.

### Vote
A normalized identifier from an observation that is allowed to take part in
matching. Names never vote. Gene symbols vote only with a taxon.

## Names to retire

The code still uses these words. Use the new name in new code and in all
text. Rename the old ones when the code around them changes.

| Old name | New name | Where the old name is |
|---|---|---|
| silver, silver schema | [mapped records](#mapped-records) | `omnipath_core/silver_schema.py`, `SilverExtractor` |
| bronze | (none: legacy download cache) | `omnipath_resources/bronze` |
| statement | [relation](#relation) | `statement_kind` |
| Parquet contract, normalized tables, canonical schemas | [common schema](#common-schema) | `omnipath_core/schema.py` docstring |
| subset | [collection](#collection) | `omnipath_subsets`, `subsets/<release>/` |
| network view | [preset](#preset) or [collection](#collection) | `omnipath_subsets/network_views` |
| phase (of a PostgreSQL load) | [checkpoint](#checkpoint) | `parquet_phase` |
| projection (of a PostgreSQL load) | (a new name for that load step) | `omnipath_postgres/projection.py` |
| namespace, ns | [ID type](#id-type), `id_type` | `entity.namespace`, `Namespace` in `omnipath_core/naming.py` |
| taxon | [NCBI taxonomy ID](#ncbi-taxonomy-id), `ncbi_tax_id` | `entity.taxon`, `relation.taxon` |
| hyphenated ID type slugs | snake case slugs | `uniprot-sec`, `genesymbol-syn` |
| via | [aggregator knowledge source](#aggregator-knowledge-source) | legacy pypath |
| mirnatarget | `mirna_target` | legacy API token |
| dataset (a named slice of the network) | [collection](#collection) or [preset](#preset) | legacy API. "Dataset" stays as the name of a part of a resource. |
