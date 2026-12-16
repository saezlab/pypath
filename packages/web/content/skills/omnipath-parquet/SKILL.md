---
name: omnipath-parquet
description: Query OmniPath through the hosted API or install versioned resources locally with omnipath_client and DuckDB. Use for entity search, relation exports, identifier mapping, node attributes and evidence.
---

# Use OmniPath

Use the Python client in an isolated environment. Choose API mode for targeted
queries and local mode for SQL, reproducible bulk exports or custom joins.

```python
import omnipath_client.local as op

with op.connect(mode="api") as api:
    print(api.search("TP53", limit=3).fetchall())

path = "./omnipath-example"
op.init(["signor"], data_dir=path, progress=print)
with op.connect(data_dir=path) as db:
    print(db.sql("SELECT predicate, count(*) FROM relation GROUP BY 1").fetchall())
```

By default `connect()` uses the hosted API unless a data directory is supplied
or `OMNIPATH_DATA_DIR` is set. Calling `init()` alone does not switch the default.
Use `connect(mode="local")` for the default local directory. Only local mode
supports arbitrary SQL. Both modes support search, relations and entity details.

## Install

Python 3.11 or newer. Install the client from GitHub; it needs only DuckDB, httpx and
platformdirs:

```bash
R=git+https://github.com/saezlab/omnipath
python -m pip install "omnipath-client[local] @ $R#subdirectory=packages/client"
# add pandas for .df()
```

The R package `omnipath.client` (`packages/query/r`) reads and writes the same data
directory with the same queries.

With uv, use `uv pip install` with the same arguments. Do **not** run a bare
`pip install omnipath-client`: that name on PyPI is a different package
(saezlab/omnipath-client) and does not have `init` or `connect`. The older
`omnipath` package is unrelated and can coexist.

## Choose resources

```bash
omnipath-client list        # name, version, size, installed state, tags
```

```python
for r in op.available():    # the catalog records
    print(r["resource_id"], r["version"], r["total_size_bytes"],
          [(t["dimension"], t["id"]) for t in r["tags"]])
```

Each record also has `display_name`, `description`, `license`, `website`,
`entity_count`, `interaction_count` and `files`.

Resources are tagged in four dimensions, which `init` takes as arguments:

- `topic`: `signaling`, `gene_regulation`, `metabolism`, `pharmacology`,
  `cell_cell_communication`, `disease_phenotype`, `subcellular_localization`,
  `cell_types`, `molecular_classification`, `nutrition`
- `content`: `physical_interactions`, `causal_regulation`,
  `enzyme_ptm_relationships`, `ligand_receptor_interactions`,
  `compound_target_interactions`, `protein_complexes`, `pathways`,
  `biochemical_reactions`, `molecular_transport`, `molecular_annotations`,
  `identifier_mappings`, `ontologies`, `trait_associations`,
  `literature_mentions`, `food_composition`
- `knowledge_origin`: `literature_curated`, `experimental`,
  `computationally_predicted`, `text_mined`
- `molecule`: currently unused

Tags can change between releases, so check `available()` when a tag is not
accepted. Install only what the task needs: a full release can take several GB;
most single resources are a few MB to a few hundred MB.

## Install data

```python
op.init(["signor", "intact"])                  # by name
op.init(topic="cell_cell_communication")       # by tag
op.init(topic=["signaling", "gene_regulation"], knowledge_origin="literature_curated")
op.init()                                      # every resource of the release
```

```bash
omnipath-client init signor intact
omnipath-client init --topic signaling --knowledge-origin literature_curated
```

- **Selection.** Several tags of one dimension are alternatives; different
  dimensions must all match.
- **Adding.** Resources already installed stay installed. Running `init` again
  with more names adds them and downloads only what is missing.
- **Releases.** The default `release="latest"` takes the newest version of each
  resource. `init(release="2026.10.25.1")` installs the versions that OmniPath
  release pins; a release and the resource versions it pins have different
  numbers. A data directory always holds one release: `init` with another
  release moves every installed resource to it.
- **Location.** The per-user data directory (`op.data_directory()`), or
  `OMNIPATH_DATA_DIR`, or `data_dir=...` (`--data-dir`). Pass the same
  `data_dir` to `connect`. Use a project directory when the work must be
  reproducible or kept apart from other work.
- **Raw evidence.** Original source records (`evidence_payloads`) are
  downloaded only with `include_evidence=True` (`--evidence`). Ask for them
  only when the task needs the source rows themselves.
- **Interruptions.** An interrupted `init` keeps finished resources; run it
  again to continue.

`init` contacts `OMNIPATH_API_URL` when set, otherwise the hosted API
`https://omnipath-metabo-dev.schaul.click/api`.

## Query

```python
db = op.connect(data_dir=path)       # same directory as init
db.resources()                       # installed resources, versions, tags, licences
```

`sql`, `search` and `relations` return DuckDB relations: rows are read when you
fetch or export them.

```python
rel = db.sql("SELECT * FROM relation WHERE predicate = ?", ["affects"])
rel.fetchall()                       # list of tuples
rel.df()                             # pandas (needs pandas)
rel.to_arrow_table()
rel.write_parquet("affects.parquet")
rel.filter("sign = -1").aggregate("count(*)")   # refine a result without rewriting the SQL
```

### Prebuilt queries

These run the same SQL as the hosted API (the package's step-file queries) and give
the website's answers on the installed resources.

```python
db.search("TP53")                                      # entity_key, label, entity_type, namespace, identifier, taxon, relation_count, ...
db.search("gluc", entity_types="chemical_entity", limit=50)
key = db.search("TP53").fetchone()[0]                  # entity_key of the best match

db.relations("TP53", sources="signor")
db.relations(["TP53", "MDM2"], predicates="affects", taxonomy_ids="9606")
db.relations("gene:entrez:7157")                       # every product of a gene

db.entity(key)                                         # dict: entity, annotations, summary, relationships

db.query("relation_page", entities=[key], limit=20)    # any of the API's queries by name
db.query("ontology_tree", term_id="GO:0006915", output="json")   # JSON text, as the API answers
```

- `relations` takes exact names, identifiers, entity keys or group keys
  (`gene:entrez:7157`) at either endpoint. It returns one row per relation,
  with the `relation` columns plus `annotations`, `evidence` (with molecular
  forms) and `referenced_product_records` as nested lists. At most 100,000
  relations; use SQL on `relation` for more.
- Filters, for `relations` and `search`: `sources`, `predicates`, `signs`,
  `taxonomy_ids`, `entity_types`, `partner_types`, `relation_categories`,
  `interaction_types`, `is_directed`, `min_evidence_count`,
  `reference_entity_keys`, `protein_entity_keys`, `transcript_entity_keys`,
  `isoform_identifiers`, `annotation_term_ids` and the qualifier filters. One
  value stands for a list of one. An unknown filter name raises an error that
  lists the valid ones.
- `entity` takes the exact `entity_key`. It returns None when no installed
  resource has it.
- With a subset installed, counts and merged entities cover only that subset.
- `db.query(name, **params)` runs any of the API's queries: entity and relation
  pages, facets, grouped search, ontology search and trees, molecular context,
  statistics (`omnipath_client.local.steps.names()` lists them; each file in
  `omnipath_client/local/sql/queries/` lists its parameters). A relation by default;
  `output="json"` for the API's JSON (some queries answer only as JSON).

### Bulk networks and identifier mapping

For the **union** of compound–target and gene-regulation resources, select
names first. Passing both tag dimensions to `init` takes their intersection.

```python
release = "2026.10.25.1"
tags = {"compound_target_interactions", "gene_regulation"}
names = sorted(r["resource_id"] for r in op.available(release=release)
               if any(t["id"] in tags for t in r["tags"]))
```

Check the selection and disk space before installing into a fresh directory
with `op.init(names, release=release, data_dir=path)`. Tags describe resources.
Review datasets, predicates, endpoint types and taxa for inclusion. Compound
interactions can include non-drugs. TF binding alone does not establish a
regulatory effect. Check both orientations of undirected statements.

The [worked Python example](https://github.com/saezlab/pypath/blob/monorepo/packages/client/examples/omnipath_scope_audit.py)
exports candidate networks, member attributes, evidence and unmapped rows.
Start with `--sample` for eleven resources. Its conservative projection:

- Join the integrated tables by `entity_n` and `relation_n` within one installation.
  Keep `entity_key`, `relation_key`, provenance, direction, sign and qualifiers.
  Resource-local IDs and row numbers cannot identify nodes across installations.
- For a full InChIKey use `identifier` where `namespace = 'inchikey'`.
  The connectivity block groups variants. An unresolved drug concept may
  still have a known structure. Report missing keys by resource and namespace.
- For one Entrez GeneID per node use a non-null `gene_group` with a single
  matching gene reference. Flag inconsistent taxa and ambiguous references.
  Keep complex members and genomic regions separate unless explicitly mapped.
- Preserve the original entity records and child tables. Joining several
  one-to-many tables together can multiply statements. Count statements,
  projected pairs and rejected mappings separately.

### Tables

The database holds merged entities and relations only: one row per entity and
per relation, with the resources that have it. There are no per-resource
tables or schemas.

| Name                                                                                                    | Contents                                                                                    |
| ------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------- |
| `entity`                                                                                                | one row per entity, numbered `entity_n`                                                     |
| `relation`                                                                                              | one row per relation, numbered `relation_n`, with `subject_n` / `object_n` (entity numbers) |
| `entity_identifier`, `entity_annotation`, `entity_evidence`, `relation_annotation`, `relation_evidence` | child rows, by `entity_n` / `relation_n`                                                    |
| `resources`                                                                                             | installed resources, versions, and whether raw evidence is installed                        |

An entity or relation that several resources state is one row; its `resources`
column lists them. Filter by resource with `list_contains(resources, 'signor')`
(evidence rows have a `resource` column instead). Join `relation` to `entity`
on the numbers for keys and labels:

```sql
SELECT s.label, r.predicate, o.label AS object, r.resources
FROM relation AS r
JOIN entity AS s ON s.entity_n = r.subject_n
JOIN entity AS o ON o.entity_n = r.object_n
WHERE s.reference_entity_key = 'entrez:7157'   -- TP53 and its products, whatever the canonical id
```

Evidence rows keep the resource that stated them (`resource`, `resource_version`,
and that resource's own id as `entity_id` / `relation_id`):
`SELECT * FROM relation_evidence WHERE resource = 'signor'`.

Lookup tables `init` derives, for fast filtering without scanning:

- `entity_term` (`term`, `kind`, `entity_n`): lowercase labels and
  identifiers, to find entities by name: `WHERE term = 'tp53'`
- `relation_endpoint` (`entity_n`, `side`, `relation_n`, `page_rank`, the
  relation filter columns): each relation under both its ends, sorted by
  entity, to find an entity's relations as one range
- `relation_reference` (`reference_key`, `side`, `relation_n`, `page_rank`,
  the filter columns): the same by the ends' reference keys
- `entity_group` (`group_key`, `kind`, `entity_n`): gene, reference and
  structure (`connectivity`) groups of entities
- `relation_facet` (`category`, `predicate`, `subject_type`, `object_type`,
  `taxon`, `sign`, `is_directed`, `sources`, the three qualifiers,
  `resources`, `evidence_count`, `relation_count`): each distinct combination
  of the relation filter columns, with the largest evidence count and the number of
  relations, to see which values occur together without scanning `relation`

The database is read-only. Make your own tables with `CREATE TEMP TABLE`, or
write results to Parquet.

## Schema

`entity_key` and `relation_key` are 64-character keys that identify an entity
or relation across resources. `ordinal` keeps the original order of child rows.

### `entity`

| column                                         | type         | meaning                                                                    |
| ---------------------------------------------- | ------------ | -------------------------------------------------------------------------- |
| `entity_n`                                     | int32        | Row number, in `entity_key` order                                          |
| `entity_key`                                   | string       | Canonical entity identity                                                  |
| `entity_type`                                  | string       | `protein`, `chemical_entity`, `macromolecular_complex`, …                  |
| `namespace`, `identifier`                      | string       | Canonical identifier, e.g. `uniprot` / `P04637`                            |
| `taxon`                                        | string       | NCBI taxonomy id when known                                                |
| `label`                                        | string       | Display name                                                               |
| `reference_entity_key`                         | string       | Shared reference, normally `entrez:<GeneID>`                               |
| `gene_group`                                   | string       | Entrez reference agreed on by all copies, otherwise null                   |
| `gene_reference_keys`                          | list<string> | Catalogue gene links of a product                                          |
| `group_connectivity`                           | string       | First InChIKey block (chemical structure group)                            |
| `has_hierarchy`, `parent_count`, `child_count` | bool, int64  | Ontology-style hierarchy                                                   |
| `*_count`                                      | int64        | Number of identifiers, annotations, evidence, relations (merged relations) |
| `resources`                                    | list<string> | Resources that have the entity                                             |

Child tables (each with `entity_n`, `ordinal`):

- `entity_identifier`: `ns`, `id`, `is_canonical`, `source`
- `entity_annotation`: `term`, `value`, `quantity_*` (measurement fields), `source`
- `entity_evidence`: `resource`, `resource_version`, `entity_id` (the resource's own id), `source`, `dataset`, `row_id`, `upstream_id`, `annotations`, `molecular_form`

### `relation`

| column                        | type         | meaning                                                 |
| ----------------------------- | ------------ | ------------------------------------------------------- |
| `relation_n`                  | int32        | Row number, in `relation_key` order                     |
| `relation_key`                | string       | Canonical relation identity                             |
| `statement_kind`              | string       | `relation` or `ontology`                                |
| `subject_n`, `object_n`       | int32        | Endpoint `entity_n`s; join `entity` for keys and labels |
| `subject_type`, `object_type` | string       | Endpoint types                                          |
| `*_reference_entity_key`      | string       | Endpoint references                                     |
| `predicate`                   | string       | Relation predicate, e.g. `affects`, `has_member`        |
| `taxon`                       | string       | Shared or primary taxon                                 |
| `is_directed`                 | bool         | Directed edge                                           |
| `sign`                        | int32        | `-1`, `0` or `1`                                        |
| `category`                    | string       | `interaction`, `association`, `ontology`, …             |
| `interaction_class`           | string       | Optional interaction class                              |
| `sources`                     | list<string> | Provenance sources, united over the resources           |
| `resources`                   | list<string> | Resources that state the relation                       |
| `evidence_count`              | int64        | Number of `relation_evidence` rows, over all resources  |
| `page_rank`                   | int32        | Ranking the explorer lists relations by                 |
| `*_qualifier`                 | list<string> | Biolink qualifiers                                      |

Child tables (each with `relation_n`, `ordinal`):

- `relation_annotation`: `term`, `value`, `quantity_*`, `source`, `dataset`, `scope`
- `relation_evidence`: `resource`, `resource_version`, `relation_id` (the resource's own id), `source`, `dataset`, `row_id`, `upstream_id`, `annotations`, `subject_molecular_form`, `object_molecular_form`

### `evidence_payloads` (only with raw evidence)

| column         | type   | meaning                                   |
| -------------- | ------ | ----------------------------------------- |
| `relation_key` | string | Parent relation, null for entity payloads |
| `entity_key`   | string | Parent entity, null for relation payloads |
| `source`       | string | Upstream resource                         |
| `row_id`       | string | Source row identity                       |
| `payload_json` | string | Original source record as JSON            |

Join a payload to its evidence row on `relation_key` (or `entity_key`) +
`source` + `row_id`, within the same resource (`evidence_payloads` has `_resource`).

## Without Python

The database works with any DuckDB client, for SQL only (`search`,
`relations` and `entity` need Python):

```bash
duckdb -readonly "$(python -c 'import omnipath_client.local as op; print(op.data_directory())')/omnipath.duckdb"
```

```sql
ATTACH '/path/to/omnipath.duckdb' AS omnipath (READ_ONLY);   -- from another database, R, ...
```

Without the client at all, the HTTP API serves the catalog and the files
(`https://omnipath-metabo-dev.schaul.click/api`):

```bash
API=https://omnipath-metabo-dev.schaul.click/api
curl -sS "$API/releases"                                   # published releases
curl -sS "$API/resources?shape=svelte"                     # catalog: versions, sizes, files[].url
curl -fsSL -o signor-relation.parquet "$API/resources/signor/files/relation.parquet"
curl -fsSL -o signor.zip "$API/resources/signor/download"  # every table but evidence_payloads
```

Pass `?release=<release>` to every request to pin a release. The files are the
tables above, one Parquet file each, per resource and
without the integrated rows of the database. Resource-local IDs are scoped to one resource version.

## Rules

- Use the client. Fall back to the HTTP API only without Python.
- Install the smallest selection that answers the question; add resources
  later with another `init`.
- Use `search` to turn a name into an `entity_key`, and `relations` for an
  entity's relations, before writing SQL for the same thing. Use SQL for
  counts, aggregates and anything over 100,000 relations.
- In SQL, an entity or relation is one row however many resources state it;
  filter by resource with `list_contains(resources, '...')`, and join on
  `entity_n` / `relation_n`.
- For reproducible work, pin `release=...`, use a dedicated `data_dir`, and
  record `db.resources()` (resource versions) with the results.
- Request raw evidence only when the task needs original source records.
- Write result files as Parquet.
