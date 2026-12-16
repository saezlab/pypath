# omnipath.client (R)

Ask the questions the OmniPath website answers and get the same answers: its search,
relation export and entity details. By default the hosted API answers them (API mode,
nothing is downloaded). In local mode, OmniPath resources are installed on your
machine into the DuckDB database the API serves a release from; it answers the same
questions and takes any SQL.

This is the R counterpart of the Python package `omnipath_client`
(`packages/client`, module `omnipath_client.local`). Both read and write the same data directory and run the same SQL,
so a directory installed from R can be queried from Python and the other way round.
Neither needs Python, the API or its queries to query.

```r
library(omnipath.client)

api <- op_connect()                                    # API mode
op_search(api, "TP53")
op_disconnect(api)

op_init(topic = "signaling")                           # local mode: download, write the database
con <- op_connect(op_data_directory())
op_sql(con, "SELECT * FROM relation WHERE list_contains(resources, 'signor') LIMIT 5")  # your SQL
op_search(con, "TP53")                                 # the website's search
op_relations(con, "TP53", sources = "signor")          # the website's relation export
op_entity(con, op_search(con, "TP53")$entity_key[1])   # one entity's details
op_query(con, "ontology_tree", term_id = "GO:0006915", output = "json")  # any query by name
op_metsigdb(api, resource = "Reactome", entity = "HMDB0000538")  # metabolites in sets (API, or a release database)
op_disconnect(con)
```

## Install

From this checkout:

```r
install.packages(c("DBI", "duckdb", "httr2", "jsonlite"))
install.packages("packages/query/r", repos = NULL, type = "source")
```

Requires R 4.1 or newer and the R package `duckdb` 1.5 or newer. The name
`omnipath.client` keeps it apart from the Bioconductor package OmnipathR, which reads
the legacy web service.

## Initialize

```r
op_init()                              # every resource of the latest release
op_init(topic = "cell_cell_communication")
op_init(c("signor", "intact"))         # by name
op_available()                         # what a release offers: versions, sizes, tags
```

Selection, updates, releases, raw evidence and interruptions work as in the Python
client: resources are chosen by name and by the catalog's tags (`topic`, `content`,
`molecule`, `knowledge_origin`); a later `op_init()` moves every installed resource to
the requested release and downloads only what is missing; `include_evidence = TRUE`
adds raw evidence payloads; an interrupted run keeps the resources it finished.

The data directory is the same as the Python client's: the directory given
(`data_dir`), else `OMNIPATH_DATA_DIR`, else the per-user default
(`~/Library/Application Support/omnipath` on macOS, `~/.local/share/omnipath` on
Linux, `%LOCALAPPDATA%\omnipath\omnipath` on Windows). `op_data_directory()` returns it.

The database holds **native DuckDB tables**,
the same database the API serves a release from, and any change to the installed
resources writes it anew. It is written in DuckDB 1.5's storage format, so clients
with an older DuckDB than R's can read it.

`op_connect()` is in API mode unless it gets a data directory (or
`OMNIPATH_DATA_DIR` is set, or `mode = "local"`); in API mode `release` and `api_url`
choose the release and the API, and `op_sql()` needs local mode.

## A release database

A release database, as the API serves it (`<data root>/serving/<release>.duckdb`),
opens in place: read-only, with no download and no `op_init()`. Give the data root and
the release, or the file itself; the release is checked against the database, and a
database in another format or query layer than this package's is refused.

```r
con <- op_connect(
  database = Sys.getenv("OMNIPATH_DATA_ROOT"),
  release = "2026.11.27",
  temp_directory = "~/tmp/duckdb-spill"
)
op_sql(con, "SELECT release FROM database_info")
op_relations(con, "NFE2L2", sources = "collectri2", predicates = "biolink:affects")
op_metsigdb_sets(con, resource = "Reactome", set = "R-HSA-9755511")
op_metsigdb(con, set = "R-HSA-9755511", exclude_metabolites = "all", group = TRUE)
op_exclusion_metabolites(con, exclusion_class = "ions", limit = 5, total = TRUE)
op_database_info(con)  # release, built_at (UTC), sha256, ...; verify = TRUE hashes the file
op_disconnect(con)
```

Besides `op_sql()`, `op_search()` and `op_relations()`, it answers `op_metsigdb()` and
`op_metsigdb_sets()` from the release's MetSigDB subset, and `op_exclusion_metabolites()`
and `op_exclusion_metabolite_report()` from its exclusion metabolite subset, with the
API's filters, rules and answers. DuckDB spills to `temp_directory` (by default a folder in `tempdir()`),
never next to the database. `op_database_info()` gives what identifies the file, for a
pipeline to record and to stop when it changes; `verify = TRUE` needs `openssl`.

To install into a private library:

```sh
R CMD INSTALL --library=.Rlib packages/query/r
```

and in R, `.libPaths(c(normalizePath(".Rlib"), .libPaths()))` before
`library(omnipath.client)`.

## SQL

In local mode `op_connect()` returns a read-only DBI connection, so everything DBI and
dplyr offer works on it:

```r
con <- op_connect(op_data_directory())
op_sql(con, "SELECT label, resources FROM entity WHERE identifier = ?", list("P04637"))
DBI::dbGetQuery(con, "SELECT predicate, count(*) FROM relation GROUP BY 1")
dplyr::tbl(con, "relation") |> dplyr::filter(sign == -1) |> dplyr::count(predicate)
```

The tables are those of the Python client's README: merged `entity` and `relation`
(one row each, with the `resources` that have it, as a list; filter with
`list_contains(resources, 'signor')`), their child and lookup tables, and `resources`.
There are no per-resource tables.

## Prebuilt queries

```r
op_search(con, "gluc", entity_types = "chemical_entity", limit = 50)
op_relations(con, "gene:entrez:7157", predicates = "affects", taxonomy_ids = "9606")
op_relations(con, protein_entity_keys = key, isoform_identifiers = "uniprot:P04637-2")
op_entity(con, key, simplify = FALSE)   # the API's JSON as nested lists
op_query(con, "relation_page", entities = key, limit = 20L)
```

- `op_search()` and `op_relations()` return data frames; `lazy = TRUE` returns a
  dplyr table instead (needs dplyr and dbplyr). Annotations, evidence and product
  records are list columns.
- Filters are the explorer's, by the same names as in Python; a character vector is a
  list of values. Unknown filters and Biolink names are errors naming them; a source
  that is not installed is an error listing the installed ones.
- `op_query()` runs any of the shared queries by name (the files in `inst/sql/queries`:
  entity and relation pages, facets, grouped search, ontology, molecular context,
  statistics, ...) with their parameters; `output = "json"` returns the API's JSON.
  In API mode the API runs it.
- The answers are the Python client's and the hosted API's: the three clients run the
  same SQL files (`packages/query/README.md` describes them). See the Python client's
  README for the differences from the hosted API.

## Validation

```bash
Rscript -e 'testthat::test_local("packages/query/r")'
uv run pytest packages/client/tests/local/test_r_client.py -q
```

The tests replace the package's two HTTP functions with readers of
`tests/testthat/fixtures` (the Python client tests' resources, written by
`uv run python packages/query/r/tests/make_fixtures.py`). `test_r_client.py` installs
the same resources with both clients and checks that each reads the other's database
without writing it again and gives the same answers. The SQL files in `inst/sql/` are
copied from `packages/query/sql/` by
`packages/query/scripts/generate_contract.py`; do not edit them here.
