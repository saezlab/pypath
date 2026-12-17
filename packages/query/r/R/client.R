#' Connect to OmniPath
#'
#' Two modes with the same [op_search()], [op_relations()] and [op_entity()]:
#'
#' - `"api"` (the default without `data_dir` and `OMNIPATH_DATA_DIR`): the hosted
#'   API answers, for `release`; nothing is downloaded.
#' - `"local"` (the default with `data_dir` or `OMNIPATH_DATA_DIR`): the data
#'   directory's DuckDB database, opened read-only, as a DBI connection; also for
#'   [op_sql()], DBI (`DBI::dbGetQuery()`) and dplyr (`dplyr::tbl(con, "relation")`).
#'   Checks that every installed file is complete, and writes the database again when
#'   it does not describe the installation (a moved directory, an interrupted
#'   [op_init()], another client version).
#'
#' @param data_dir The data directory; see [op_data_directory()].
#' @param mode `"api"`, `"local"` or `NULL` for the default.
#' @param api_url The API (API mode); by default `OMNIPATH_API_URL` or the
#'   development deployment.
#' @param release The release the API answers for (API mode).
#' @param memory_limit DuckDB's memory limit.
#' @param threads DuckDB's threads, or `NULL` for its default.
#' @param timeout Seconds to wait for the API to connect (API mode).
#' @param database A release database to open in place, read-only, with no download
#'   (local mode): a `serving/<release>.duckdb` file, or the data root holding it with
#'   `release` naming it, e.g. `op_connect(database = Sys.getenv("OMNIPATH_DATA_ROOT"),
#'   release = "2026.11.27")`. `release` is checked against the database. Besides
#'   [op_sql()], [op_search()] and [op_relations()], it answers [op_metsigdb()] and
#'   [op_metsigdb_sets()] from the release's MetSigDB subset, and
#'   [op_exclusion_metabolites()] and [op_exclusion_metabolite_report()] from its
#'   exclusion metabolite subset; [op_database_info()] identifies the file.
#' @param temp_directory Where DuckDB spills; by default a folder in [tempdir()] for a
#'   release database, never next to it.
#' @return A DBI connection (local mode) or an API handle; close either with
#'   [op_disconnect()].
#' @export
op_connect <- function(data_dir = NULL, mode = NULL, api_url = NULL, release = "latest",
                       memory_limit = "2GB", threads = NULL, timeout = 120,
                       database = NULL, temp_directory = NULL) {
  if (!is.null(database)) {
    if (!is.null(mode) && !identical(mode, "local")) {
      stop("A release database is read in local mode", call. = FALSE)
    }
    if (!is.null(data_dir)) stop("Give data_dir or database, not both", call. = FALSE)
    return(.release_database_connection(database, release, memory_limit, threads, temp_directory))
  }
  if (is.null(mode)) {
    mode <- if (!is.null(data_dir) || nzchar(Sys.getenv("OMNIPATH_DATA_DIR", ""))) "local" else "api"
  }
  if (identical(mode, "api")) {
    if (!is.null(data_dir)) stop("API mode reads no data directory; use mode = \"local\"", call. = FALSE)
    return(.api_connection(api_url, release, timeout, memory_limit, threads))
  }
  if (!identical(mode, "local")) stop("mode must be \"api\" or \"local\"", call. = FALSE)
  root <- op_data_directory(data_dir)
  installation <- .read_installation(root)
  if (is.null(installation) || !length(installation$resources)) {
    .fail("No OmniPath data in ", root, "; run omnipath.client::op_init() first")
  }
  for (record in installation$resources) {
    for (name in c(vapply(record$files, function(f) f$name, ""), paste0(.serving(), ".parquet"))) {
      .check_file(root, record, name)
    }
  }
  if (!.in_sync(root, installation)) {
    tryCatch(
      .synchronize(root, installation, memory_limit),
      error = function(e) .fail("The database in ", root, " is out of date; run op_init() again (", conditionMessage(e), ")")
    )
  }
  .open_database(file.path(root, .database_file), memory_limit, threads, temp_directory)
}

# A database read-only, with the contract's settings; DuckDB spills to temp_directory.
.open_database <- function(path, memory_limit, threads, temp_directory = NULL) {
  config <- if (is.null(temp_directory)) list() else list(temp_directory = temp_directory)
  drv <- duckdb::duckdb(dbdir = path, read_only = TRUE, config = config)
  con <- DBI::dbConnect(drv)
  DBI::dbExecute(con, sprintf("SET memory_limit = %s", .quote(memory_limit)))
  if (!is.null(threads)) DBI::dbExecute(con, sprintf("SET threads = %d", as.integer(threads)))
  for (name in names(.contract()$settings)) {
    DBI::dbExecute(con, sprintf("SET %s = %s", name, .scalar_literal(.contract()$settings[[name]])))
  }
  # The SQL writes lambdas as `x -> ...`, which DuckDB 2 refuses unless told otherwise
  # (DuckDB 1.5 accepts the setting too). Not in the contract: it would change the query
  # layer every database records.
  DBI::dbExecute(con, "SET lambda_syntax = 'ENABLE_SINGLE_ARROW'")
  con
}

# The path of a release database: a .duckdb file, or a data root's serving/<release>.duckdb.
.release_database_path <- function(database, release) {
  path <- path.expand(database)
  if (dir.exists(path)) {
    if (is.null(release) || !nzchar(release) || identical(release, "latest")) {
      .fail(path, " is a data root: name the release, e.g. release = \"2026.11.27\"")
    }
    path <- file.path(path, "serving", paste0(release, ".duckdb"))
  }
  if (!file.exists(path) || dir.exists(path)) .fail("No release database at ", path)
  normalizePath(path)
}

.release_database_connection <- function(database, release, memory_limit, threads, temp_directory) {
  path <- .release_database_path(database, release)
  temp_directory <- temp_directory %||% file.path(tempdir(), "omnipath-duckdb")
  dir.create(temp_directory, recursive = TRUE, showWarnings = FALSE)
  con <- .open_database(path, memory_limit, threads, temp_directory)
  info <- tryCatch(
    DBI::dbGetQuery(con, "SELECT release, database_format, query_layer FROM database_info"),
    error = function(e) {
      DBI::dbDisconnect(con, shutdown = TRUE)
      .fail(path, " is not an OmniPath release database")
    }
  )
  problem <- NULL
  if (!identical(as.integer(info$database_format), as.integer(.contract()$database_format)) ||
      !identical(info$query_layer, .query_layer())) {
    problem <- sprintf(paste0("%s (release %s) has database format %s and query layer %s; this ",
      "client reads format %s, query layer %s. Use the client of the commit that built it, ",
      "or a database built by this one."), path, info$release, info$database_format,
      info$query_layer, .contract()$database_format, .query_layer())
  } else if (!is.null(release) && !identical(release, "latest") && !identical(release, info$release)) {
    problem <- sprintf("%s holds release %s, not %s", path, info$release, release)
  }
  if (!is.null(problem)) {
    DBI::dbDisconnect(con, shutdown = TRUE)
    .fail(problem)
  }
  con
}

#' What identifies the database
#'
#' For a pipeline to record, and to stop when it changes.
#'
#' @param con A local connection from [op_connect()].
#' @param verify Hash the file (a minute or more for a release database) and compare it
#'   with the sha256 its build recorded; needs the package openssl.
#' @return A list: `path`, `release`, `built_at`, `built_by`, `database_format`,
#'   `query_layer`, the file's `size_bytes` and `modified_at` (seconds since 1970), and for a release
#'   database the `sha256` and `code_version` its build recorded
#'   (`serving/<release>.json`); with `verify`, `sha256_verified`.
#' @export
op_database_info <- function(con, verify = FALSE) {
  if (.is_api(con)) stop("op_database_info() reads a local database", call. = FALSE)
  path <- normalizePath(con@driver@dbdir)
  # built_at as ISO 8601 text in UTC, as Python gives it, whatever the session's time zone
  # (and without ICU, which R's DuckDB lacks).
  row <- DBI::dbGetQuery(con, paste("SELECT release, strftime(make_timestamp(epoch_us(built_at)),",
    "'%Y-%m-%dT%H:%M:%S.%fZ') AS built_at, built_by, database_format, query_layer FROM database_info"))
  info <- c(list(path = path), as.list(row), list(
    size_bytes = file.size(path),
    modified_at = as.numeric(file.mtime(path)),
    sha256 = NULL,
    code_version = NULL
  ))
  record <- sub("\\.duckdb$", ".json", path)
  if (!identical(basename(path), .database_file) && file.exists(record)) {
    recorded <- jsonlite::read_json(record)
    info$sha256 <- recorded$sha256
    info$code_version <- recorded$code_version
  }
  if (isTRUE(verify)) {
    if (!requireNamespace("openssl", quietly = TRUE)) {
      stop("verify = TRUE needs the package openssl", call. = FALSE)
    }
    stream <- file(path, "rb")
    actual <- tryCatch(as.vector(as.character(openssl::sha256(stream))), finally = close(stream))
    if (!is.null(info$sha256) && actual != info$sha256) {
      .fail(path, " has sha256 ", actual, "; its build recorded ", info$sha256)
    }
    info$sha256 <- actual
    info$sha256_verified <- TRUE
  }
  info
}

.check_file <- function(root, record, name) {
  path <- file.path(.resource_dir(root, record), name)
  if (file.exists(path)) {
    real <- normalizePath(path)
    if (!startsWith(real, paste0(normalizePath(root), .Platform$file.sep))) {
      .fail("Installed file escapes the data directory")
    }
  }
  size <- NULL
  for (f in record$files) if (identical(f$name, name)) size <- f$size_bytes
  if (!file.exists(path) || (!is.null(size) && file.size(path) != size)) {
    .fail("Missing or truncated file: ", path, "; run op_init() again")
  }
}

#' Close a connection
#'
#' @param con A connection from [op_connect()].
#' @export
op_disconnect <- function(con) {
  if (.is_api(con)) {
    DBI::dbDisconnect(con$state$db, shutdown = TRUE)
    return(invisible(NULL))
  }
  DBI::dbDisconnect(con, shutdown = TRUE)
  invisible(NULL)
}

#' The installed resources
#'
#' @param data_dir The data directory; see [op_data_directory()].
#' @return The installed resources' catalog records.
#' @export
op_resources <- function(data_dir = NULL) {
  installation <- .read_installation(op_data_directory(data_dir))
  if (is.null(installation)) list() else installation$resources
}

#' Run SQL on the database
#'
#' `entity`, `relation` and the other tables over every installed resource (with
#' `_resource` and `_resource_version`), one resource's tables as `signor.relation`,
#' and the macros `op_search`, `op_relations` and `op_entity`. Caller-supplied local
#' SQL; not a sandbox.
#'
#' @param con A connection from [op_connect()].
#' @param query SQL.
#' @param params Values for `?` placeholders, or `NULL`.
#' @return A data frame.
#' @export
op_sql <- function(con, query, params = NULL) {
  if (.is_api(con)) {
    stop("op_sql() needs a local installation: run op_init(), then op_connect(data_dir)", call. = FALSE)
  }
  if (is.null(params)) DBI::dbGetQuery(con, query) else DBI::dbGetQuery(con, query, params = unname(params))
}

# Prebuilt queries ---------------------------------------------------------------

# Macro parameters that take one value; every other filter takes a list, and one
# value stands for a list of one.
.scalars <- c("gene_mode", "molecular_endpoint_mode", "is_directed", "sign", "min_evidence_count", "max_results", "max_relations", "after_relation_key")
.biolink <- c(predicates = "predicate", interaction_types = "class", entity_types = "class", partner_types = "class")

.parameters <- function(con, macro, internal) {
  if (file.exists(file.path(.sql_dir(), "queries", paste0(macro, ".sql")))) {
    return(sort(setdiff(names(.load_query(macro)$params), c(internal, "resources"))))
  }
  row <- DBI::dbGetQuery(con, sprintf(
    "SELECT parameters FROM duckdb_functions() WHERE function_name = %s LIMIT 1", .quote(macro)
  ))
  sort(setdiff(unlist(row$parameters), internal))
}

.filters <- function(con, macro, internal, filters) {
  available <- .parameters(con, macro, internal)
  unknown <- setdiff(names(filters), available)
  if (length(unknown)) {
    stop(sprintf("Unknown filters: %s; available: %s", .format_names(sort(unknown)), .format_names(available)), call. = FALSE)
  }
  sources <- unlist(filters$sources)
  installed <- DBI::dbGetQuery(con, "SELECT resource_id FROM resources ORDER BY 1")$resource_id
  missing <- setdiff(sources, installed)
  if (length(missing)) {
    stop(sprintf("Resources unavailable here: %s; installed: %s", .format_names(sort(missing)), .format_names(installed)), call. = FALSE)
  }
  # Biolink names now, not when the rows are read: the macros check them with the
  # same op_biolink, which raises an error naming an unknown one.
  for (name in intersect(names(.biolink), names(filters))) {
    if (length(unlist(filters[[name]]))) {
      tryCatch(
        DBI::dbGetQuery(con, sprintf(
          "SELECT list(name) AS names FROM op_biolink(%s, %s)", .quote(.biolink[[name]]), .literal(filters[[name]], TRUE)
        )),
        error = function(e) stop(sub("^.*?(Unknown Biolink [^\n]*).*$", "\\1", conditionMessage(e)), call. = FALSE)
      )
    }
  }
  filters
}

.arguments <- function(filters) {
  vapply(names(filters), function(name) {
    sprintf("%s := %s", name, .literal(filters[[name]], as_list = !(name %in% .scalars)))
  }, "")
}

# A query's rows as a data frame, or (lazy) a dplyr table over them.
.lazy_or_frame <- function(con, frame, lazy) {
  if (!isTRUE(lazy)) return(frame)
  if (!requireNamespace("dplyr", quietly = TRUE) || !requireNamespace("dbplyr", quietly = TRUE)) {
    stop("lazy = TRUE needs the packages dplyr and dbplyr", call. = FALSE)
  }
  name <- paste0("op_result_", as.integer(stats::runif(1, 1, 1e9)))
  duckdb::duckdb_register(con, name, frame)
  dplyr::tbl(con, name)
}

.call <- function(con, macro, positional, filters, lazy) {
  sql <- sprintf("SELECT * FROM %s(%s)", macro, paste(c(positional, .arguments(filters)), collapse = ", "))
  if (isTRUE(lazy)) {
    if (!requireNamespace("dplyr", quietly = TRUE) || !requireNamespace("dbplyr", quietly = TRUE)) {
      stop("lazy = TRUE needs the packages dplyr and dbplyr", call. = FALSE)
    }
    return(dplyr::tbl(con, dplyr::sql(sql)))
  }
  DBI::dbGetQuery(con, sql)
}

#' Search entities as the explorer does
#'
#' Entities matching a name or identifier, merged across resources and ranked as in
#' the explorer's search. The query `entity_search`.
#'
#' @param con A connection from [op_connect()].
#' @param query A name, identifier, `ns:id` CURIE or entity key.
#' @param limit The number of entities.
#' @param ... The explorer's filters: `sources`, `entity_types`, `taxonomy_ids`,
#'   `reference_entity_keys`, `entity_ids`.
#' @param lazy Return a dplyr table instead of a data frame.
#' @return A data frame with the entity table's columns.
#' @export
op_search <- function(con, query, limit = 20, ..., lazy = FALSE) {
  if (.is_api(con)) return(.api_search(con, query, limit, list(...)))
  filters <- .filters(con, "entity_search", c("query", "limit", "cursor_phase", "cursor_offset", "cursor_key"), list(...))
  filters$query <- query
  filters$limit <- as.integer(limit)
  .lazy_or_frame(con, .run_query(con, "entity_search", filters, output = "table"), lazy)
}

#' Relations as the explorer exports them
#'
#' One row per relation with its annotations, evidence and the product records its
#' evidence names; pass `limit` to cap the result and `after` (a `relation_key`)
#' to resume after a previous slice (`NULL` returns all matching relations). The
#' query `relations`.
#'
#' @param con A connection from [op_connect()].
#' @param entities Exact names, identifiers, entity keys or group keys such as
#'   `gene:entrez:7157`, at either endpoint, or `NULL`.
#' @param limit The most relations to return, or `NULL` for all matching relations.
#' @param after Resume strictly after this `relation_key`, or `NULL`.
#' @param ... The explorer's filters, such as `sources`, `predicates`,
#'   `taxonomy_ids`, `signs`, `reference_entity_keys`, `protein_entity_keys`,
#'   `isoform_identifiers`, `gene_mode`.
#' @param lazy Return a dplyr table instead of a data frame.
#' @return A data frame; annotations, evidence and product records are list columns.
#' @export
op_relations <- function(con, entities = NULL, limit = NULL, after = NULL, ..., lazy = FALSE) {
  if (!is.null(limit) && limit < 1) stop("limit must be at least 1", call. = FALSE)
  if (.is_api(con)) return(.api_relations(con, entities, limit, after, list(...)))
  filters <- .filters(con, "relations", c("entities", "max_relations", "after_relation_key"), list(...))
  if (!is.null(entities)) filters$entities <- as.list(entities)
  if (!is.null(after)) filters$after_relation_key <- as.character(after)
  filters$max_relations <- if (is.null(limit)) NULL else as.integer(limit)
  .lazy_or_frame(con, .run_query(con, "relations", filters, output = "table"), lazy)
}

#' Run one of the shared queries by name
#'
#' The queries the API answers with, from the same SQL files: `entity_search`,
#' `relations`, `entity_details`, `resolve_keys`, `relation`, `relation_evidence`,
#' `relation_evidence_batch` and the others in the package's `sql/queries`.
#'
#' @param con A connection from [op_connect()]: in API mode, the API runs the query.
#' @param name The query's name.
#' @param ... Its parameters by name.
#' @param output `"table"` for a data frame, `"json"` for the API's JSON text.
#' @return A data frame, or JSON text (`NULL` when the query has no answer).
#' @export
op_query <- function(con, name, ..., output = "table") {
  if (.is_api(con)) return(.api_query(con, name, list(...), output = output))
  .run_query(con, name, list(...), output = output)
}

#' One entity's details as the explorer shows them
#'
#' The entity by its exact key (as [op_search()] returns it), with its identifiers,
#' annotations, structural relationships, relation count and associations: the
#' record the API and the Python client return. The query `entity_details`.
#'
#' @param con A connection from [op_connect()].
#' @param entity_key An entity key.
#' @param simplify Simplify the record with jsonlite (data frames for lists of
#'   records); `FALSE` keeps nested lists, as JSON has them.
#' @return A list, or `NULL` when no installed resource has the entity.
#' @export
op_entity <- function(con, entity_key, simplify = TRUE) {
  if (.is_api(con)) return(.api_entity(con, entity_key, simplify))
  text <- .run_query(con, "entity_details", list(entity_key = as.character(entity_key)), output = "json")
  if (is.null(text) || is.na(text)) return(NULL)
  jsonlite::fromJSON(text, simplifyVector = simplify)
}
