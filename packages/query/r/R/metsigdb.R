# MetSigDB: the metabolite memberships of resource-native sets (KEGG, Reactome, WikiPathways,
# MACdb, ClassyFire), and the exclusion metabolite table. Both subsets are built from a whole
# release: the API answers them, and so does a release database opened with
# op_connect(database = ...), through the same step files and the same rules (the Python
# client's omnipath_client.local.metsigdb).

.metsigdb_set_filters <- c(
  "resource", "set_type", "set_sub_type", "organism", "set", "limit", "offset", "total"
)
.metsigdb_filters <- c(
  .metsigdb_set_filters, "entity", "metabolite_structure_key", "exclude_metabolites",
  "fields", "group"
)

.exclusion_filters <- c(
  "exclusion_class", "assignment_source", "origin", "match_kind", "entity", "fields",
  "limit", "offset", "total"
)
.exclusion_report_filters <- c("kind", "exclusion_class", "limit", "offset", "total")

# The filters as the API's query parameters: a list is one comma-separated value, a
# logical `true` or `false`. The API validates the names and the values.
.metsigdb_query <- function(filters, available) {
  unknown <- setdiff(names(filters), available)
  if (length(unknown) || (length(filters) && is.null(names(filters)))) {
    stop(sprintf("Unknown filters: %s; available: %s",
      .format_names(sort(unknown)), .format_names(sort(available))), call. = FALSE)
  }
  query <- list()
  for (name in names(filters)) {
    value <- filters[[name]]
    if (is.null(value)) next
    query[[name]] <- if (is.logical(value)) {
      tolower(as.character(value))
    } else {
      paste(as.character(unlist(value)), collapse = ",")
    }
  }
  query
}

.metsigdb_get <- function(con, path, available, filters, simplify) {
  if (!.is_api(con)) {
    return(.metsigdb_local(con, path, available, filters, simplify))
  }
  response <- .api_request(con, "GET", path, query = .metsigdb_query(filters, available))
  jsonlite::fromJSON(httr2::resp_body_string(response), simplifyVector = simplify)
}

#' Metabolite memberships of sets (MetSigDB)
#'
#' One page of metabolites in sets of KEGG, Reactome, WikiPathways, MACdb and ClassyFire,
#' from the hosted API (`/sets/metsigdb`); the API checks the filters and refuses a name
#' or value it does not publish.
#'
#' @param con An API handle, or a connection to a release database
#'   (`op_connect(database = ...)`), from [op_connect()].
#' @param ... Filters: `resource`, `set_type`, `set_sub_type`, `organism`, `set` (the
#'   set's id), `entity` (an entity key, InChIKey, or HMDB, ChEBI, KEGG or PubChem
#'   identifier), `metabolite_structure_key`, `exclude_metabolites` (`"all"` or classes
#'   such as `"cofactors"`), `fields`, `group`, `limit`, `offset` and `total`. A value may
#'   be a vector.
#' @param simplify `TRUE` returns data frames for lists of records; `FALSE` keeps nested
#'   lists, as JSON has them.
#' @return A list: `count`, `has_more`, `total` and `rows` (or, with `group = TRUE`,
#'   `groups` of sets with their members, counted in sets).
#' @export
op_metsigdb <- function(con, ..., simplify = TRUE) {
  .metsigdb_get(con, "/sets/metsigdb", .metsigdb_filters, list(...), simplify)
}

#' The sets of MetSigDB
#'
#' The sets without their members: resource, id, label, type, sub-type, organism and size.
#'
#' @inheritParams op_metsigdb
#' @param ... Filters: `resource`, `set_type`, `set_sub_type`, `organism`, `set`,
#'   `limit`, `offset` and `total`.
#' @return A list: `count`, `has_more`, `total` and `sets`.
#' @export
op_metsigdb_sets <- function(con, ..., simplify = TRUE) {
  .metsigdb_get(con, "/sets/metsigdb/sets", .metsigdb_set_filters, list(...), simplify)
}

#' The exclusion metabolite table
#'
#' The metabolites that mass spectrometry does not measure, each in a class (`ions`,
#' `atoms`, `small_molecules`, `xenobiotics`, `cofactors`, `cofactors_extended`) with the
#' assignment that put it there, from the hosted API (`/sets/exclusion-metabolites`) or a
#' release database (`op_connect(database = ...)`). It is the table behind
#' `exclude_metabolites` of [op_metsigdb()]. A metabolite in one class through two sources
#' has two rows, and `total` counts rows.
#'
#' @inheritParams op_metsigdb
#' @param ... Filters: `exclusion_class`, `assignment_source`, `origin` (`"curated"` or
#'   `"derived"`), `match_kind` (`"entity"` or `"structure_key"`), `entity` (an entity key,
#'   InChIKey, or HMDB, ChEBI, KEGG or PubChem identifier), `fields` (`"all"` for every
#'   one), `limit`, `offset` and `total`. A value may be a vector.
#' @return A list: `count`, `has_more`, `total` and `rows`.
#' @export
op_exclusion_metabolites <- function(con, ..., simplify = TRUE) {
  .metsigdb_get(con, "/sets/exclusion-metabolites", .exclusion_filters, list(...), simplify)
}

#' What the exclusion build measured
#'
#' One finding per row: the size of each class and where its members came from, how many
#' seeds resolved, and where the curated and derived lists disagree. `detail` is JSON. From
#' the hosted API (`/sets/exclusion-metabolites/report`) or a release database.
#'
#' @inheritParams op_metsigdb
#' @param ... Filters: `kind`, `exclusion_class`, `limit`, `offset` and `total`.
#' @return A list: `count`, `has_more`, `total` and `rows`.
#' @export
op_exclusion_metabolite_report <- function(con, ..., simplify = TRUE) {
  .metsigdb_get(
    con, "/sets/exclusion-metabolites/report", .exclusion_report_filters, list(...), simplify
  )
}

# MetSigDB on a release database ---------------------------------------------------

# The contract of /sets/metsigdb and /sets/exclusion-metabolites (omnipath_client.local.metsigdb in
# Python): the published vocabularies, fields and page bounds.
.ms <- list(
  resources = c("KEGG", "Reactome", "WikiPathways", "MACdb", "ClassyFire"),
  set_types = c("disease", "pathway", "chemical_class"),
  set_sub_types = c("cancer", "phenotype", "medical intervention", "gene abnormality",
    "genotype", "overview_map", "metabolic_map"),
  exclusion_classes = c("ions", "atoms", "small_molecules", "xenobiotics", "cofactors",
    "cofactors_extended"),
  default_limit = 1000L,
  max_limit = 100000L,
  row_contract = 2L,
  row_ceiling = 50000L,
  all_fields = c("entity", "metabolite_label", "metabolite_entity_type",
    "metabolite_structure_key", "inchikey", "smiles", "hmdb", "pubchem", "chebi", "kegg",
    "has_structure", "exclusion_classes", "resource", "set", "set_entity", "set_label",
    "set_type", "set_sub_type", "organism", "set_size", "set_context", "provenance_source",
    "provenance_record", "build_id"),
  default_fields = c("entity", "metabolite_label", "inchikey", "hmdb", "pubchem", "chebi",
    "kegg", "resource", "set", "set_label", "set_type", "set_sub_type", "set_size"),
  set_fields = c("resource", "set", "set_entity", "set_label", "set_type", "set_sub_type",
    "organism", "set_size"),
  exclusion_row_contract = 1L,
  assignment_sources = c("metaproviz_seed", "project_seed", "override_add",
    "chebi_hierarchy", "chebi_role"),
  origins = c("curated", "derived"),
  match_kinds = c("entity", "structure_key"),
  report_kinds = c("seed_coverage", "class_size", "seed_not_derived", "derived_not_seeded",
    "shared_key", "no_key", "veto_applied", "uncommitted_inputs", "cofactor_reactions",
    "cofactor_cross_check"),
  exclusion_all_fields = c("entity", "metabolite_label", "metabolite_entity_type",
    "inchikey", "hmdb", "pubchem", "chebi", "kegg", "exclusion_class", "assignment_source",
    "origin", "match_kind", "seed_namespace", "seed_identifier", "evidence", "via_entity",
    "list_version", "build_id"),
  exclusion_default_fields = c("entity", "metabolite_label", "inchikey", "hmdb", "pubchem",
    "chebi", "kegg", "exclusion_class", "assignment_source", "origin", "match_kind")
)

# A filter value as strings: one value, comma-separated values or a vector.
.ms_listed <- function(value) {
  if (is.null(value)) return(character())
  parts <- trimws(unlist(strsplit(as.character(unlist(value)), ",", fixed = TRUE)))
  parts[nzchar(parts)]
}

.ms_canonical <- function(values, allowed, name) {
  found <- allowed[match(tolower(values), tolower(allowed))]
  unknown <- sort(unique(values[is.na(found)]))
  if (length(unknown)) {
    stop(sprintf("Unsupported %s: %s. Supported: %s.", name, paste(unknown, collapse = ", "),
      paste(allowed, collapse = ", ")), call. = FALSE)
  }
  unique(found)
}

.ms_exclusion_classes <- function(values) {
  valid <- c("none", "all", .ms$exclusion_classes)
  named <- unique(tolower(values))
  unknown <- setdiff(named, valid)
  if (length(unknown)) {
    stop(sprintf("Unsupported exclude_metabolites: %s. Supported: %s.",
      paste(sort(unknown), collapse = ", "), paste(valid, collapse = ", ")), call. = FALSE)
  }
  if (!length(named) || identical(named, "none")) return(character())
  if (any(named %in% c("none", "all"))) {
    if (identical(named, "all")) return(.ms$exclusion_classes)
    stop("exclude_metabolites: none and all stand alone and cannot be combined with another value.",
      call. = FALSE)
  }
  named
}

.ms_fields <- function(requested, all_fields = .ms$all_fields,
                       default_fields = .ms$default_fields) {
  if (!length(requested)) return(default_fields)
  if ("all" %in% requested) return(all_fields)
  unknown <- sort(unique(setdiff(requested, all_fields)))
  if (length(unknown)) {
    stop(sprintf("Unsupported field: %s. Supported: %s, or \"all\".",
      paste(unknown, collapse = ", "), paste(all_fields, collapse = ", ")), call. = FALSE)
  }
  all_fields[all_fields %in% union(default_fields, requested)]
}

# The step-file parameters that select the metabolites named by an entity filter: an entity
# key, InChIKey, or HMDB, ChEBI, KEGG or PubChem identifier (a bare integer is both ChEBI
# and PubChem).
.ms_entity_parameters <- function(values) {
  found <- list(entity_keys = character(), inchikeys = character(), hmdb = character(),
    chebi = character(), kegg = character(), pubchem = character())
  for (value in values) {
    if (grepl("^[0-9a-f]{64}$", value, ignore.case = TRUE)) {
      found$entity_keys <- c(found$entity_keys, tolower(value))
    } else if (grepl("^[A-Z]{14}-[A-Z]{10}-[A-Z]$", value, ignore.case = TRUE)) {
      found$inchikeys <- c(found$inchikeys, toupper(value))
    } else if (grepl("^HMDB[0-9]{5,11}$", value, ignore.case = TRUE)) {
      digits <- sub("^0+", "", substring(value, 5))
      found$hmdb <- c(found$hmdb, paste0("HMDB", formatC(digits, width = 7, flag = "0")))
    } else if (grepl("^CHEBI:[0-9]+$", value, ignore.case = TRUE)) {
      found$chebi <- c(found$chebi, sub("^[^:]*:", "", value))
    } else if (grepl("^C[0-9]{5}$", value, ignore.case = TRUE)) {
      found$kegg <- c(found$kegg, toupper(value))
    } else if (grepl("^[0-9]+$", value)) {
      found$chebi <- c(found$chebi, value)
      found$pubchem <- c(found$pubchem, value)
    } else {
      stop("Unrecognised entity identifier: ", value, ". Supported: an entity key, an ",
        "InChIKey, or an HMDB, ChEBI, KEGG or PubChem identifier. SMILES is published ",
        "but not searchable.", call. = FALSE)
    }
  }
  lapply(found, unique)
}

# NULL for an empty filter: the step files read an unset list as "no filter".
.ms_or_null <- function(x) if (length(x)) as.list(x) else NULL

.ms_page <- function(filters) {
  limit <- as.integer(filters[["limit"]] %||% .ms$default_limit)
  offset <- as.integer(filters[["offset"]] %||% 0L)
  if (is.na(limit) || limit < 1 || limit > .ms$max_limit) {
    stop("limit must be between 1 and ", .ms$max_limit, ".", call. = FALSE)
  }
  if (is.na(offset) || offset < 0) stop("offset must not be negative.", call. = FALSE)
  list(limit = limit, offset = offset, total = isTRUE(filters[["total"]]))
}

.ms_set_params <- function(filters) {
  list(
    resource = .ms_or_null(.ms_canonical(.ms_listed(filters[["resource"]]), .ms$resources, "resource")),
    set_type = .ms_or_null(.ms_canonical(.ms_listed(filters[["set_type"]]), .ms$set_types, "set_type")),
    set_sub_type = .ms_or_null(.ms_canonical(.ms_listed(filters[["set_sub_type"]]), .ms$set_sub_types, "set_sub_type")),
    organism = if (is.null(filters[["organism"]])) NULL else as.integer(filters[["organism"]]),
    sets = .ms_or_null(.ms_listed(filters[["set"]]))
  )
}

# The step file, its parameters and the other subset products it reads, as the API's route
# gives them.
# Filters are read with [[ ]]: `$` matches a prefix, and would read set_type as set.
.ms_query <- function(path, filters) {
  page <- .ms_page(filters)
  if (startsWith(path, "/sets/exclusion-metabolites")) {
    return(.ms_exclusion_query(path, filters, page))
  }
  params <- .ms_set_params(filters)
  if (identical(path, "/sets/metsigdb/sets")) {
    return(list(name = "metsigdb_sets", params = c(params, page), also = character()))
  }
  entity <- .ms_listed(filters[["entity"]])
  shown <- .ms_fields(.ms_listed(filters[["fields"]]))
  excluded <- .ms_exclusion_classes(.ms_listed(filters[["exclude_metabolites"]]))
  params <- c(params, list(entity_given = length(entity) > 0),
    lapply(.ms_entity_parameters(entity), .ms_or_null),
    list(structure_keys = .ms_or_null(.ms_listed(filters[["metabolite_structure_key"]])),
      exclude_classes = .ms_or_null(excluded)),
    page)
  also <- if (length(excluded)) "exclusion_metabolites" else character()
  if (isTRUE(filters[["group"]])) {
    member_fields <- setdiff(.ms$all_fields, .ms$set_fields)
    params$set_fields <- as.list(shown[shown %in% .ms$set_fields & shown != "resource"])
    params$member_fields <- as.list(shown[shown %in% member_fields])
    params$row_ceiling <- .ms$row_ceiling
    return(list(name = "metsigdb_groups", params = params, also = also))
  }
  params$fields <- as.list(shown)
  list(name = "metsigdb_rows", params = params, also = also)
}

# The exclusion table and its report, as /sets/exclusion-metabolites gives them.
# Values are checked in the order of the Python contract, so both name the same error.
.ms_exclusion_query <- function(path, filters, page) {
  classes <- function() {
    .ms_or_null(.ms_canonical(.ms_listed(filters[["exclusion_class"]]),
      .ms$exclusion_classes, "exclusion_class"))
  }
  if (identical(path, "/sets/exclusion-metabolites/report")) {
    params <- list(
      kinds = .ms_or_null(.ms_canonical(.ms_listed(filters[["kind"]]), .ms$report_kinds, "kind")),
      classes = classes()
    )
    return(list(name = "exclusion_metabolites_report", params = c(params, page),
      also = character()))
  }
  params <- list(
    classes = classes(),
    sources = .ms_or_null(.ms_canonical(.ms_listed(filters[["assignment_source"]]),
      .ms$assignment_sources, "assignment_source")),
    origins = .ms_or_null(.ms_canonical(.ms_listed(filters[["origin"]]), .ms$origins, "origin")),
    match_kinds = .ms_or_null(.ms_canonical(.ms_listed(filters[["match_kind"]]),
      .ms$match_kinds, "match_kind")),
    fields = as.list(.ms_fields(.ms_listed(filters[["fields"]]), .ms$exclusion_all_fields,
      .ms$exclusion_default_fields))
  )
  entity <- .ms_listed(filters[["entity"]])
  params <- c(params, list(entity_given = length(entity) > 0),
    lapply(.ms_entity_parameters(entity), .ms_or_null), page)
  list(name = "exclusion_metabolites", params = params, also = character())
}

.metsigdb_local <- function(con, path, available, filters, simplify) {
  unknown <- setdiff(names(filters), available)
  if (length(unknown) || (length(filters) && is.null(names(filters)))) {
    stop(sprintf("Unknown filters: %s; available: %s",
      .format_names(sort(unknown)), .format_names(sort(available))), call. = FALSE)
  }
  query <- .ms_query(path, filters)
  exclusion <- startsWith(path, "/sets/exclusion-metabolites")
  product <- if (exclusion) "exclusion_metabolites" else "metsigdb"
  row_contract <- if (exclusion) .ms$exclusion_row_contract else .ms$row_contract
  status <- if (DBI::dbExistsTable(con, "subset_info")) {
    DBI::dbGetQuery(con, "SELECT product, row_contract FROM subset_info")
  } else {
    data.frame(product = character(), row_contract = integer())
  }
  for (needed in c(product, query$also)) {
    if (!(needed %in% status$product)) {
      .fail("No ", needed, " subset here: it is part of a release database ",
        "(op_connect(database = ...)), not of an op_init() installation, or answered by the ",
        "API (op_connect(mode = \"api\"))")
    }
  }
  found <- status$row_contract[status$product == product]
  if (!identical(as.integer(found), row_contract)) {
    .fail("The ", product, " subset here has row contract ", found, "; this client reads ",
      row_contract)
  }
  params <- Filter(Negate(is.null), query$params)
  text <- .run_query(con, query$name, params, output = "json")
  if (is.null(text) || is.na(text)) return(NULL)
  jsonlite::fromJSON(text, simplifyVector = simplify)
}
