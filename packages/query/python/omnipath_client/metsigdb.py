"""The contract of MetSigDB: what a request may ask and how it is read.

The API's ``/sets/metsigdb`` route and a client on a release database validate a request
with these rules and give the step files (``metsigdb_rows``, ``metsigdb_groups``,
``metsigdb_sets``) their parameters. The rules belong here, with the field registry; the
status codes belong to the route. The same holds for the exclusion metabolite table
(``/sets/exclusion-metabolites``, the step files ``exclusion_metabolites`` and
``exclusion_metabolites_report``).
"""

from __future__ import annotations

from collections.abc import Iterable
import re

# The v1 enums. A filter value is matched to its published spelling at the edge, which is
# what makes the match case-insensitive without lowering a column.
RESOURCES = ("KEGG", "Reactome", "WikiPathways", "MACdb", "ClassyFire")
SET_TYPES = ("disease", "pathway", "chemical_class")
SET_SUB_TYPES = (
    "cancer",
    "phenotype",
    "medical intervention",
    "gene abnormality",
    "genotype",
    "overview_map",
    "metabolic_map",
)
# The classes of the exclusion product. A class never changes meaning, so the list only grows.
EXCLUSION_CLASSES = (
    "ions",
    "atoms",
    "small_molecules",
    "xenobiotics",
    "cofactors",
    "cofactors_extended",
)

DEFAULT_LIMIT = 1000
MAX_LIMIT = 100_000

# The row contract of the subset this route reads (``subset_layout.ROW_CONTRACTS``).
ROW_CONTRACT = 2

# Everything a response row may carry, in the order of the row contract, under the names
# the filters use: `entity` for the metabolite, `set` for the set's source id.
ALL_FIELDS = (
    "entity",
    "metabolite_label",
    "metabolite_entity_type",
    "metabolite_structure_key",
    "inchikey",
    "smiles",
    "hmdb",
    "pubchem",
    "chebi",
    "kegg",
    "has_structure",
    "exclusion_classes",
    "resource",
    "set",
    "set_entity",
    "set_label",
    "set_type",
    "set_sub_type",
    "organism",
    "set_size",
    "set_context",
    "provenance_source",
    "provenance_record",
    "build_id",
)
DEFAULT_FIELDS = (
    "entity",
    "metabolite_label",
    "inchikey",
    "hmdb",
    "pubchem",
    "chebi",
    "kegg",
    "resource",
    "set",
    "set_label",
    "set_type",
    "set_sub_type",
    "set_size",
)
ALL_KEYWORD = "all"

# A grouped response writes the set side once per set and the member side once per member.
# `set_context` describes a member's way into the set (a ClassyFire class is reached
# directly or through a descendant), so it is a member field.
SET_FIELDS = (
    "resource",
    "set",
    "set_entity",
    "set_label",
    "set_type",
    "set_sub_type",
    "organism",
    "set_size",
)
MEMBER_FIELDS = tuple(field for field in ALL_FIELDS if field not in SET_FIELDS)


def canonical(allowed: tuple[str, ...], value: str) -> str | None:
    """The published spelling of a vocabulary value, whatever case it arrived in."""
    for published in allowed:
        if published.lower() == value.lower():
            return published
    return None


def canonical_values(values: Iterable[str], allowed: tuple[str, ...], name: str) -> list[str]:
    """Each value in its published spelling; ValueError names what is not published."""
    values = list(values)
    found = [canonical(allowed, value) for value in values]
    unknown = sorted({value for value, spelled in zip(values, found) if spelled is None})
    if unknown:
        raise ValueError(
            f"Unsupported {name}: {', '.join(unknown)}. Supported: {', '.join(allowed)}."
        )
    return list(dict.fromkeys(found))


def exclusion_classes(values: Iterable[str]) -> list[str]:
    """The classes an ``exclude_metabolites`` request names, in published spelling.

    ``none`` and an absent parameter exclude nothing; ``all`` is every class. Neither may be
    combined with another value: a request that says both has not said what it means.
    """
    valid = ("none", "all", *EXCLUSION_CLASSES)
    named = list(dict.fromkeys(value.strip().lower() for value in values if value.strip()))
    unknown = [value for value in named if value not in valid]
    if unknown:
        raise ValueError(
            f"Unsupported exclude_metabolites: {', '.join(sorted(set(unknown)))}. "
            f"Supported: {', '.join(valid)}."
        )
    if not named or named == ["none"]:
        return []
    if "none" in named or "all" in named:
        if named == ["all"]:
            return list(EXCLUSION_CLASSES)
        raise ValueError(
            "exclude_metabolites: none and all stand alone and cannot be combined with another value."
        )
    return named


def resolve_fields(requested: Iterable[str] | None) -> tuple[str, ...]:
    """The fields one response carries, in contract order.

    ``fields`` adds to the default rather than replacing it, so a request naming one extra
    field does not lose the twelve it did not mention. ``all`` is every field. An unknown
    name raises: ignoring it would answer a different question with a 200.
    """
    return _fields(requested, ALL_FIELDS, DEFAULT_FIELDS)


def _fields(
        requested: Iterable[str] | None,
        all_fields: tuple[str, ...],
        default_fields: tuple[str, ...],
) -> tuple[str, ...]:

    requested = tuple(requested or ())
    if not requested:
        return default_fields
    if ALL_KEYWORD in requested:
        return all_fields
    unknown = sorted({name for name in requested if name not in all_fields})
    if unknown:
        raise ValueError(
            f"Unsupported field: {', '.join(unknown)}. "
            f'Supported: {", ".join(all_fields)}, or "{ALL_KEYWORD}".'
        )
    wanted = set(default_fields) | set(requested)
    return tuple(field for field in all_fields if field in wanted)


# The shape that names each identifier a metabolite may be given by. A caller pastes the
# identifier they hold and the route works out the namespace: a type parameter would make
# the easy case harder and the hard case no easier. SMILES is absent on purpose: it has no
# distinguishing shape, so a rule for it would swallow every value the others declined.
_ENTITY_KEY = re.compile(r"^[0-9a-f]{64}$", re.I)
_INCHIKEY = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$", re.I)
_HMDB = re.compile(r"^HMDB(\d{5,11})$", re.I)
_CHEBI = re.compile(r"^CHEBI:(\d+)$", re.I)
_KEGG = re.compile(r"^C\d{5}$", re.I)
_INTEGER = re.compile(r"^\d+$")

IDENTIFIER_PARAMETERS = ("entity_keys", "inchikeys", "hmdb", "chebi", "kegg", "pubchem")


def entity_parameters(values: Iterable[str]) -> dict[str, list[str]]:
    """The step-file parameters that select the metabolites named by ``values``.

    A bare integer is two identifiers: ChEBI and PubChem numbers are both bare integers, and
    the value alone cannot decide between them. The union is the honest answer: guessing one
    namespace would drop the other's memberships from a result the caller believes complete.

    Raises ValueError for a value no rule claims, rather than answering with an empty page
    that reads as "no such metabolite".
    """
    found: dict[str, list[str]] = {name: [] for name in IDENTIFIER_PARAMETERS}
    for value in (v.strip() for v in values):
        if _ENTITY_KEY.match(value):
            found["entity_keys"].append(value.lower())
        elif _INCHIKEY.match(value):
            found["inchikeys"].append(value.upper())
        elif match := _HMDB.match(value):
            # Stored in the seven-digit form.
            found["hmdb"].append("HMDB" + match.group(1).lstrip("0").rjust(7, "0"))
        elif match := _CHEBI.match(value):
            found["chebi"].append(match.group(1))
        elif _KEGG.match(value):
            found["kegg"].append(value.upper())
        elif _INTEGER.match(value):
            found["chebi"].append(value)
            found["pubchem"].append(value)
        else:
            raise ValueError(
                f"Unrecognised entity identifier: {value}. Supported: an entity key, an "
                "InChIKey, or an HMDB, ChEBI, KEGG or PubChem identifier. SMILES is "
                "published but not searchable."
            )
    return {name: list(dict.fromkeys(items)) for name, items in found.items()}


# What a grouped response may carry in total. `limit` counts sets, and set sizes span four
# orders of magnitude, so a page of N sets has no bounded row count without this. Sets are
# added whole until the next would cross it; a set larger than the ceiling is returned
# complete and alone, so a published set always stays reachable.
ROW_CEILING = 50_000


def _page(limit: int, offset: int) -> None:

    if not 1 <= limit <= MAX_LIMIT:

        raise ValueError(f'limit must be between 1 and {MAX_LIMIT}.')

    if offset < 0:

        raise ValueError('offset must not be negative.')


def set_params(
        resource: Iterable[str] = (),
        set_type: Iterable[str] = (),
        set_sub_type: Iterable[str] = (),
        organism: int | None = None,
        sets: Iterable[str] = (),
) -> dict:
    """
    The set filters as step-file parameters, in published spelling.

    Raises:
        ValueError: A value the contract does not publish.
    """

    return {
        'resource': canonical_values(resource, RESOURCES, 'resource') or None,
        'set_type': canonical_values(set_type, SET_TYPES, 'set_type') or None,
        'set_sub_type': (
            canonical_values(set_sub_type, SET_SUB_TYPES, 'set_sub_type') or None
        ),
        'organism': organism,
        'sets': list(sets) or None,
    }


def sets_query(
        resource: Iterable[str] = (),
        set_type: Iterable[str] = (),
        set_sub_type: Iterable[str] = (),
        organism: int | None = None,
        sets: Iterable[str] = (),
        limit: int = DEFAULT_LIMIT,
        offset: int = 0,
        total: bool = False,
) -> tuple[str, dict]:
    """
    The step file and parameters that list the sets.

    Returns:
        The step file's name and its parameters.

    Raises:
        ValueError: A value the contract does not publish, or a page out of bounds.
    """

    _page(limit, offset)
    params = set_params(resource, set_type, set_sub_type, organism, sets)
    params |= {'limit': limit, 'offset': offset, 'total': total}

    return 'metsigdb_sets', params


def memberships_query(
        resource: Iterable[str] = (),
        set_type: Iterable[str] = (),
        set_sub_type: Iterable[str] = (),
        organism: int | None = None,
        sets: Iterable[str] = (),
        entity: Iterable[str] = (),
        metabolite_structure_key: Iterable[str] = (),
        exclude_metabolites: Iterable[str] = (),
        fields: Iterable[str] = (),
        group: bool = False,
        limit: int = DEFAULT_LIMIT,
        offset: int = 0,
        total: bool = False,
) -> tuple[str, dict, tuple[str, ...]]:
    """
    The step file and parameters that read memberships, as rows or grouped by set.

    Returns:
        The step file's name, its parameters and the other subset products it reads
        (the exclusion metabolites, when classes are excluded).

    Raises:
        ValueError: A value the contract does not publish, or a page out of bounds.
    """

    _page(limit, offset)
    entity = list(entity)
    params = set_params(resource, set_type, set_sub_type, organism, sets)
    shown = resolve_fields(fields)
    excluded = exclusion_classes(exclude_metabolites)
    identifiers = entity_parameters(entity)
    params |= {
        'entity_given': bool(entity),
        **{name: values or None for name, values in identifiers.items()},
        'structure_keys': list(metabolite_structure_key) or None,
        'exclude_classes': excluded or None,
        'limit': limit,
        'offset': offset,
        'total': total,
    }
    also = ('exclusion_metabolites',) if excluded else ()

    if group:

        params |= {
            # The resource is the group's own key, so a set does not repeat it.
            'set_fields': [
                f for f in shown
                if f in SET_FIELDS and f != 'resource'
            ],
            'member_fields': [f for f in shown if f in MEMBER_FIELDS],
            'row_ceiling': ROW_CEILING,
        }

        return 'metsigdb_groups', params, also

    params['fields'] = list(shown)

    return 'metsigdb_rows', params, also


# The exclusion metabolite table (``/sets/exclusion-metabolites`` and its report).

# The row contract of the exclusion subset (``subset_layout.ROW_CONTRACTS``).
EXCLUSION_ROW_CONTRACT = 1

# The vocabularies of the table's columns (the CHECK constraints of its definition).
ASSIGNMENT_SOURCES = (
    'metaproviz_seed',
    'project_seed',
    'override_add',
    'chebi_hierarchy',
    'chebi_role',
)
ORIGINS = ('curated', 'derived')
MATCH_KINDS = ('entity', 'structure_key')
REPORT_KINDS = (
    'seed_coverage',
    'class_size',
    'seed_not_derived',
    'derived_not_seeded',
    'shared_key',
    'no_key',
    'veto_applied',
    'uncommitted_inputs',
    'cofactor_reactions',
    'cofactor_cross_check',
)

# Everything a row may carry, in the order of the macro `op_exclusion_fields`.
EXCLUSION_ALL_FIELDS = (
    'entity',
    'metabolite_label',
    'metabolite_entity_type',
    'inchikey',
    'hmdb',
    'pubchem',
    'chebi',
    'kegg',
    'exclusion_class',
    'assignment_source',
    'origin',
    'match_kind',
    'seed_namespace',
    'seed_identifier',
    'evidence',
    'via_entity',
    'list_version',
    'build_id',
)
EXCLUSION_DEFAULT_FIELDS = (
    'entity',
    'metabolite_label',
    'inchikey',
    'hmdb',
    'pubchem',
    'chebi',
    'kegg',
    'exclusion_class',
    'assignment_source',
    'origin',
    'match_kind',
)


def exclusion_query(
        exclusion_class: Iterable[str] = (),
        assignment_source: Iterable[str] = (),
        origin: Iterable[str] = (),
        match_kind: Iterable[str] = (),
        entity: Iterable[str] = (),
        fields: Iterable[str] = (),
        limit: int = DEFAULT_LIMIT,
        offset: int = 0,
        total: bool = False,
) -> tuple[str, dict]:
    """
    The step file and parameters that read a page of the exclusion metabolite table.

    Returns:
        The step file's name and its parameters.

    Raises:
        ValueError: A value the contract does not publish, or a page out of bounds.
    """

    _page(limit, offset)
    entity = list(entity)
    params = {
        'classes': (
            canonical_values(exclusion_class, EXCLUSION_CLASSES, 'exclusion_class') or None
        ),
        'sources': (
            canonical_values(assignment_source, ASSIGNMENT_SOURCES, 'assignment_source') or
            None
        ),
        'origins': canonical_values(origin, ORIGINS, 'origin') or None,
        'match_kinds': canonical_values(match_kind, MATCH_KINDS, 'match_kind') or None,
        'fields': list(_fields(fields, EXCLUSION_ALL_FIELDS, EXCLUSION_DEFAULT_FIELDS)),
    }
    identifiers = entity_parameters(entity)
    params |= {
        'entity_given': bool(entity),
        **{name: values or None for name, values in identifiers.items()},
        'limit': limit,
        'offset': offset,
        'total': total,
    }

    return 'exclusion_metabolites', params


def exclusion_report_query(
        kind: Iterable[str] = (),
        exclusion_class: Iterable[str] = (),
        limit: int = DEFAULT_LIMIT,
        offset: int = 0,
        total: bool = False,
) -> tuple[str, dict]:
    """
    The step file and parameters that read a page of the exclusion build's report.

    Returns:
        The step file's name and its parameters.

    Raises:
        ValueError: A value the contract does not publish, or a page out of bounds.
    """

    _page(limit, offset)
    params = {
        'kinds': canonical_values(kind, REPORT_KINDS, 'kind') or None,
        'classes': (
            canonical_values(exclusion_class, EXCLUSION_CLASSES, 'exclusion_class') or None
        ),
        'limit': limit,
        'offset': offset,
        'total': total,
    }

    return 'exclusion_metabolites_report', params
