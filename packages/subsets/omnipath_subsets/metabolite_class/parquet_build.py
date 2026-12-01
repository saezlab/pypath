"""
Build the metabolite class tables as Parquet from a published release.

The product reads the pinned resources' Parquet through DuckDB. It resolves no identifier,
calls no service and downloads nothing, so the same release and the same rule file always
give the same rows.

The build runs in five steps: each source of the rule file claims molecules, each
exclusion takes claims away from molecules that are not metabolites, the claims collapse to
one class per molecule, the connectivity groups spread the best class to every member, and
the readable columns and the report are added.
"""

from __future__ import annotations

import logging
from pathlib import Path

import duckdb

from omnipath_core.subset_layout import BuildContext
from omnipath_subsets.duckdb_script import run_script
from omnipath_subsets.exclusion_metabolites.version import list_version
from omnipath_subsets.metabolite_class.rules import Exclusion, Rules, Source, read_rules
from omnipath_subsets.release_source import CHEMICAL_ENTITY_TYPES, open_release

_SQL_DIR = Path(__file__).with_name('duckdb_sql')

logger = logging.getLogger(__name__)

TABLE = 'metabolite_class'
REPORT_TABLE = 'metabolite_class_report'

_CLAIMS = {
    'resource': 'claim_resource',
    'chebi_role': 'claim_chebi_role',
    'network': 'claim_network',
}
_EVIDENCE = {
    'chembl_phase': 'evidence_chembl_phase',
    'chebi_role': 'evidence_chebi_role',
}

# The signals whose SQL reads `mc_role_carrier`, which the role walk fills first.
_ROLE_WALK = {'chebi_role'}


def _sql(name: str) -> str:
    """
    The text of the SQL file ``name``.
    """

    return (_SQL_DIR / f'{name}.sql').read_text(encoding = 'utf-8')


def _literals(values) -> str:
    """
    The values as a list of SQL string literals.
    """

    return ', '.join("'" + value.replace("'", "''") + "'" for value in values)


def _claim(con: duckdb.DuckDBPyConnection, source: Source) -> int:
    """
    Record the claims of one source.

    Args:
        con: The connection with the release views and the working tables.
        source: The source of the rule file.

    Returns:
        The number of molecules the source claims.
    """

    text = _sql(_CLAIMS[source.signal])

    if source.signal in _ROLE_WALK:

        _role_walk(con, source.chebi_role_root)

    if source.signal == 'network':

        text = text.replace('{resources}', _literals(source.resources))

    run_script(
        con,
        text,
        {
            'metabolite_class': source.metabolite_class,
            'priority': source.priority,
            'entity_types': list(CHEMICAL_ENTITY_TYPES),
            'resource': source.resource,
            'root': source.chebi_role_root,
            'predicates': list(source.predicates),
        },
    )
    claimed = con.execute(
        'SELECT count(DISTINCT entity_key) FROM mc_claim WHERE priority = ?',
        [source.priority],
    ).fetchone()[0]

    if claimed == 0:

        logger.warning(
            'metabolite_class: source of priority %s claims nothing',
            source.priority,
        )

    return claimed


def _role_walk(con: duckdb.DuckDBPyConnection, root: str) -> None:
    """
    Fill ``mc_role_carrier`` with the chemicals that ChEBI gives ``root`` or a role below.
    """

    run_script(
        con,
        _sql('chebi_role_carriers'),
        {'root': root, 'entity_types': list(CHEMICAL_ENTITY_TYPES)},
    )


def _exclude(con: duckdb.DuckDBPyConnection, exclusion: Exclusion) -> dict[str, int]:
    """
    Take away the claims that one exclusion removes.

    Args:
        con: The connection with the release views, the claims and the structure keys.
        exclusion: The exclusion of the rule file.

    Returns:
        The number of molecules that lost a claim, for each class of ``from``.
    """

    if exclusion.signal in _ROLE_WALK:

        _role_walk(con, exclusion.chebi_role_root)

    run_script(
        con,
        _sql(_EVIDENCE[exclusion.signal]),
        {
            'entity_types': list(CHEMICAL_ENTITY_TYPES),
            'min_phase': exclusion.chembl_min_phase,
        },
    )

    if not con.execute('SELECT count(*) FROM mc_evidence').fetchone()[0]:

        # A ChEBI build without the role branch gives no evidence, and the exclusion
        # then silently removes nothing.
        logger.warning(
            'metabolite_class: exclusion %s finds no evidence (%s)',
            exclusion.rule,
            exclusion.chebi_role_root or f'phase {exclusion.chembl_min_phase}',
        )
    run_script(
        con,
        _sql('exclude'),
        {
            'rule': exclusion.rule,
            'from': list(exclusion.from_classes),
            'unless': list(exclusion.unless_classes),
        },
    )
    removed = dict(
        con.execute(
            'SELECT metabolite_class, count(DISTINCT entity_key) FROM mc_excluded '
            'WHERE rule = ? GROUP BY 1',
            [exclusion.rule],
        ).fetchall()
    )

    return {name: removed.get(name, 0) for name in exclusion.from_classes}


def build_tables(con: duckdb.DuckDBPyConnection, *, build_id: str, rules: Rules) -> dict:
    """
    Fill ``metabolite_class`` and its report in ``con``.

    Args:
        con: A connection with the release views.
        build_id: The digest of the release manifest, stamped on every row.
        rules: The rule file.

    Returns:
        The counts of the build, for the subset manifest.
    """

    run_script(con, _sql('tables'))
    con.executemany(
        'INSERT INTO mc_class VALUES (?, ?)',
        [(c.name, c.precedence) for c in rules.classes],
    )
    targets = [
        (x.rule, x.signal, x.chembl_min_phase, x.chebi_role_root, name)
        for x in rules.exclusions
        for name in x.from_classes
    ]

    if targets:

        con.executemany('INSERT INTO mc_exclusion VALUES (?, ?, ?, ?, ?)', targets)

    claims = {source.priority: _claim(con, source) for source in rules.sources}

    run_script(con, _sql('group'), {'entity_types': list(CHEMICAL_ENTITY_TYPES)})
    excluded = {x.rule: _exclude(con, x) for x in rules.exclusions}

    run_script(con, _sql('assign'))
    run_script(con, _sql('publish'), {'build_id': build_id})
    run_script(
        con,
        _sql('report'),
        {'build_id': build_id, 'classes': list(rules.claimable)},
    )

    sizes = dict(
        con.execute(f'SELECT metabolite_class, count(*) FROM {TABLE} GROUP BY 1').fetchall()
    )
    variants = con.execute(
        f"SELECT count(*) FROM {TABLE} WHERE match_kind = 'structure_key'"
    ).fetchone()[0]

    return {
        'build_id': build_id,
        'rows': sum(sizes.values()),
        'classes': {name: sizes.get(name, 0) for name in rules.claimable},
        'structure_key_rows': variants,
        'sources': [
            {
                'priority': s.priority,
                'class': s.metabolite_class,
                'signal': s.signal,
                'claimed': claims[s.priority],
            }
            for s in rules.sources
        ],
        'exclusions': [
            {
                'rule': x.rule,
                'signal': x.signal,
                'threshold': x.chembl_min_phase,
                'root': x.chebi_role_root,
                'from': list(x.from_classes),
                'unless': list(x.unless_classes),
                'removed': excluded[x.rule],
            }
            for x in rules.exclusions
        ],
    }


def write_metabolite_class(
    directory: Path,
    context: BuildContext,
    *,
    seed_directory = None,
    rules_path: Path | str | None = None,
) -> dict:
    """
    Write both tables of the product for ``context.release`` into ``directory``.

    Args:
        directory: The working directory of the product build.
        context: The release the product is built from.
        seed_directory: The exclusion product's seed files; not read here.
        rules_path: The rule file; the packaged one by default.

    Returns:
        The counts of the build and the version of the rule file.
    """

    rules = read_rules(rules_path)
    version = list_version([rules.path])
    con = open_release(context.data_root, context.release)

    try:

        stats = build_tables(con, build_id = context.release_manifest_sha256, rules = rules)

        for table, order in (
            (TABLE, 'entity_key'),
            (REPORT_TABLE, 'kind, metabolite_class NULLS FIRST, detail'),
        ):

            target = str(directory / f'{table}.parquet').replace("'", "''")
            con.execute(
                f"COPY (SELECT * FROM {table} ORDER BY {order}) TO '{target}' "
                '(FORMAT parquet, COMPRESSION zstd)'
            )

    finally:

        con.close()

    stats['rules_version'] = version.value
    stats['uncommitted_rules'] = version.uncommitted
    logger.info('metabolite_class: %s', stats)

    return stats
