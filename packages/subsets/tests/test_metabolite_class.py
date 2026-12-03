"""
The metabolite class product over a small published release (``metabolite_class_fixture``).

One test per rule of the plan. The rule file of most tests enables all three signals and
the exclusion by ChEMBL clinical phase: the cascade code is the same in both stages, so
signals 2 and 3 are tested before they ship.
"""

import json
import os
from pathlib import Path

import duckdb
import pytest

from omnipath_core import subset_layout as layout
from omnipath_subsets.checks import check_metabolite_class, check_release
from omnipath_subsets.metabolite_class import RuleError, read_rules, write_metabolite_class
from omnipath_subsets.parquet_products import build_release_subsets
from metabolite_class_fixture import (
    ALL_SIGNALS,
    CORTISOL_17S_KEY,
    STEP_TWO,
    CORTISOL_KEY,
    write_release,
    write_rules,
)

GOLDEN = Path(__file__).parent / 'golden' / 'metabolite_class.json'


def build(tmp_path, rules_text = None):
    """
    Build the product over the fixture release; returns its directory and manifest.
    """

    root = tmp_path / 'data'
    version = write_release(root)
    rules = write_rules(tmp_path, rules_text) if rules_text else write_rules(tmp_path)
    manifest = layout.build_product(
        root,
        version,
        'metabolite_class',
        lambda directory, context: write_metabolite_class(
            directory,
            context,
            rules_path = rules,
        ),
    )

    return layout.subset_directory(root, version, 'metabolite_class'), manifest


def rows(directory, table = 'metabolite_class'):
    """
    The rows of one table of the product, as dicts.
    """

    con = duckdb.connect()
    cursor = con.execute(f"SELECT * FROM read_parquet('{directory / (table + '.parquet')}')")
    names = [d[0] for d in cursor.description]

    return [dict(zip(names, row)) for row in cursor.fetchall()]


def by_entity(directory):
    """
    The rows of ``metabolite_class`` by entity key.
    """

    return {row['entity_key']: row for row in rows(directory)}


@pytest.fixture
def built(tmp_path):

    return build(tmp_path)


@pytest.fixture
def table(built):

    return by_entity(built[0])


# The cascade.


def test_each_signal_sets_its_class_and_an_unclaimed_compound_has_no_row(table):

    assert table['cortisol']['metabolite_class'] == 'hmdb'
    assert table['menthol']['metabolite_class'] == 'chebi_role'
    assert table['pyruvate']['metabolite_class'] == 'metabolic_network'
    assert 'screening_compound' not in table
    assert {
        'receptor',
        'rhea_reaction',
        'metatlas_reaction',
        'hmdb_disease',
    }.isdisjoint(table)


def test_the_first_signal_wins_and_every_asserting_resource_is_named(table):

    cortisol = table['cortisol']

    assert (cortisol['metabolite_class'], cortisol['match_kind']) == ('hmdb', 'entity')
    assert cortisol['supported_by'] == ['chebi', 'hmdb']


def test_a_cross_reference_to_hmdb_from_another_resource_does_not_make_an_hmdb_molecule(table):

    assert 'xref_compound' not in table


def test_the_role_terms_themselves_are_not_carriers(table):

    assert 'role_metabolite' not in table
    assert 'role_human_metabolite' not in table


# Connectivity groups.


def test_a_stereoisomer_takes_the_class_of_its_group_through_the_member_that_gives_it(table):

    variant = table['cortisol_17s']

    assert variant['metabolite_class'] == 'hmdb'
    assert variant['match_kind'] == 'structure_key'
    assert variant['via_entity_key'] == 'cortisol'
    assert variant['supported_by'] == []


def test_a_molecule_its_group_moves_to_a_better_class_keeps_its_own_resources(table):

    ion = table['lactate_ion']

    assert (ion['metabolite_class'], ion['match_kind']) == ('hmdb', 'structure_key')
    assert ion['via_entity_key'] == 'lactate'
    assert ion['supported_by'] == ['rhea']


def test_an_entity_row_names_no_member(table):

    assert all(
        (row['via_entity_key'] is None) == (row['match_kind'] == 'entity')
        for row in table.values()
    )


def test_a_fallback_and_a_lipid_keep_their_own_class_without_an_inchikey(table):

    fallback, lipid = table['fallback'], table['lipid']

    assert (fallback['metabolite_class'], fallback['match_kind']) == (
        'metabolic_network',
        'entity',
    )
    assert (lipid['metabolite_class'], lipid['match_kind']) == ('hmdb', 'entity')
    assert fallback['inchikey'] is None
    assert lipid['inchikey'] is None


def test_no_entity_is_merged_with_another(table):

    assert len({row['entity_key'] for row in table.values()}) == len(table) == 15


# The exclusion by ChEMBL clinical phase.


def test_a_drug_that_only_hmdb_claims_has_no_row(table):

    assert 'sunitinib' not in table


def test_a_drug_that_chebi_calls_a_metabolite_keeps_its_class(table):

    assert (table['cortisol']['metabolite_class'], table['cortisol']['match_kind']) == (
        'hmdb',
        'entity',
    )


def test_a_drug_through_its_group_has_no_row_and_neither_has_its_group(table):

    # The citrate in ChEMBL carries the phase; the HMDB molecule loses its claim.
    assert {'tamoxifen', 'tamoxifen_citrate'}.isdisjoint(table)


def test_a_drug_whose_group_chebi_calls_a_metabolite_keeps_its_class(table):

    estradiol, ion = table['estradiol'], table['estradiol_ion']

    assert (estradiol['metabolite_class'], estradiol['match_kind']) == ('hmdb', 'entity')
    assert (ion['metabolite_class'], ion['via_entity_key']) == ('hmdb', 'estradiol')
    assert ion['supported_by'] == ['chebi']


def test_a_reaction_does_not_protect_a_drug(table):

    assert 'methotrexate' not in table


def test_an_early_or_unknown_clinical_phase_is_not_evidence(table):

    assert table['early_phase']['metabolite_class'] == 'hmdb'
    assert table['unknown_phase']['metabolite_class'] == 'hmdb'
    assert table['text_phase']['metabolite_class'] == 'hmdb'


def test_a_phase_equal_to_the_threshold_is_evidence(table):

    assert 'phase_one' not in table


def test_without_an_exclusion_the_drugs_keep_their_classes(tmp_path):

    directory, _ = build(tmp_path, ALL_SIGNALS.split('exclude:')[0])
    table = by_entity(directory)

    assert table['sunitinib']['metabolite_class'] == 'hmdb'
    assert table['tamoxifen']['metabolite_class'] == 'hmdb'
    assert table['tamoxifen_citrate']['via_entity_key'] == 'tamoxifen'
    assert table['methotrexate']['metabolite_class'] == 'metabolic_network'


def test_an_exclusion_leaves_the_claims_of_a_class_it_does_not_name(tmp_path):

    directory, _ = build(
        tmp_path,
        ALL_SIGNALS.replace('from: [hmdb, metabolic_network]', 'from: [hmdb]'),
    )
    table = by_entity(directory)

    assert 'sunitinib' not in table
    assert table['methotrexate']['metabolite_class'] == 'metabolic_network'


def test_exclusions_run_in_the_order_of_the_file_and_each_reports_its_own_rows(tmp_path):

    two = ALL_SIGNALS.replace(
        'exclude:\n',
        'exclude:\n  - {chembl_min_phase: 4, from: [hmdb], unless: [chebi_role]}\n',
    )
    directory, _ = build(tmp_path, two)
    excluded = {
        (json.loads(row['detail'])['rule'], row['metabolite_class']): row['n']
        for row in rows(directory, 'metabolite_class_report')
        if row['kind'] == 'excluded'
    }

    # Phase 4 goes first; the second exclusion takes what is left at phase 1 to 3, and the
    # reaction's claim of methotrexate, which the first leaves.
    assert excluded == {
        (1, 'hmdb'): 1,
        (2, 'hmdb'): 2,
        (2, 'metabolic_network'): 1,
    }


def test_a_molecule_without_claims_is_a_variant_of_a_class_that_the_exclusion_leaves(
    tmp_path,
):

    # Nothing protects estradiol, so it loses its HMDB claim. ChEBI's claim of its ion is
    # neither removed nor protecting, and the group takes its class.
    directory, _ = build(tmp_path, ALL_SIGNALS.replace('unless: [chebi_role]', 'unless: []'))
    estradiol = by_entity(directory)['estradiol']

    assert (estradiol['metabolite_class'], estradiol['match_kind']) == (
        'chebi_role',
        'structure_key',
    )
    assert estradiol['supported_by'] == []


# The exclusion by ChEBI application role (step 2).


@pytest.fixture
def step_two(tmp_path):

    return build(tmp_path, STEP_TWO)


def test_without_step_two_a_pesticide_that_hmdb_lists_keeps_its_class(table):

    assert table['atrazine']['metabolite_class'] == 'hmdb'


def test_a_molecule_with_a_role_two_levels_below_application_has_no_row(step_two):

    assert 'atrazine' not in by_entity(step_two[0])


def test_a_molecule_with_an_application_and_a_metabolite_role_keeps_its_class(step_two):

    caffeine = by_entity(step_two[0])['caffeine']

    assert (caffeine['metabolite_class'], caffeine['supported_by']) == (
        'hmdb',
        ['chebi', 'hmdb'],
    )


def test_the_role_terms_of_application_get_no_row(step_two):

    assert {'role_application', 'role_pesticide', 'role_herbicide'}.isdisjoint(
        by_entity(step_two[0]),
    )


def test_step_two_reports_its_own_rows_with_the_root(step_two):

    directory, manifest = step_two
    excluded = [
        (json.loads(row['detail']), row['metabolite_class'], row['n'])
        for row in rows(directory, 'metabolite_class_report')
        if row['kind'] == 'excluded'
    ]
    second = {name: (detail, n) for detail, name, n in excluded if detail['rule'] == 2}

    assert {name: n for name, (_, n) in second.items()} == {
        'hmdb': 1,
        'metabolic_network': 0,
    }
    assert second['hmdb'][0]['signal'] == 'chebi_role'
    assert second['hmdb'][0]['root'] == 'CHEBI:33232'
    assert second['hmdb'][0]['molecules'] == [{'key': 'atrazine', 'label': 'Atrazine'}]
    assert manifest['stats']['exclusions'][1]['removed'] == {
        'hmdb': 1,
        'metabolic_network': 0,
    }


# The readable columns.


def test_the_label_is_the_hmdb_name_then_the_chebi_name_then_the_release_label(table):

    assert table['cortisol']['label'] == 'Cortisol'
    assert table['menthol']['label'] == 'menthol'
    assert table['cortisol_17s']['label'] == 'Cortisol (17S)'


def test_the_inchikey_is_the_entity_identifier_and_hmdb_the_lowest_seven_digit_accession(table):

    assert table['cortisol']['inchikey'] == CORTISOL_KEY
    assert table['cortisol_17s']['inchikey'] == CORTISOL_17S_KEY
    assert table['cortisol']['hmdb'] == 'HMDB0000063'
    assert table['lactate']['hmdb'] == 'HMDB0000190'
    assert table['pyruvate']['hmdb'] is None


def test_the_hmdb_accession_is_the_record_s_own_and_not_a_lower_one_the_resolver_added(table):

    # The HMDB record of cortisol also carries HMDB0000001 from another record.
    assert table['cortisol']['hmdb'] == 'HMDB0000063'


# The report.


def report(directory, kind):
    """
    The report rows of one kind, by class.
    """

    return {
        row['metabolite_class']: row
        for row in rows(directory, 'metabolite_class_report')
        if row['kind'] == kind
    }


def test_the_report_gives_the_size_of_every_class(built):

    sizes = {name: row['n'] for name, row in report(built[0], 'class_size').items()}

    assert sizes == {'hmdb': 12, 'chebi_role': 1, 'metabolic_network': 2}


def test_the_report_counts_each_combination_of_signals(built):

    overlap = {
        tuple(json.loads(row['detail'])['classes']): row['n']
        for row in rows(built[0], 'metabolite_class_report')
        if row['kind'] == 'overlap'
    }

    # The claims that the exclusion leaves: sunitinib, tamoxifen and methotrexate have none.
    assert overlap == {
        ('chebi_role', 'hmdb'): 2,
        ('hmdb',): 7,
        ('chebi_role',): 2,
        ('metabolic_network',): 3,
    }


def test_the_report_lists_the_groups_that_pulled_in_variants(built):

    shared = report(built[0], 'shared_key')
    keys = {k['key']: k for k in json.loads(shared['hmdb']['detail'])['keys']}

    assert {name: row['n'] for name, row in shared.items()} == {
        'hmdb': 3,
        'chebi_role': 0,
        'metabolic_network': 0,
    }
    assert keys[CORTISOL_KEY[:14]]['via'] == 'cortisol'
    assert keys[CORTISOL_KEY[:14]]['labels'] == ['Cortisol (17S)']


def test_the_report_counts_the_claimed_molecules_without_a_structure_key(built):

    unkeyed = report(built[0], 'no_key')

    assert {name: row['n'] for name, row in unkeyed.items()} == {
        'hmdb': 1,
        'chebi_role': 0,
        'metabolic_network': 1,
    }
    assert json.loads(unkeyed['hmdb']['detail'])['labels'] == ['PC(34:1)']


def test_the_report_names_the_molecules_each_exclusion_took_a_claim_from(built):

    excluded = report(built[0], 'excluded')
    detail = {name: json.loads(row['detail']) for name, row in excluded.items()}

    assert {name: row['n'] for name, row in excluded.items()} == {
        'hmdb': 3,
        'metabolic_network': 1,
    }
    assert detail['hmdb']['molecules'] == [
        {'key': 'phase_one', 'label': 'Phase one compound'},
        {'key': 'sunitinib', 'label': 'Sunitinib'},
        {'key': 'tamoxifen', 'label': 'Tamoxifen'},
    ]
    assert detail['metabolic_network']['molecules'] == [
        {'key': 'methotrexate', 'label': 'METHOTREXATE'},
    ]
    assert (detail['hmdb']['rule'], detail['hmdb']['signal'], detail['hmdb']['threshold']) == (
        1,
        'chembl_phase',
        1.0,
    )


# The rule file.


def test_the_packaged_rule_file_claims_every_signal_and_excludes_drugs_and_applications(
    tmp_path,
):

    root = tmp_path / 'data'
    version = write_release(root)
    layout.build_product(root, version, 'metabolite_class', write_metabolite_class)
    table = by_entity(layout.subset_directory(root, version, 'metabolite_class'))

    assert {row['metabolite_class'] for row in table.values()} == {
        'hmdb',
        'chebi_role',
        'metabolic_network',
    }
    assert table['menthol']['metabolite_class'] == 'chebi_role'
    # The reaction signal claims pyruvate, and the fallback without a structure key.
    assert table['pyruvate']['metabolite_class'] == 'metabolic_network'
    assert (table['fallback']['metabolite_class'], table['fallback']['inchikey']) == (
        'metabolic_network',
        None,
    )
    # The charged lactate is in a reaction of Rhea.
    assert table['lactate_ion']['supported_by'] == ['rhea']
    assert [s.signal for s in read_rules().sources] == ['resource', 'chebi_role', 'network']
    # A reaction does not protect a drug: methotrexate goes.
    assert 'methotrexate' not in table
    # The drugs: sunitinib and tamoxifen go, cortisol and estradiol stay through ChEBI.
    assert {'sunitinib', 'tamoxifen', 'tamoxifen_citrate'}.isdisjoint(table)
    assert table['cortisol']['metabolite_class'] == 'hmdb'
    assert table['estradiol']['metabolite_class'] == 'hmdb'
    # The applications: atrazine goes, caffeine stays through its metabolite role.
    assert 'atrazine' not in table
    assert table['caffeine']['metabolite_class'] == 'hmdb'
    assert [
        (x.signal, x.chebi_role_root, x.from_classes, x.unless_classes)
        for x in read_rules().exclusions
    ] == [
        ('chembl_phase', None, ('hmdb', 'metabolic_network'), ('chebi_role',)),
        ('chebi_role', 'CHEBI:33232', ('hmdb', 'metabolic_network'), ('chebi_role',)),
    ]


BROKEN = {
    'unknown class': 'sources:\n  - {resource: hmdb, priority: 1, class: hmbd}\n',
    'default class': 'sources:\n  - {resource: hmdb, priority: 1, class: none}\n',
    'two signals': 'sources:\n  - {resource: hmdb, chebi_role_root: X, priority: 1, class: hmdb}\n',
    'unknown key': 'sources:\n  - {resource: hmdb, priority: 1, class: hmdb, taxon: 9606}\n',
    'shared priority': (
        'sources:\n  - {resource: hmdb, priority: 1, class: hmdb}\n'
        '  - {resource: chebi, priority: 1, class: chebi_role}\n'
    ),
    'worse class first': (
        'sources:\n  - {resource: rhea, priority: 1, class: metabolic_network}\n'
        '  - {resource: hmdb, priority: 2, class: hmdb}\n'
    ),
    'network without resources': (
        'sources:\n  - {predicates: [has_input], priority: 1, class: metabolic_network}\n'
    ),
    'exclusion of an unknown class': (
        'exclude:\n  - {chembl_min_phase: 1, from: [hmbd], unless: [chebi_role]}\n'
    ),
    'exclusion of the default class': (
        'exclude:\n  - {chembl_min_phase: 1, from: [none], unless: [chebi_role]}\n'
    ),
    'exclusion that a class both removes and protects': (
        'exclude:\n  - {chembl_min_phase: 1, from: [hmdb], unless: [hmdb]}\n'
    ),
    'exclusion without unless': 'exclude:\n  - {chembl_min_phase: 1, from: [hmdb]}\n',
    'exclusion without evidence': 'exclude:\n  - {from: [hmdb], unless: [chebi_role]}\n',
    'exclusion of no class': (
        'exclude:\n  - {chembl_min_phase: 1, from: [], unless: [chebi_role]}\n'
    ),
    'exclusion with a phase that is not a number': (
        "exclude:\n  - {chembl_min_phase: 'one', from: [hmdb], unless: [chebi_role]}\n"
    ),
    'exclusion with an unknown key': (
        'exclude:\n  - {chembl_min_phase: 1, from: [hmdb], unless: [], taxon: 9606}\n'
    ),
    'exclusion with a phase that is not finite': (
        'exclude:\n  - {chembl_min_phase: .nan, from: [hmdb], unless: [chebi_role]}\n'
    ),
    'exclusion with a phase above approval': (
        'exclude:\n  - {chembl_min_phase: 5, from: [hmdb], unless: [chebi_role]}\n'
    ),
    'exclusions as a mapping': (
        'exclude:\n  drugs: {chembl_min_phase: 1, from: [hmdb], unless: [chebi_role]}\n'
    ),
    'exclusion with two kinds of evidence': (
        "exclude:\n  - {chembl_min_phase: 1, chebi_role_root: 'CHEBI:33232', "
        'from: [hmdb], unless: [chebi_role]}\n'
    ),
    'exclusion with an empty ChEBI identifier': (
        "exclude:\n  - {chebi_role_root: 'CHEBI:', from: [hmdb], unless: [chebi_role]}\n"
    ),
    'exclusion with a role that is not a ChEBI identifier': (
        'exclude:\n  - {chebi_role_root: 33232, from: [hmdb], unless: [chebi_role]}\n'
    ),
    'misspelt top-level key': (
        'excludes:\n  - {chembl_min_phase: 1, from: [hmdb], unless: [chebi_role]}\n'
    ),
}
CLASSES = (
    'classes:\n  - {name: hmdb, precedence: 1}\n  - {name: chebi_role, precedence: 2}\n'
    '  - {name: metabolic_network, precedence: 3}\n  - {name: none, precedence: 4}\n'
    'default: none\n'
)


@pytest.mark.parametrize('case', sorted(BROKEN))
def test_a_broken_rule_file_is_refused_before_the_build_reads_the_release(tmp_path, case):

    with pytest.raises(RuleError):

        read_rules(write_rules(tmp_path, CLASSES + BROKEN[case]))


# The product.


def test_two_builds_give_identical_tables(tmp_path):

    first, _ = build(tmp_path / 'one')
    second, _ = build(tmp_path / 'two')

    for table in ('metabolite_class', 'metabolite_class_report'):

        assert rows(first, table) == rows(second, table)


def test_every_row_carries_the_release_digest(built):

    directory, manifest = built
    digest = manifest['release_manifest_sha256']

    for table in ('metabolite_class', 'metabolite_class_report'):

        assert {row['build_id'] for row in rows(directory, table)} == {digest}

    assert manifest['row_contract'] == layout.ROW_CONTRACTS['metabolite_class']
    assert manifest['stats']['classes'] == {
        'hmdb': 12,
        'chebi_role': 1,
        'metabolic_network': 2,
    }
    assert manifest['stats']['exclusions'] == [
        {
            'rule': 1,
            'signal': 'chembl_phase',
            'threshold': 1.0,
            'root': None,
            'from': ['hmdb', 'metabolic_network'],
            'unless': ['chebi_role'],
            'removed': {'hmdb': 3, 'metabolic_network': 1},
        },
    ]


def test_the_release_build_writes_the_product(tmp_path):

    root = tmp_path / 'data'
    version = write_release(root)
    manifests = build_release_subsets(root, version, ['metabolite_class'])

    assert set(manifests) == {'metabolite_class'}
    assert layout.read_subset(root, version, 'metabolite_class') is not None


def test_the_checks_pass_on_a_built_product_and_find_a_broken_one(tmp_path):

    root = tmp_path / 'data'
    version = write_release(root)
    rules = write_rules(tmp_path)
    layout.build_product(
        root,
        version,
        'metabolite_class',
        lambda d, c: write_metabolite_class(d, c, rules_path = rules),
    )
    directory = layout.subset_directory(root, version, 'metabolite_class')

    assert check_release(root, version, ('metabolite_class',)) == {'metabolite_class': []}

    # The ion names a member of another class, menthol gains a row of an unknown class, and
    # cortisol is listed twice, so the size of hmdb in the report is wrong.
    broken = tmp_path / 'broken.parquet'
    members = directory / 'metabolite_class.parquet'
    con = duckdb.connect()
    con.execute(f"CREATE VIEW t AS SELECT * FROM read_parquet('{members}')")
    con.execute(
        "COPY (SELECT * REPLACE (CASE WHEN entity_key = 'lactate_ion' THEN 'menthol' "
        'ELSE via_entity_key END AS via_entity_key) FROM t '
        "UNION ALL SELECT * REPLACE ('nonsense' AS metabolite_class) FROM t "
        "WHERE entity_key = 'menthol' "
        f"UNION ALL SELECT * FROM t WHERE entity_key = 'cortisol') TO '{broken}' "
        '(FORMAT parquet)'
    )
    found = {
        f.check
        for f in check_metabolite_class(broken, directory / 'metabolite_class_report.parquet')
    }

    assert {
        'classes',
        'no_duplicates',
        'structure_key_members',
        'report_classes',
    } <= found


def test_the_checks_find_a_report_that_does_not_match_the_exclusions(tmp_path):

    directory, _ = build(tmp_path)
    members = directory / 'metabolite_class.parquet'
    report_file = directory / 'metabolite_class_report.parquet'
    used = ((1, 'hmdb'), (1, 'metabolic_network'))

    assert check_metabolite_class(members, report_file, exclusions = used) == []

    # A rule file with a second exclusion expects rows the report lacks.
    found = {
        f.check
        for f in check_metabolite_class(
            members,
            report_file,
            exclusions = (*used, (2, 'hmdb')),
        )
    }

    assert 'report_exclusions' in found

    # A count that does not match the molecules the row lists.
    broken = tmp_path / 'broken_report.parquet'
    duckdb.connect().execute(
        f"COPY (SELECT * REPLACE (CASE WHEN kind = 'excluded' THEN n + 1 ELSE n END AS n) "
        f"FROM read_parquet('{report_file}')) TO '{broken}' (FORMAT parquet)"
    )
    found = {f.check for f in check_metabolite_class(members, broken, exclusions = used)}

    assert found == {'report_excluded_molecules'}


# The frozen rows.


def _frozen(directory):
    """
    Both tables of the product without the release digest, which changes with the release.
    """

    def plain(row):

        return {k: v for k, v in row.items() if k != 'build_id'}

    return {
        'metabolite_class': [plain(r) for r in rows(directory)],
        'metabolite_class_report': [
            plain(r)
            for r in rows(directory, 'metabolite_class_report')
        ],
    }


def test_the_product_equals_the_frozen_rows(built):

    found = _frozen(built[0])

    if os.environ.get('UPDATE_GOLDEN'):

        GOLDEN.write_text(json.dumps(found, indent = 1, sort_keys = True) + '\n')

    assert found == json.loads(GOLDEN.read_text())
