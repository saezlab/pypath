"""
The Python client on a release database (``connect(database = ...)``): opened in place,
read-only, and answering MetSigDB and the exclusion metabolite table as the API does from
the same database.
"""

import json
from pathlib import Path
import shutil
import subprocess

from fastapi.testclient import TestClient
import pytest

import omnipath_client
from omnipath_client import ClientError
from omnipath_client import client as client_module
from omnipath_api.queries import ReleaseQueries
from omnipath_api.server import create_app

from metsigdb_served import SETS, key, serve


@pytest.fixture(scope = 'module')
def root(tmp_path_factory):

    return serve(tmp_path_factory.mktemp('data'))


@pytest.fixture(scope = 'module')
def spill(tmp_path_factory):
    """
    One spill folder for every client here: DuckDB opens a file once per process,
    so a second connection to it must ask for the same settings.
    """

    return tmp_path_factory.mktemp('spill')


@pytest.fixture(scope = 'module')
def api(root, tmp_path_factory):

    # A copy, for the same reason: the API's connection has settings of its own.
    copy = tmp_path_factory.mktemp('api') / 'data'
    shutil.copytree(root, copy)
    engine = ReleaseQueries(copy)

    with TestClient(create_app(queries = engine)) as client:

        yield client

    engine.close()


@pytest.fixture(scope = 'module')
def local(root, spill):

    with omnipath_client.connect(
        database = root,
        release = '1',
        temp_directory = spill,
    ) as client:

        yield client


def _api(api, path, **params):

    response = api.get(path, params = params)
    assert response.status_code == 200, response.text

    return response.json()


def test_a_data_root_and_release_open_the_release_database(root, local):

    assert local.mode == 'local'
    assert local.release == '1'
    assert local.path == (root / 'serving' / '1.duckdb')
    assert local.sql('SELECT release FROM database_info').fetchall() == [('1',)]


def test_the_database_is_identified_by_its_build_record(root, local):

    info = local.database_info()
    record = json.loads((root / 'serving' / '1.json').read_text())

    assert info['release'] == '1'
    assert info['sha256'] == record['sha256']
    assert info['built_at'].endswith('Z')
    assert info['size_bytes'] == (root / 'serving' / '1.duckdb').stat().st_size


def test_verify_hashes_the_file(local):

    assert local.database_info(verify = True)['sha256_verified'] is True


def test_duckdb_spills_where_the_caller_says(local):

    (setting,), = local.connection.execute(
        "SELECT current_setting('temp_directory')",
    ).fetchall()

    assert Path(setting).name.startswith('spill')


def test_the_database_folder_is_left_as_it_was(root, spill):

    before = sorted(p.name for p in (root / 'serving').iterdir())

    with omnipath_client.connect(
        database = root / 'serving' / '1.duckdb',
        temp_directory = spill,
    ) as client:

        client.relations(limit = 10).fetchall()

    assert sorted(p.name for p in (root / 'serving').iterdir()) == before


@pytest.mark.parametrize(
    'params',
    [
        {},
        {'resource': 'reactome', 'total': True},
        {'set_type': 'pathway', 'limit': 2, 'offset': 1},
        {'fields': 'all', 'limit': 5},
        {'group': True, 'limit': 2, 'total': True},
    ],
)
def test_memberships_are_the_apis(api, local, params):

    query = {
        k: str(v).lower() if isinstance(v, bool) else v
        for k, v in params.items()
    }

    assert local.metsigdb(**params) == _api(api, '/sets/metsigdb', **query)


def test_sets_are_the_apis(api, local):

    some = SETS[0][1]

    assert local.metsigdb_sets() == _api(api, '/sets/metsigdb/sets')
    assert (
        local.metsigdb_sets(set = some, total = True) ==
        _api(api, '/sets/metsigdb/sets', set = some, total = 'true')
    )


def _query(params):

    return {
        k: str(v).lower() if isinstance(v, bool) else v
        for k, v in params.items()
    }


@pytest.mark.parametrize(
    'params',
    [
        {},
        {'exclusion_class': 'Cofactors', 'total': True},
        {'limit': 1, 'offset': 1, 'total': True},
        {'origin': 'curated', 'match_kind': 'entity', 'fields': 'all'},
        {'entity': 'HMDB0000538'},
        {'assignment_source': 'chebi_role', 'total': True},
    ],
)
def test_the_exclusion_table_is_the_apis(api, local, params):

    assert (
        local.exclusion_metabolites(**params) ==
        _api(api, '/sets/exclusion-metabolites', **_query(params))
    )


def test_the_exclusion_table_counts_rows(local):

    page = local.exclusion_metabolites(exclusion_class = 'cofactors', total = True)

    assert page['total'] == page['count'] == 1
    assert [row['entity'] for row in page['rows']] == [key('atp')]


@pytest.mark.parametrize(
    'params',
    [{}, {'kind': 'class_size', 'total': True}, {'exclusion_class': 'ions', 'limit': 1}],
)
def test_the_exclusion_report_is_the_apis(api, local, params):

    assert (
        local.exclusion_metabolite_report(**params) ==
        _api(api, '/sets/exclusion-metabolites/report', **_query(params))
    )


def test_an_unpublished_exclusion_value_is_refused_as_the_api_refuses_it(api, local):

    for params in ({'exclusion_class': 'xenon'}, {'origin': 'guessed'}, {'fields': 'smiles'}):

        response = api.get('/sets/exclusion-metabolites', params = params)

        with pytest.raises(ValueError) as error:

            local.exclusion_metabolites(**params)

        assert str(error.value) == response.json()['detail']

    with pytest.raises(TypeError, match = 'Unknown filters'):

        local.exclusion_metabolite_report(entity = key('atp'))


def test_an_unpublished_value_is_refused_as_the_api_refuses_it(api, local):

    response = api.get('/sets/metsigdb', params = {'resource': 'nonsense'})

    with pytest.raises(ValueError) as error:

        local.metsigdb(resource = 'nonsense')

    assert str(error.value) == response.json()['detail']


def test_an_unknown_filter_is_refused(local):

    with pytest.raises(TypeError, match = 'Unknown filters'):

        local.metsigdb(hmdb = 'HMDB0000001')


def test_a_data_root_needs_a_release(root):

    with pytest.raises(ClientError, match = 'name the release'):

        omnipath_client.connect(database = root)


def test_another_release_is_refused(root, spill):

    with pytest.raises(ClientError, match = 'holds release 1, not 2'):

        omnipath_client.connect(
            database = root / 'serving' / '1.duckdb',
            release = '2',
            temp_directory = spill,
        )

    with pytest.raises(ClientError, match = 'No release database'):

        omnipath_client.connect(database = root, release = '2')


def test_a_database_in_another_format_is_refused(root, spill, monkeypatch):

    monkeypatch.setattr(client_module, 'DATABASE_FORMAT', -1)

    with pytest.raises(ClientError, match = 'database format'):

        omnipath_client.connect(
            database = root,
            release = '1',
            temp_directory = spill,
        )


def test_a_database_without_the_subset_is_refused(tmp_path):

    bare = serve(tmp_path, subsets = False)

    with omnipath_client.connect(database = bare, release = '1') as client:

        with pytest.raises(ClientError, match = 'No metsigdb subset'):

            client.metsigdb_sets()

        with pytest.raises(ClientError, match = 'No exclusion_metabolites subset'):

            client.exclusion_metabolites()

        with pytest.raises(ClientError, match = 'No exclusion_metabolites subset'):

            client.exclusion_metabolite_report()


# ---------------------------------------------------------------------- the R client

R_CLIENT = Path(__file__).resolve().parents[2] / 'query' / 'r'
R_QUESTIONS = [
    {'path': '/sets/metsigdb', 'filters': {}},
    {'path': '/sets/metsigdb', 'filters': {'resource': 'reactome', 'total': True}},
    {
        'path': '/sets/metsigdb',
        'filters': {'set_type': ['pathway'], 'limit': 2, 'offset': 1},
    },
    {'path': '/sets/metsigdb', 'filters': {'fields': 'all', 'limit': 5}},
    {
        'path': '/sets/metsigdb',
        'filters': {'group': True, 'limit': 2, 'total': True},
    },
    {'path': '/sets/metsigdb/sets', 'filters': {}},
    {'path': '/sets/metsigdb/sets', 'filters': {'set': SETS[0][1], 'total': True}},
    {'path': '/sets/exclusion-metabolites', 'filters': {}},
    {
        'path': '/sets/exclusion-metabolites',
        'filters': {'exclusion_class': ['Cofactors'], 'fields': 'all', 'total': True},
    },
    {
        'path': '/sets/exclusion-metabolites',
        'filters': {'entity': 'HMDB0000538', 'limit': 1, 'offset': 0},
    },
    {'path': '/sets/exclusion-metabolites/report', 'filters': {'total': True}},
]
# The client function of each path, by its name in either client.
R_FUNCTIONS = {
    '/sets/metsigdb': 'metsigdb',
    '/sets/metsigdb/sets': 'metsigdb_sets',
    '/sets/exclusion-metabolites': 'exclusion_metabolites',
    '/sets/exclusion-metabolites/report': 'exclusion_metabolite_report',
}
R_SCRIPT = '''
args <- commandArgs(trailingOnly = TRUE)
pkgload::load_all(args[[1]], quiet = TRUE, export_all = FALSE)
questions <- jsonlite::fromJSON(args[[4]], simplifyVector = FALSE)
con <- op_connect(database = args[[2]], release = "1", temp_directory = args[[3]])
answers <- lapply(questions, function(q) {
  f <- get(paste0("op_", q$f))
  do.call(f, c(list(con), q$filters, list(simplify = FALSE)))
})
info <- op_database_info(con)
op_disconnect(con)
cat(jsonlite::toJSON(list(answers = answers, info = info), auto_unbox = TRUE,
  null = "null", digits = NA))
'''


def _r_available() -> bool:

    if not shutil.which('Rscript'):

        return False

    check = subprocess.run(
        [
            'Rscript', '-e',
            "for (p in c('DBI', 'duckdb', 'httr2', 'jsonlite', 'pkgload')) "
            'if (!requireNamespace(p, quietly = TRUE)) quit(status = 1)',
        ],
        capture_output = True,
    )

    return check.returncode == 0


def _unboxed(value):
    """
    JSON as both clients render it: jsonlite writes a list of one as its item.
    """

    if isinstance(value, dict):

        return {k: _unboxed(v) for k, v in value.items()}

    if isinstance(value, list):

        items = [_unboxed(v) for v in value]

        return items[0] if len(items) == 1 else items

    return value


@pytest.mark.skipif(not _r_available(), reason = 'R or its packages are not installed')
def test_r_answers_the_subsets_as_python_does(root, local, spill, tmp_path):

    questions = tmp_path / 'questions.json'
    questions.write_text(
        json.dumps([{**q, 'f': R_FUNCTIONS[q['path']]} for q in R_QUESTIONS]),
    )
    script = tmp_path / 'metsigdb.R'
    script.write_text(R_SCRIPT)
    # A process of its own: R's DuckDB may open the file with other settings.
    run = subprocess.run(
        ['Rscript', str(script), str(R_CLIENT), str(root), str(spill), str(questions)],
        capture_output = True,
        text = True,
    )

    assert run.returncode == 0, run.stderr[-3000:]

    result = json.loads(run.stdout)
    python = [
        getattr(local, R_FUNCTIONS[q['path']])(**q['filters'])
        for q in R_QUESTIONS
    ]

    assert _unboxed(result['answers']) == _unboxed(python)

    info = local.database_info()

    for name in ('release', 'built_at', 'sha256', 'database_format', 'query_layer'):

        assert result['info'][name] == info[name]
