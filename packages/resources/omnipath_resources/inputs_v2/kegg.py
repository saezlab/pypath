"""Parse KEGG metabolic reaction network data into reaction entities."""

from __future__ import annotations
from biolink_model.datamodel import model
from biolink_model.datamodel.model import slots
from omnipath_core.naming import Namespace
from omnipath_core.resource_metadata import Content, Topic
from omnipath_resources.inputs_v2._source_context import conversion_direction_cv
from omnipath_resources.internals.tabular_builder import AnnotationsBuilder
from collections.abc import Iterable
import contextlib
import fcntl
import json
import logging
import os
import time

_log = logging.getLogger(__name__)
_KEGG_REST = 'https://rest.kegg.jp'
_KEGG_BATCH_SIZE = 10
_KEGG_REST_DELAY = 0.0
_KEGG_ORGANISM_CODES: dict[int, str] = {
    9606: 'hsa',
    10090: 'mmu',
    10116: 'rno',
    7955: 'dre',
    6239: 'cel',
    7227: 'dme',
    4932: 'sce',
}
_DEFAULT_KEGG_ORGANISMS: tuple[str, ...] = tuple(_KEGG_ORGANISM_CODES.values())
_SHARED_URLS: dict[str, str] = {
    'link_reaction': 'https://rest.kegg.jp/link/reaction/enzyme',
    'list_compound': 'https://rest.kegg.jp/list/compound',
    'conv_chebi': 'https://rest.kegg.jp/conv/chebi/compound',
    'conv_pubchem': 'https://rest.kegg.jp/conv/pubchem/compound',
    'list_reaction': 'https://rest.kegg.jp/list/reaction',
}
_SHARED_SUBFOLDER = 'kegg_shared'
_KEGG_PATHWAY_BRITE = 'br08901'


def kegg_organism_code(ncbi_tax_id: int) -> str | None:
    """Return the KEGG organism code for an NCBI taxonomy ID, or None."""
    return _KEGG_ORGANISM_CODES.get(ncbi_tax_id)


def _kegg_organism_codes(
    organism: str | int | Iterable[str | int] | None = None,
) -> tuple[str, ...]:
    """Return KEGG organism codes, defaulting to all configured organisms."""
    if organism is None:
        return _DEFAULT_KEGG_ORGANISMS
    if isinstance(organism, str):
        if organism in {'all', '*'}:
            return _DEFAULT_KEGG_ORGANISMS
        return (organism,)
    if isinstance(organism, int):
        organism_code = kegg_organism_code(organism)
        if organism_code is None:
            raise ValueError(f'Unsupported KEGG organism taxon ID: {organism}')
        return (organism_code,)
    organism_codes: list[str] = []
    for item in organism:
        organism_codes.extend(_kegg_organism_codes(item))
    return tuple(dict.fromkeys(organism_codes))


from omnipath_resources.inputs_v2.base import (
    Dataset,
    Resource,
    ResourceConfig,
    ontology_entity_mapper,
)
from omnipath_resources.internals.cv_terms import (
    LicenseCV,
    OntologyCv,
    ResourceCv,
    UpdateCategoryCV,
)
from omnipath_resources.internals.tabular_builder import (
    AssociationBuilder,
    AssociationsBuilder,
    CV,
    AnnotationsBuilder,
    EntityBuilder,
    FieldConfig,
    IdentifiersBuilder,
    MembersFromList,
    MembershipBuilder,
)
from omnipath_resources.internals.ontology_builder import OntologyBuilder

config = ResourceConfig(
    id=ResourceCv.KEGG_METABOLIC,
    name='KEGG',
    slug='kegg',
    short='KEGG',
    full='KEGG Metabolic Reactions',
    url='https://www.genome.jp/kegg/reaction/',
    license=LicenseCV.KEGG_ACADEMIC,
    update_category=UpdateCategoryCV.REGULAR,
    pubmed='10592173',
    annotation_ontologies=(OntologyCv.KEGG_PATHWAYS,),
    topics=(Topic.METABOLISM,),
    content=(Content.BIOCHEMICAL_REACTIONS,),
    summary='Metabolic reactions and their chemical participants from KEGG.',
    description='Biochemical reactions from KEGG REACTION, with exact KEGG compound participants parsed from reaction equations and enriched with EC, Rhea, KO, RCLASS, ChEBI, and PubChem identifiers.',
)
f = FieldConfig(
    extract={
        'kegg_cpd': '^(?:cpd:)?(C\\d{5})$',
        'chebi': '^(?:chebi:)?(\\d+)$',
        'pubchem': '^(?:pubchem:)?(\\d+)$',
        'rhea': '^(?:RHEA:)?(\\d+)$',
    }
)
reactions_schema = EntityBuilder(
    entity_type=model.MolecularActivity,
    identifiers=IdentifiersBuilder(
        CV(term=Namespace.KEGG_REACTION, value=f('reaction_id')),
        CV(
            term=Namespace.RHEA,
            value=f('rhea_ids', delimiter=';', extract='rhea'),
        ),
        CV(term=Namespace.NAME, value=f('reaction_name', delimiter=';')),
        # DEFINITION is the equation written with compound names.
        CV(term=Namespace.SYNONYM, value=f('reaction_definition')),
    ),
    annotations=AnnotationsBuilder(
        CV(
            term=slots.has_topic,
            value=lambda row, source=f('ec_numbers', delimiter=';'): [
                'EC:' + str(v).removeprefix('EC:') for v in source.extract(row)
            ],
        ),
        CV(
            term=slots.has_topic,
            value=f(
                'ko_ids',
                delimiter=';',
                transform=lambda v: 'KEGG.ORTHOLOGY:' + str(v).removeprefix('ko:'),
            ),
        ),
        CV(
            term=slots.has_topic,
            value=f(
                'rclass_ids',
                delimiter=';',
                transform=lambda v: 'KEGG.RCLASS:' + str(v).removeprefix('rc:'),
            ),
        ),
    ),
    associations=AssociationsBuilder(
        AssociationBuilder(
            object_entity_type=model.Pathway,
            object_identifier_type=Namespace.KEGG_PATHWAY,
            object_identifier=f('pathway_term_accessions', delimiter=';'),
        )
    ),
    membership=MembershipBuilder(
        MembersFromList(
            entity_type=model.ChemicalEntity,
            identifiers=IdentifiersBuilder(
                CV(
                    term=Namespace.KEGG,
                    value=f(
                        'reactant_kegg_id',
                        delimiter='||',
                        extract='kegg_cpd',
                        preserve_indices=True,
                    ),
                ),
                CV(
                    term=Namespace.CHEBI,
                    value=f(
                        'reactant_chebi',
                        delimiter='||',
                        extract='chebi',
                        preserve_indices=True,
                    ),
                ),
                CV(
                    term=Namespace.PUBCHEM_SUBSTANCE,
                    value=f(
                        'reactant_pubchem',
                        delimiter='||',
                        extract='pubchem',
                        preserve_indices=True,
                    ),
                ),
                CV(
                    term=Namespace.NAME,
                    value=f(
                        'reactant_name', delimiter='||', preserve_indices=True
                    ),
                ),
            ),
            annotations=AnnotationsBuilder(
                conversion_direction_cv(),
                CV(
                    term=slots.stoichiometry,
                    value=f(
                        'reactant_stoichiometry',
                        delimiter='||',
                        preserve_indices=True,
                    ),
                )
            ),
            entity_annotations=AnnotationsBuilder(),
            predicate=slots.has_input,
        ),
        MembersFromList(
            entity_type=model.ChemicalEntity,
            identifiers=IdentifiersBuilder(
                CV(
                    term=Namespace.KEGG,
                    value=f(
                        'product_kegg_id',
                        delimiter='||',
                        extract='kegg_cpd',
                        preserve_indices=True,
                    ),
                ),
                CV(
                    term=Namespace.CHEBI,
                    value=f(
                        'product_chebi',
                        delimiter='||',
                        extract='chebi',
                        preserve_indices=True,
                    ),
                ),
                CV(
                    term=Namespace.PUBCHEM_SUBSTANCE,
                    value=f(
                        'product_pubchem',
                        delimiter='||',
                        extract='pubchem',
                        preserve_indices=True,
                    ),
                ),
                CV(
                    term=Namespace.NAME,
                    value=f(
                        'product_name', delimiter='||', preserve_indices=True
                    ),
                ),
            ),
            annotations=AnnotationsBuilder(
                conversion_direction_cv(),
                CV(
                    term=slots.stoichiometry,
                    value=f(
                        'product_stoichiometry',
                        delimiter='||',
                        preserve_indices=True,
                    ),
                )
            ),
            entity_annotations=AnnotationsBuilder(),
            predicate=slots.has_output,
        ),
        MembersFromList(
            entity_type=model.Protein,
            identifiers=IdentifiersBuilder(
                CV(
                    term=Namespace.UNIPROT,
                    value=f('uniprot_ids', delimiter=';'),
                )
            ),
            entity_annotations=AnnotationsBuilder(
                CV(
                    term=slots.in_taxon,
                    value=f(
                        'taxon_id',
                        transform=lambda v: 'NCBITaxon:'
                        + str(v).removeprefix('NCBITaxon:')
                        if str(v).removeprefix('NCBITaxon:').isdigit()
                        and int(str(v).removeprefix('NCBITaxon:')) > 0
                        else None,
                    ),
                )
            ),
            annotations=AnnotationsBuilder(conversion_direction_cv()),
            predicate=slots.enabled_by,
        ),
    ),
)
pathways_schema = EntityBuilder(
    entity_type=model.Pathway,
    identifiers=IdentifiersBuilder(
        CV(term=Namespace.KEGG_PATHWAY, value=f('pathway_term_accession')),
        CV(term=Namespace.NAME, value=f('pathway_name')),
    ),
    annotations=AnnotationsBuilder(
        CV(
            term=slots.in_taxon,
            value=f(
                'taxon_id',
                transform=lambda v: 'NCBITaxon:'
                + str(v).removeprefix('NCBITaxon:')
                if str(v).removeprefix('NCBITaxon:').isdigit()
                and int(str(v).removeprefix('NCBITaxon:')) > 0
                else None,
            ),
        )
    ),
    membership=MembershipBuilder(
        MembersFromList(
            entity_type=model.MolecularActivity,
            identifiers=IdentifiersBuilder(
                CV(
                    term=Namespace.KEGG_REACTION,
                    value=f(
                        'reaction_ids', delimiter=';', preserve_indices=True
                    ),
                )
            ),
            annotations=AnnotationsBuilder(),
            predicate=slots.has_part,
        ),
        MembersFromList(
            entity_type=model.Protein,
            identifiers=IdentifiersBuilder(
                CV(
                    term=Namespace.KEGG_GENE,
                    value=f(
                        'protein_member_kegg_ids',
                        delimiter='||',
                        preserve_indices=True,
                    ),
                ),
                # KEGG gene local IDs are not an explicit NCBI Gene mapping.
                # Retain native KEGG identity and the supplied UniProt conversion.
                CV(
                    term=Namespace.UNIPROT,
                    value=f(
                        'protein_member_uniprot_ids',
                        delimiter='||',
                        preserve_indices=True,
                    ),
                ),
                CV(
                    term=Namespace.NAME,
                    value=f(
                        'protein_member_names',
                        delimiter='||',
                        preserve_indices=True,
                    ),
                ),
            ),
            entity_annotations=AnnotationsBuilder(
                CV(
                    term=slots.in_taxon,
                    value=f(
                        'taxon_id',
                        transform=lambda v: 'NCBITaxon:'
                        + str(v).removeprefix('NCBITaxon:')
                        if str(v).removeprefix('NCBITaxon:').isdigit()
                        and int(str(v).removeprefix('NCBITaxon:')) > 0
                        else None,
                    ),
                )
            ),
            annotations=AnnotationsBuilder(
                CV(
                    term=slots.has_topic,
                    value=f(
                        'ko_ids',
                        delimiter=';',
                        transform=lambda v: 'KEGG.ORTHOLOGY:' + str(v).removeprefix('ko:'),
                    ),
                ),
                CV(
                    term=slots.has_topic,
                    value=f(
                        'rclass_ids',
                        delimiter=';',
                        transform=lambda v: 'KEGG.RCLASS:' + str(v).removeprefix('rc:'),
                    ),
                ),
                CV(
                    term=slots.has_topic,
                    value=f(
                        'protein_member_reaction_ids',
                        delimiter='||',
                        preserve_indices=True,
                        map=lambda v: [
                            'KEGG.REACTION:' + reaction
                            for reaction in v.split(';')
                            if reaction
                        ],
                    ),
                ),
            ),
            predicate=slots.has_participant,
        ),
        MembersFromList(
            entity_type=model.ChemicalEntity,
            identifiers=IdentifiersBuilder(
                CV(
                    term=Namespace.KEGG,
                    value=f(
                        'small_molecule_member_kegg_ids',
                        delimiter='||',
                        extract='kegg_cpd',
                        preserve_indices=True,
                    ),
                ),
                CV(
                    term=Namespace.CHEBI,
                    value=f(
                        'small_molecule_member_chebi_ids',
                        delimiter='||',
                        extract='chebi',
                        preserve_indices=True,
                    ),
                ),
                CV(
                    term=Namespace.PUBCHEM_SUBSTANCE,
                    value=f(
                        'small_molecule_member_pubchem_ids',
                        delimiter='||',
                        extract='pubchem',
                        preserve_indices=True,
                    ),
                ),
                CV(
                    term=Namespace.NAME,
                    value=f(
                        'small_molecule_member_names',
                        delimiter='||',
                        preserve_indices=True,
                    ),
                ),
            ),
            annotations=AnnotationsBuilder(),
            entity_annotations=AnnotationsBuilder(),
            predicate=slots.has_participant,
        ),
        MembersFromList(
            entity_type=model.GeneFamily,
            identifiers=IdentifiersBuilder(
                CV(
                    term=Namespace.KEGG_ORTHOLOGY,
                    value=f(
                        'ortholog_member_kegg_ids',
                        delimiter='||',
                        preserve_indices=True,
                    ),
                ),
                CV(
                    term=Namespace.NAME,
                    value=f(
                        'ortholog_member_names',
                        delimiter='||',
                        preserve_indices=True,
                    ),
                ),
            ),
            annotations=AnnotationsBuilder(),
            entity_annotations=AnnotationsBuilder(),
            predicate=slots.associated_with,
        ),
        MembersFromList(
            entity_type=model.Pathway,
            identifiers=IdentifiersBuilder(
                CV(
                    term=Namespace.KEGG_PATHWAY,
                    value=f(
                        'linked_pathway_term_accessions',
                        delimiter='||',
                        preserve_indices=True,
                    ),
                ),
                CV(
                    term=Namespace.NAME,
                    value=f(
                        'linked_pathway_names',
                        delimiter='||',
                        preserve_indices=True,
                    ),
                ),
            ),
            annotations=AnnotationsBuilder(),
            entity_annotations=AnnotationsBuilder(),
            predicate=slots.associated_with,
        ),
    ),
)
pathway_ontology_schema = OntologyBuilder(
    id='id',
    name='name',
    definition='definition',
    synonyms=f('synonyms', delimiter=';'),
    comments=f('comments', delimiter=';'),
    xrefs=f('xrefs', delimiter=';'),
    is_a=f('parent_ids', delimiter=';'),
)
pathway_ontology_terms_schema = ontology_entity_mapper(
    pathway_ontology_schema,
    ontology_id='kegg_pathways',
    entity_type=model.Pathway,
    identifier_type=Namespace.KEGG_PATHWAY,
)


class _MultiOpener:
    """Minimal opener whose .result is a dict of named text handles."""

    def __init__(self, result: dict) -> None:
        self.result = result


def _reaction_ids(list_reaction_handle) -> list[str]:
    """Return bare KEGG reaction IDs from a /list/reaction handle."""
    if hasattr(list_reaction_handle, 'seek'):
        list_reaction_handle.seek(0)
    reaction_ids: list[str] = []
    for line in list_reaction_handle:
        if isinstance(line, bytes):
            line = line.decode('utf-8', 'ignore')
        if not line.strip():
            continue
        reaction = line.split('\t', 1)[0].strip()
        if reaction.startswith('rn:'):
            reaction = reaction[3:]
        reaction_ids.append(reaction)
    if hasattr(list_reaction_handle, 'seek'):
        list_reaction_handle.seek(0)
    return reaction_ids


def _completed_kegg_entries(path) -> int:
    """Count completed KEGG flat-file entries in a combined cache file."""
    if not path.exists() or path.stat().st_size == 0:
        return 0
    count = 0
    with open(path, encoding='utf-8') as handle:
        for line in handle:
            if line.startswith('ENTRY'):
                count += 1
    return count


def _fetch_kegg_rest(url: str) -> str:
    """Fetch a KEGG REST URL through the shared download manager.

    The batched REST ``get`` fetches below accumulate many small responses into
    one combined cache file, so they read into memory (``dest=False`` → buffer)
    rather than one-file-per-URL. Routing them through the download manager —
    like every other download in this module — means they share its backend,
    retries and, crucially, its central CA-bundle handling (dlmachine defaults
    to ``certifi``). The former raw ``urllib.request`` path used OpenSSL's
    default trust store, which is empty on managed Python installs (e.g. the
    uv-managed interpreter the build runs on) and failed cert verification with
    ``CERTIFICATE_VERIFY_FAILED`` even though the KEGG certificate is valid.
    """
    from omnipath_resources.share.downloads import get_download_manager

    buffer = get_download_manager().download(url, dest=False)
    if buffer is None:
        raise RuntimeError(f'KEGG REST download returned no data: {url}')
    return buffer.getvalue().decode('utf-8')


@contextlib.contextmanager
def _shared_cache_lock(dest: str):
    """Serialize concurrent fetches of a shared KEGG flat-file cache.

    The reaction (``kegg_get_reaction.txt``) and reference-pathway-map
    (``kegg_get_pathway_maps.txt``) caches under ``kegg_shared/`` are shared by
    the ``reactions`` and ``pathways`` datasets, which the build stages
    concurrently (one worker per dataset). Both accumulate into ``<dest>.tmp``
    and then ``.replace(dest)``; without a lock the first ``replace`` pulls the
    tmp out from under the other worker, which then counts 0 entries and raises
    ``Incomplete KEGG cache``. An advisory ``flock`` on a sidecar lockfile makes
    the later workers wait, then fall through to the ``completed == expected``
    early-return (the cache is complete by the time they acquire the lock).
    """
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    lock_path = f'{dest}.lock'
    with open(lock_path, 'w') as lock_file:
        fcntl.flock(lock_file, fcntl.LOCK_EX)
        try:
            yield
        finally:
            fcntl.flock(lock_file, fcntl.LOCK_UN)


def _fetch_reaction_details(
    reaction_ids: list[str], dest: str, delay: float = _KEGG_REST_DELAY
) -> None:
    """Fetch KEGG reaction flat files in REST batches and write one combined file."""
    from pathlib import Path

    dest_path = Path(dest)
    tmp_path = dest_path.with_suffix(dest_path.suffix + '.tmp')
    expected = len(reaction_ids)
    with _shared_cache_lock(dest):
        completed = _completed_kegg_entries(dest_path)
        if completed == expected:
            return
        if completed and (not tmp_path.exists()):
            dest_path.replace(tmp_path)
        completed = _completed_kegg_entries(tmp_path)
        if completed > expected:
            tmp_path.unlink(missing_ok=True)
            completed = 0
        if completed % _KEGG_BATCH_SIZE:
            tmp_path.unlink(missing_ok=True)
            completed = 0
        mode = 'a' if completed else 'w'
        _log.info('[KEGG] fetching reaction entries %d/%d', completed, expected)
        with open(tmp_path, mode, encoding='utf-8') as out:
            for start in range(completed, expected, _KEGG_BATCH_SIZE):
                batch = reaction_ids[start : start + _KEGG_BATCH_SIZE]
                url = f'{_KEGG_REST}/get/{"+".join(batch)}'
                out.write(_fetch_kegg_rest(url))
                if delay:
                    time.sleep(delay)
                if (start + len(batch)) % 500 == 0 or start + len(
                    batch
                ) >= expected:
                    _log.info(
                        '[KEGG] fetched reaction entries %d/%d',
                        start + len(batch),
                        expected,
                    )
        if _completed_kegg_entries(tmp_path) != expected:
            raise RuntimeError(
                f'Incomplete KEGG reaction cache: {_completed_kegg_entries(tmp_path)}/{expected} entries'
            )
        tmp_path.replace(dest_path)


def _pathway_ids(list_pathway_handle) -> list[str]:
    """Return KEGG pathway IDs from a /list/pathway/{organism} handle."""
    if hasattr(list_pathway_handle, 'seek'):
        list_pathway_handle.seek(0)
    pathway_ids: list[str] = []
    for line in list_pathway_handle:
        if isinstance(line, bytes):
            line = line.decode('utf-8', 'ignore')
        if not line.strip():
            continue
        pathway = line.split('\t', 1)[0].strip()
        if pathway.startswith('path:'):
            pathway = pathway[5:]
        pathway_ids.append(pathway)
    if hasattr(list_pathway_handle, 'seek'):
        list_pathway_handle.seek(0)
    return pathway_ids


def _fetch_pathway_kgml(
    pathway_ids: list[str],
    dest_dir,
    *,
    force_refresh: bool = False,
    delay: float = _KEGG_REST_DELAY,
) -> None:
    """Fetch organism-specific KGML pathway files one by one."""
    dest_dir.mkdir(parents=True, exist_ok=True)
    for index, pathway_id in enumerate(pathway_ids, start=1):
        file_path = dest_dir / f'{pathway_id}.kgml'
        if (
            not force_refresh
            and file_path.exists()
            and (file_path.stat().st_size > 0)
        ):
            continue
        url = f'{_KEGG_REST}/get/{pathway_id}/kgml'
        try:
            file_path.write_text(_fetch_kegg_rest(url), encoding='utf-8')
        except Exception as exc:
            _log.warning(
                '[KEGG] failed to fetch KGML for %s: %s', pathway_id, exc
            )
        if delay:
            time.sleep(delay)
        if index % 50 == 0 or index == len(pathway_ids):
            _log.info(
                '[KEGG] fetched pathway KGML files %d/%d',
                index,
                len(pathway_ids),
            )


def _reference_map_ids_from_brite(path) -> list[str]:
    """Return reference ``mapNNNNN`` IDs listed in the KEGG pathway BRITE tree."""
    with open(path, encoding='utf-8') as handle:
        data = json.load(handle)
    map_ids: list[str] = []

    def walk(node: dict) -> None:
        name = str(node.get('name') or '').strip()
        parts = name.split(None, 1)
        if parts and parts[0].isdigit() and (len(parts[0]) == 5):
            map_ids.append(f'map{parts[0]}')
        for child in node.get('children') or []:
            walk(child)

    walk(data)
    return list(dict.fromkeys(map_ids))


def _fetch_pathway_map_details(
    map_ids: list[str], dest: str, delay: float = _KEGG_REST_DELAY
) -> None:
    """Fetch KEGG reference pathway flat files in REST batches."""
    from pathlib import Path

    dest_path = Path(dest)
    tmp_path = dest_path.with_suffix(dest_path.suffix + '.tmp')
    expected = len(map_ids)
    with _shared_cache_lock(dest):
        completed = _completed_kegg_entries(dest_path)
        if completed == expected:
            return
        if completed and (not tmp_path.exists()):
            dest_path.replace(tmp_path)
        completed = _completed_kegg_entries(tmp_path)
        if completed > expected or completed % _KEGG_BATCH_SIZE:
            tmp_path.unlink(missing_ok=True)
            completed = 0
        mode = 'a' if completed else 'w'
        _log.info(
            '[KEGG] fetching pathway map entries %d/%d', completed, expected
        )
        with open(tmp_path, mode, encoding='utf-8') as out:
            for start in range(completed, expected, _KEGG_BATCH_SIZE):
                batch = map_ids[start : start + _KEGG_BATCH_SIZE]
                url = f'{_KEGG_REST}/get/{"+".join(batch)}'
                out.write(_fetch_kegg_rest(url))
                if delay:
                    time.sleep(delay)
                if (start + len(batch)) % 100 == 0 or start + len(
                    batch
                ) >= expected:
                    _log.info(
                        '[KEGG] fetched pathway map entries %d/%d',
                        start + len(batch),
                        expected,
                    )
        if _completed_kegg_entries(tmp_path) != expected:
            raise RuntimeError(
                f'Incomplete KEGG pathway map cache: {_completed_kegg_entries(tmp_path)}/{expected} entries'
            )
        tmp_path.replace(dest_path)


def _download_kegg_pathway_ontology_files(
    organism_codes: Iterable[str], *, force_refresh: bool = False
) -> _MultiOpener:
    """Download only the KEGG files needed for the pathway ontology."""
    from pathlib import Path
    from omnipath_resources.share.downloads import _resolve_data_dir, get_download_manager

    organism_codes = tuple(dict.fromkeys(organism_codes))
    base_dir: Path = _resolve_data_dir()
    shared_dir = base_dir / _SHARED_SUBFOLDER
    shared_dir.mkdir(parents=True, exist_ok=True)
    dm = get_download_manager()
    brite_path = shared_dir / f'kegg_{_KEGG_PATHWAY_BRITE}.json'
    dm.download(
        f'{_KEGG_REST}/get/br:{_KEGG_PATHWAY_BRITE}/json', dest=str(brite_path)
    )
    map_ids = _reference_map_ids_from_brite(brite_path)
    map_details_path = shared_dir / 'kegg_get_pathway_maps.txt'
    if force_refresh or _completed_kegg_entries(map_details_path) != len(
        map_ids
    ):
        _fetch_pathway_map_details(map_ids, str(map_details_path))
    organism_list_pathways = {}
    for organism_code in organism_codes:
        data_dir = base_dir / f'kegg_{organism_code}'
        data_dir.mkdir(parents=True, exist_ok=True)
        file_path = data_dir / f'kegg_list_pathway_{organism_code}.tsv'
        dm.download(
            f'{_KEGG_REST}/list/pathway/{organism_code}', dest=str(file_path)
        )
        organism_list_pathways[organism_code] = open(
            file_path, encoding='utf-8'
        )
    return _MultiOpener(
        {
            'pathway_brite': open(brite_path, encoding='utf-8'),
            'get_pathway_maps': open(map_details_path, encoding='utf-8'),
            'organism_list_pathways': organism_list_pathways,
            'ontology_organism_codes': organism_codes,
        }
    )


def _download_kegg_files(
    organism_code: str, *, force_refresh: bool = False
) -> _MultiOpener:
    """
    Download KEGG REST endpoints needed for the reaction network
    and return a :class:`_MultiOpener` whose ``.result`` dict maps each
    endpoint key to an open text handle (cached by dlmachine).

    Organism-specific files are downloaded into
    ``<pypath_data_dir>/kegg_{organism_code}/``. Shared KEGG reaction and
    compound files are downloaded once into ``<pypath_data_dir>/kegg_shared/``.
    Files are opened directly with plain ``open()`` to avoid the cachedir
    ``Opener`` ``UnboundLocalError`` bug on plain TSV files.
    """
    from pathlib import Path
    from omnipath_resources.share.downloads import _resolve_data_dir, get_download_manager

    organism_urls = {
        'conv_uniprot': f'https://rest.kegg.jp/conv/uniprot/{organism_code}',
        'link_enzyme': f'https://rest.kegg.jp/link/enzyme/{organism_code}',
        'list_pathway': f'https://rest.kegg.jp/list/pathway/{organism_code}',
    }
    base_dir: Path = _resolve_data_dir()
    data_dir = base_dir / f'kegg_{organism_code}'
    shared_dir = base_dir / _SHARED_SUBFOLDER
    data_dir.mkdir(parents=True, exist_ok=True)
    shared_dir.mkdir(parents=True, exist_ok=True)
    dm = get_download_manager()
    result: dict = {}
    for key, url in organism_urls.items():
        filename = f'kegg_{key}_{organism_code}.tsv'
        file_path = data_dir / filename
        _log.debug('[KEGG] %s → %s', key, file_path)
        dm.download(url, dest=str(file_path))
        result[key] = open(file_path, encoding='utf-8')
    for key, url in _SHARED_URLS.items():
        file_path = shared_dir / f'kegg_{key}.tsv'
        _log.debug('[KEGG] %s → %s', key, file_path)
        dm.download(url, dest=str(file_path))
        result[key] = open(file_path, encoding='utf-8')
    details_path = shared_dir / 'kegg_get_reaction.txt'
    reaction_ids = _reaction_ids(result['list_reaction'])
    if force_refresh or _completed_kegg_entries(details_path) != len(
        reaction_ids
    ):
        _log.info(
            '[KEGG] fetching %d reaction flat-file entries', len(reaction_ids)
        )
        _fetch_reaction_details(reaction_ids, str(details_path))
    result['get_reaction'] = open(details_path, encoding='utf-8')
    kgml_dir = data_dir / 'kgml'
    pathway_ids = _pathway_ids(result['list_pathway'])
    _log.info('[KEGG] ensuring %d pathway KGML files', len(pathway_ids))
    _fetch_pathway_kgml(pathway_ids, kgml_dir, force_refresh=force_refresh)
    result['kgml_pathways'] = {
        pathway_id: open(kgml_dir / f'{pathway_id}.kgml', encoding='utf-8')
        for pathway_id in pathway_ids
        if (kgml_dir / f'{pathway_id}.kgml').exists()
    }
    return _MultiOpener(result)


class _KeggDataset:
    """Minimal dataset whose raw() downloads KEGG REST files and yields rows."""

    def __init__(
        self,
        organism_codes: str | int | Iterable[str | int] | None,
        data_type: str,
    ) -> None:
        self._orgs = _kegg_organism_codes(organism_codes)
        self._data_type = data_type

    def raw(self, **kwargs):
        from omnipath_resources.inputs_v2.parsers.kegg import _raw

        organism_codes = _kegg_organism_codes(
            kwargs.pop('organism', self._orgs)
        )
        if self._data_type == 'pathway_terms':
            opener = _download_kegg_pathway_ontology_files(
                organism_codes,
                force_refresh=bool(kwargs.get('force_refresh', False)),
            )
            yield from _raw(
                opener,
                data_type=self._data_type,
                organism='ontology:' + ','.join(organism_codes),
                **kwargs,
            )
            return
        for organism in organism_codes:
            opener = _download_kegg_files(
                organism, force_refresh=bool(kwargs.get('force_refresh', False))
            )
            yield from _raw(
                opener, data_type=self._data_type, organism=organism, **kwargs
            )


class _KeggResource:
    """Minimal Resource wrapper with KEGG reaction, pathway and ontology datasets."""

    def __init__(
        self, organism_codes: str | int | Iterable[str | int] | None
    ) -> None:
        self.reactions = _KeggDataset(organism_codes, 'reactions')
        self.pathways = _KeggDataset(organism_codes, 'pathways')
        self.pathway_ontology = _KeggDataset(organism_codes, 'pathway_terms')


def make_kegg_resource(
    organism_code: str | int | Iterable[str | int] | None = None,
) -> _KeggResource:
    """
    Return a KEGG resource configured for one or more KEGG organisms.

    Downloads KEGG REST endpoints for organism-specific gene mappings,
    shared compound cross-references, and batched reaction flat files via the
    dlmachine cache infrastructure. Organism-specific files are stored under
    ``kegg_{organism_code}/`` and shared files under ``kegg_shared/`` in the
    omnipath-resources data directory.

    Args:
        organism_code: KEGG organism code, NCBI taxonomy ID, iterable of either,
            ``'all'``, or ``None``. ``None`` and ``'all'`` load all configured
            organism codes. Use :func:`kegg_organism_code` to convert an NCBI
            taxonomy ID explicitly.

    Returns:
        Object with ``reactions`` and ``pathways`` attributes whose ``raw()``
        methods yield flat rows ready for conversion to entities.
    """
    return _KeggResource(organism_code)


def _default_raw(data_type: str, opener=None, **kwargs):
    from omnipath_resources.inputs_v2.parsers.kegg import _raw

    requested_organism = kwargs.pop('organism', None)
    if opener is None:
        organism_codes = _kegg_organism_codes(requested_organism)
        for organism in organism_codes:
            organism_opener = _download_kegg_files(
                organism, force_refresh=bool(kwargs.get('force_refresh', False))
            )
            yield from _raw(
                organism_opener,
                data_type=data_type,
                organism=organism,
                **kwargs,
            )
        return
    organism_codes = _kegg_organism_codes(requested_organism or 'mmu')
    if len(organism_codes) != 1:
        raise ValueError(
            'A single organism must be specified when passing opener.'
        )
    yield from _raw(
        opener, data_type=data_type, organism=organism_codes[0], **kwargs
    )


def _default_reactions_raw(opener=None, **kwargs):
    yield from _default_raw('reactions', opener=opener, **kwargs)


def _default_pathways_raw(opener=None, **kwargs):
    yield from _default_raw('pathways', opener=opener, **kwargs)


def _default_pathway_terms_raw(opener=None, **kwargs):
    from omnipath_resources.inputs_v2.parsers.kegg import _raw

    requested_organism = kwargs.pop('organism', None)
    organism_codes = _kegg_organism_codes(requested_organism)
    if opener is None:
        opener = _download_kegg_pathway_ontology_files(
            organism_codes,
            force_refresh=bool(kwargs.get('force_refresh', False)),
        )
    yield from _raw(
        opener,
        data_type='pathway_terms',
        organism='ontology:' + ','.join(organism_codes),
        **kwargs,
    )


if (
    config is not None
    and reactions_schema is not None
    and (pathways_schema is not None)
    and (pathway_ontology_terms_schema is not None)
):
    resource = Resource(
        config,
        reactions=Dataset(
            download=None,
            mapper=reactions_schema,
            raw_parser=_default_reactions_raw,
        ),
        pathways=Dataset(
            download=None,
            mapper=pathways_schema,
            raw_parser=_default_pathways_raw,
        ),
        pathway_ontology=Dataset(
            download=None,
            mapper=pathway_ontology_terms_schema,
            raw_parser=_default_pathway_terms_raw,
        ),
    )
else:
    resource = None
