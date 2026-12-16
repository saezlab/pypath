"""
Parse IntAct data and emit Entity records.

This module converts IntAct MITAB data into Entity records using the schema
defined in omnipath_resources.internals.silver_schema.

It downloads a full IntAct database with interactions between different organisms. 
This is a big file (1.3 GB), remeber to change memory limits when running omnipath-build
"""

from __future__ import annotations

from biolink_model.datamodel import model
from biolink_model.datamodel.model import slots
from omnipath_core.naming import Namespace
from omnipath_core.resource_metadata import Content, KnowledgeOrigin

import csv
import re

from omnipath_resources.internals.cv_terms import (
    LicenseCV,
    OntologyCv,
    UpdateCategoryCV,
    ResourceCv,
)
from omnipath_resources.internals.tabular_builder import (
    AnnotationsBuilder,
    CV,
    EntityBuilder,
    FieldConfig,
    IdentifiersBuilder,
    RelationBuilder,
)
from omnipath_resources.inputs_v2.base import Dataset, Download, Resource, ResourceConfig
from omnipath_resources.inputs_v2._molecular_forms import mitab_participant_form
from omnipath_core.biolink import entity_type as biolink_entity_type


_IDENTIFIER_CV_MAPPING = {
    'bind smid': Namespace.BIND,
    'cas registry number': Namespace.CAS,
    'chebi': Namespace.CHEBI,
    'chembl': Namespace.CHEMBL,
    'chembl compound': Namespace.CHEMBL,
    'chembl internal id': Namespace.CHEMBL_INTERNAL_ID,
    'ddbj/embl/genbank': Namespace.GENBANK,
    'dip': Namespace.DIP,
    'ensembl': Namespace.ENSEMBL,
    'ensemblgenomes': Namespace.ENSEMBL_GENOMES,
    'entrezgene/locuslink': Namespace.ENTREZ,
    'flybase': Namespace.FLYBASE,
    'genbank identifier': Namespace.GENBANK,
    'genbank_nucl_gi': Namespace.GENBANK_GI,
    'genbank_protein_gi': Namespace.GENBANK_GI,
    'hgnc': Namespace.HGNC,
    'genesymbol': Namespace.GENESYMBOL,
    'imex': Namespace.IMEX,
    'intact': Namespace.INTACT,
    'ipi': Namespace.IPI,
    'mint': Namespace.MINT,
    'mirbase': Namespace.MIRBASE,
    'psi-mi': Namespace.MI,
    'refseq': Namespace.REFSEQ,
    'rfam': Namespace.RFAM,
    'rnacentral': Namespace.RNACENTRAL,
    'uniparc': Namespace.UNIPARC,
    'uniprotkb': Namespace.UNIPROT,
}

_INTERACTOR_TYPE_MAPPING = {
    'MI:0326': model.Protein,
    'MI:0314': model.MacromolecularComplex,
    'MI:0328': model.ChemicalEntity,
    'MI:0320': model.RNAProduct,
    'MI:0250': model.Gene,
    'MI:0681': model.NucleicAcidEntity,
    'MI:0318': model.NucleicAcidEntity,
    'MI:0317': model.MolecularEntity,
}

# PSI-MI participant attributes without a Biolink slot; values are MI terms.
_BIOLOGICAL_ROLE = 'psi_mi:biological_role'
_EXPERIMENTAL_ROLE = 'psi_mi:experimental_role'
_IDENTIFICATION_METHOD = 'psi_mi:participant_identification_method'
_PARTICIPANT_FEATURE = 'psi_mi:participant_feature'
_UNSPECIFIED_ROLE = 'MI:0499'
# MITAB 2.7 feature ranges: n-n/c-c are terminal, ?-? is undetermined.
_FEATURE_RE = re.compile(r'((?:MOD|MI):\d+|[^:]+):([^(]*)(?:\((.*)\))?')
_RANGE_LABELS = {'n-n': 'N-terminal', 'c-c': 'C-terminal'}
# Source feature record IDs, and the feature type's own PSI-MI accession.
_FEATURE_ACCESSION_RE = re.compile(r'(?:EBI-|MINT-|MI:)\d+')
_ENSEMBL_RE = re.compile(r'^ENS[A-Z0-9]*\d+(?:\.\d+)?$')
_REFSEQ_RE = re.compile(r'^[A-Z]{2}_[0-9]+(?:\.\d+)?$')


f = FieldConfig(
    extract={
        'prefix_lower': [r'^([^:]+):', str.lower],
        'value': r'^[^:]+:([^|"]+)',
        'mi': r'(MI:\d+)',
        # Tax fields can look like:
        # taxid:9606(human)|taxid:9606(Homo sapiens)
        # Extract the first signed integer appearing in the field.
        'tax': r'(-?\d+)',
        'pubmed': r'(?i)pubmed:(\d+)',
        'intact': r'intact:([^|"]+)',
    },
    map={
        'identifier_cv': _IDENTIFIER_CV_MAPPING,
    },
    delimiter='|',
)



def _mitab_items(value) -> list[str]:
    """The '|'-separated items of a MITAB cell; '-' is none."""
    return [item for item in str(value or '').split('|') if item and item != '-']

def _normalize_identifier_prefix(prefix: str, value: str) -> str | None:
    prefix = prefix.lower()
    value = value.strip().strip('"')
    if value.startswith('MINT-') and prefix in {'intact', 'psi-mi'}:
        return 'mint'
    if prefix == 'intact' and not (
        value.startswith('EBI-') or value.startswith('IM-')
    ):
        return None
    if (
        prefix == 'hgnc'
        and not value.isdigit()
        and not value.upper().startswith('HGNC:')
    ):
        return 'genesymbol'
    return prefix


def _parse_identifier_pairs(raw: object) -> list[tuple[object, str]]:
    if raw is None:
        return []
    text = str(raw).strip()
    if not text or text == '-':
        return []
    pairs: list[tuple[object, str]] = []
    for item in text.split('|'):
        item = item.strip().strip('"')
        if not item or ':' not in item:
            continue
        prefix, value = item.split(':', 1)
        value = value.strip().strip('"')
        prefix = _normalize_identifier_prefix(prefix, value)
        if prefix is None:
            continue
        if prefix == 'uniprotkb' and '-PRO_' in value:
            value = value.split('-PRO_', 1)[0]
        if prefix == 'chebi':
            match = re.fullmatch(
                r'(?:CHEBI:)?(\d+)', value, flags=re.IGNORECASE
            )
            value = match.group(1) if match else None
        if prefix == 'chembl' and value.upper().startswith('CHEMBL'):
            value = f'CHEMBL{value[len("CHEMBL") :]}'
        if prefix == 'chembl compound' and value.isdigit():
            prefix = 'chembl internal id'
        if prefix == 'refseq' and not _REFSEQ_RE.fullmatch(value):
            continue
        if prefix == 'entrezgene/locuslink' and not value.isdigit():
            continue
        if prefix == 'ensembl' and not _ENSEMBL_RE.fullmatch(value):
            continue
        if (
            prefix in {'genbank_nucl_gi', 'genbank_protein_gi'}
            and not value.isdigit()
        ):
            continue
        mapped = _IDENTIFIER_CV_MAPPING.get(prefix)
        if mapped is not None and value and value != '-':
            pairs.append((mapped, value))
    return pairs


def parsed_identifier_terms(column_name: str):
    return lambda row: [
        term for term, _ in _parse_identifier_pairs(row.get(column_name))
    ]


def parsed_identifier_values(column_name: str):
    return lambda row: [
        value for _, value in _parse_identifier_pairs(row.get(column_name))
    ]


def _interactor_entity_type(suffix: str):
    column = f'Type(s) interactor {suffix}'

    def _value(row: dict[str, object]) -> type:
        match = re.search('(MI:\\d+)', str(row.get(column) or ''))
        if match:
            return _INTERACTOR_TYPE_MAPPING.get(
                match.group(1), model.PhysicalEntity
            )
        return model.PhysicalEntity

    return _value


def _specified_role(value: str) -> str | None:
    return None if value == _UNSPECIFIED_ROLE else value


def _intact_raw(opener, **_kwargs: object):
    if not opener or not opener.result:
        return
    reader = csv.DictReader(opener.result['intact.txt'], delimiter='\t')
    yield from reader


config = ResourceConfig(
    id=ResourceCv.INTACT,
    name='IntAct',
    url='https://www.ebi.ac.uk/intact/',
    license=LicenseCV.CC_BY_4_0,
    update_category=UpdateCategoryCV.REGULAR,
    pubmed='34761267',
    annotation_ontologies=(OntologyCv.PSI_MI,),
    content=(Content.PHYSICAL_INTERACTIONS,),
    knowledge_origin=(KnowledgeOrigin.EXPERIMENTAL, KnowledgeOrigin.LITERATURE_CURATED),
    summary='Experimentally supported molecular interactions from IntAct.',
    description=(
        'IntAct provides a freely available, open source database system '
        'and analysis tools for molecular interaction data. All interactions '
        'are derived from literature curation or direct user submissions and '
        'are freely available in PSI-MITAB format. The database includes '
        'protein-protein, protein-small molecule and protein-nucleic acid '
        'interactions with detailed experimental evidence.'
    ),
)


def intact_predicate(row):
    # MITAB describes an interaction; arbitrary PSI-MI types are preserved below.
    return slots.interacts_with


def _participant_form(suffix: str):
    return lambda row: mitab_participant_form(
        row,
        suffix,
        entity_type=biolink_entity_type(_interactor_entity_type(suffix)(row)),
    )


def _feature_label(feature: str) -> str:
    """Readable MITAB 2.7 ``type:range,range(text)`` participant feature."""
    match = _FEATURE_RE.fullmatch(feature)
    if not match:
        return feature
    term, ranges, text = match.groups()
    positions = []
    for value in map(str.strip, ranges.split(',')):
        start, _, end = value.partition('-')
        if value in _RANGE_LABELS:
            positions.append(_RANGE_LABELS[value])
        elif value != '?-?':
            positions.append(start if start == end else value)
    text = (text or '').strip().strip('"')
    details = [', '.join(positions)] if positions else []
    if text and not _FEATURE_ACCESSION_RE.fullmatch(text):
        details.append(text)
    return f'{term} ({"; ".join(details)})' if details else term


def _participant_features(suffix: str):
    """Features the participant's molecular form does not already describe."""
    form = _participant_form(suffix)

    def _value(row: dict[str, object]) -> list[str]:
        participant_form = form(row) or {}
        described = {
            item['description']
            for key in ('modifications', 'variants', 'regions')
            for item in participant_form.get(key) or []
        }
        features = str(row.get(f'Feature(s) interactor {suffix}') or '')
        return [
            _feature_label(feature)
            for feature in map(str.strip, features.split('|'))
            if feature and feature != '-' and feature not in described
        ]

    return _value


def _participant_annotations(suffix: str) -> AnnotationsBuilder:
    return AnnotationsBuilder(
        CV(term=_PARTICIPANT_FEATURE, value=_participant_features(suffix)),
        CV(
            term=slots.in_taxon,
            value=f(
                f'Taxid interactor {suffix}',
                extract='tax',
                transform=lambda v: 'NCBITaxon:'
                + str(v).removeprefix('NCBITaxon:')
                if str(v).removeprefix('NCBITaxon:').isdigit()
                and int(str(v).removeprefix('NCBITaxon:')) > 0
                else None,
            ),
        ),
        CV(
            term=_BIOLOGICAL_ROLE,
            value=f(
                f'Biological role(s) interactor {suffix}',
                extract='mi',
                transform=_specified_role,
            ),
        ),
        CV(
            term=_EXPERIMENTAL_ROLE,
            value=f(
                f'Experimental role(s) interactor {suffix}',
                extract='mi',
                transform=_specified_role,
            ),
        ),
        # MITAB uses 0 for an unknown stoichiometry.
        CV(
            term=slots.stoichiometry,
            value=f(
                f'Stoichiometry(s) interactor {suffix}',
                transform=lambda v: None if v == '0' else v,
            ),
        ),
        CV(
            term=_IDENTIFICATION_METHOD,
            value=f(f'Identification method participant {suffix}', extract='mi'),
        ),
    )


interactor_a_builder = EntityBuilder(
    entity_type=_interactor_entity_type('A'),
    molecular_form=_participant_form('A'),
    identifiers=IdentifiersBuilder(
        CV(
            term=parsed_identifier_terms('#ID(s) interactor A'),
            value=parsed_identifier_values('#ID(s) interactor A'),
        ),
        CV(
            term=parsed_identifier_terms('Alt. ID(s) interactor A'),
            value=parsed_identifier_values('Alt. ID(s) interactor A'),
        ),
    ),
    annotations=_participant_annotations('A'),
)

interactor_b_builder = EntityBuilder(
    entity_type=_interactor_entity_type('B'),
    molecular_form=_participant_form('B'),
    identifiers=IdentifiersBuilder(
        CV(
            term=parsed_identifier_terms('ID(s) interactor B'),
            value=parsed_identifier_values('ID(s) interactor B'),
        ),
        CV(
            term=parsed_identifier_terms('Alt. ID(s) interactor B'),
            value=parsed_identifier_values('Alt. ID(s) interactor B'),
        ),
    ),
    annotations=_participant_annotations('B'),
)

interactions_schema = RelationBuilder(
    subject=interactor_a_builder,
    predicate=intact_predicate,
    object=interactor_b_builder,
    identifiers=IdentifiersBuilder(
        CV(
            term=Namespace.INTACT,
            value=f('Interaction identifier(s)', extract='intact'),
        )
    ),
    annotations=AnnotationsBuilder(
        CV(
            term=slots.intact_confidence_value,
            value=f(
                'Confidence value(s)',
                extract=r'(?:^|\|)intact-miscore:([0-9.]+)',
            ),
        ),
        CV(
            term=slots.original_predicate,
            value=f('Interaction type(s)', extract='mi'),
        ),
        CV(
            term=slots.has_evidence_of_type,
            value=f('Interaction detection method(s)', extract='mi'),
        ),
        CV(
            term=slots.supporting_data_source,
            value=f('Source database(s)', extract='mi'),
        ),
        # How the interaction was read from a complex (spoke, matrix), as the
        # MI accession; the parameters ("kd:3.3x10^-6(molar)") and the
        # curators' annotations ("curation depth:imex curation") as written.
        CV(
            term='psi_mi:expansion_method',
            value=f('Expansion method(s)', extract='mi'),
        ),
        CV(
            term='psi_mi:interaction_parameter',
            value=lambda row: _mitab_items(row.get('Interaction parameter(s)')),
        ),
        CV(
            term='psi_mi:interaction_annotation',
            value=lambda row: _mitab_items(row.get('Interaction annotation(s)')),
        ),
        CV(
            term=slots.publications,
            value=f(
                'Publication Identifier(s)',
                extract='pubmed',
                transform=lambda v: 'PMID:' + str(v).removeprefix('PMID:')
                if str(v).removeprefix('PMID:').isdigit()
                and int(str(v).removeprefix('PMID:')) > 0
                else None,
            ),
        ),
        CV(
            term=slots.in_taxon,
            value=f(
                'Host organism(s)',
                extract='tax',
                transform=lambda v: 'NCBITaxon:'
                + str(v).removeprefix('NCBITaxon:')
                if str(v).removeprefix('NCBITaxon:').isdigit()
                and int(str(v).removeprefix('NCBITaxon:')) > 0
                else None,
            ),
        ),
    ),
)

resource = Resource(
    config,
    interactions=Dataset(
        download=Download(
            url='https://ftp.ebi.ac.uk/pub/databases/intact/current/psimitab/intact.zip',
            filename='intact.zip',
            subfolder='intact',
            large=True,
            ext='zip',
            needed=['intact.txt'],
        ),
        mapper=interactions_schema,
        raw_parser=_intact_raw,
    ),
)

#The full intact.zip consists of intact.txt and intact_negative.txt. intact.txt is of the main interest.
#We could only explictly donwload intact.txt from the ftp. But kept the zip formula as it was. 
