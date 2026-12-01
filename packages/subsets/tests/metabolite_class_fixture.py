"""
One small release for the metabolite class product, written straight to Parquet.

Each entity stands for one case of the rules: cortisol in HMDB and its 17S stereoisomer in
KEGG, lactate in HMDB and its charged form in a Rhea reaction, a ChEMBL compound that no
source claims and one that only cross-references HMDB, a native fallback and a lipid
without a structure, a molecule only a reaction knows, and one that only the ChEBI
metabolite role claims. Entity keys are readable names.

The drugs test the exclusion by ChEMBL clinical phase: sunitinib, which only HMDB claims;
cortisol, which ChEBI also calls a metabolite; tamoxifen, whose citrate in ChEMBL carries
the phase; estradiol, whose ion ChEBI calls a metabolite; methotrexate, which only a
reaction claims; an HMDB molecule at phase 1 exactly; and three HMDB molecules whose
phase does not count (0.5, -1 and a value that is not a number).

Step 2 of the filter reads the ChEBI role "application": atrazine has only the role
"herbicide", two levels below it (herbicide, pesticide, application); caffeine has
"pesticide" and "human metabolite".
"""

from __future__ import annotations

from pathlib import Path

from parquet_release import entity_row, relation_row, write_resources

CORTISOL_KEY = 'JYGXADMDTFJGBT-VWUMJDOOSA-N'
CORTISOL_17S_KEY = 'JYGXADMDTFJGBT-CZFMHFDVSA-N'
LACTATE_KEY = 'JVTAAEKCZFNVCJ-UHFFFAOYSA-N'
LACTATE_ION_KEY = 'JVTAAEKCZFNVCJ-UHFFFAOYSA-M'
PYRUVATE_KEY = 'LCTONWCANYUPML-UHFFFAOYSA-N'
MENTHOL_KEY = 'NOOLISFMXDJSKH-UHFFFAOYSA-N'
COMPOUND_KEY = 'AAAAAAAAAAAAAA-UHFFFAOYSA-N'
XREF_KEY = 'BBBBBBBBBBBBBB-UHFFFAOYSA-N'
SUNITINIB_KEY = 'WINHZLLDWRZWRT-ATVHPVEESA-N'
TAMOXIFEN_KEY = 'NKANXQFJJICGDU-QPLCGJKRSA-N'
TAMOXIFEN_CITRATE_KEY = 'NKANXQFJJICGDU-QPLCGJKRSA-M'
ESTRADIOL_KEY = 'VOXZDWNPVJITMN-ZBRFXRBCSA-N'
ESTRADIOL_ION_KEY = 'VOXZDWNPVJITMN-ZBRFXRBCSA-M'
METHOTREXATE_KEY = 'FBOZXECLQNJBKD-ZDUSSCGKSA-N'
EARLY_PHASE_KEY = 'CCCCCCCCCCCCCC-UHFFFAOYSA-N'
UNKNOWN_PHASE_KEY = 'DDDDDDDDDDDDDD-UHFFFAOYSA-N'
PHASE_ONE_KEY = 'EEEEEEEEEEEEEE-UHFFFAOYSA-N'
TEXT_PHASE_KEY = 'FFFFFFFFFFFFFF-UHFFFAOYSA-N'
ATRAZINE_KEY = 'MXWJVTOOROXGIU-UHFFFAOYSA-N'
CAFFEINE_KEY = 'RYYVLZVUVIJVGH-UHFFFAOYSA-N'

CHEMICAL = 'chemical_entity'


def _molecule(key, inchikey, label, identifiers = ()):
    """
    A chemical identified by its InChIKey, in the connectivity group of that key.
    """

    return entity_row(
        key,
        CHEMICAL,
        'inchikey',
        inchikey,
        label,
        [
            ('inchikey', inchikey, True),
            *((ns, value, False) for ns, value in identifiers),
        ],
        inchikey,
    )


def _hmdb_record(entity, own):
    """
    The entity as HMDB states it: ``own`` is the record's accession, and the other HMDB
    accessions are the ones the resolver attached from other records.
    """

    for item in entity['identifiers']:

        if item['ns'] == 'hmdb':

            item['source'] = 'hmdb' if item['id'] == own else 'resolver'

    return entity


def _phase(entity, phase):
    """
    The entity with the ChEMBL annotation of its highest clinical phase.
    """

    entity['annotations'] = [{'term': 'chembl:max_phase', 'value': phase}]

    return entity


def _term(key, namespace, identifier, label, entity_type = CHEMICAL):
    """
    An entity without a structure key.
    """

    return entity_row(
        key,
        entity_type,
        namespace,
        identifier,
        label,
        [(namespace, identifier, True)],
    )


def _relation(number, source, subject, predicate, obj, *, kind = 'relation', **types):
    """
    A relation of ``source``, keyed by the source and a number.
    """

    return relation_row(
        f'{source}:{number}',
        subject,
        predicate,
        obj,
        kind = kind,
        source = source,
        **types
    )


def resources() -> dict:
    """
    The entities and relations of each resource of the release.
    """

    cortisol_ids = [
        ('hmdb', 'HMDB00063'),
        ('hmdb', 'HMDB0000063'),
        ('chebi', 'CHEBI:17650'),
    ]
    reaction = {'subject_type': 'molecular_activity', 'object_type': CHEMICAL}
    ontology = {'kind': 'ontology', 'subject_type': CHEMICAL, 'object_type': CHEMICAL}
    protein = {'object_type': 'protein'}

    return {
        'hmdb': (
            [
                _hmdb_record(
                    _molecule(
                        'cortisol',
                        CORTISOL_KEY,
                        'Cortisol',
                        [*cortisol_ids, ('hmdb', 'HMDB0000001')],
                    ),
                    own = 'HMDB0000063',
                ),
                _molecule(
                    'lactate',
                    LACTATE_KEY,
                    'L-Lactic acid',
                    [('hmdb', 'HMDB0000190')],
                ),
                _term('lipid', 'goslin', 'PC 34:1', 'PC(34:1)'),
                _molecule('sunitinib', SUNITINIB_KEY, 'Sunitinib'),
                _molecule('tamoxifen', TAMOXIFEN_KEY, 'Tamoxifen'),
                _molecule('estradiol', ESTRADIOL_KEY, 'Estradiol'),
                _molecule('early_phase', EARLY_PHASE_KEY, 'Early phase compound'),
                _molecule('unknown_phase', UNKNOWN_PHASE_KEY, 'Unknown phase compound'),
                _molecule('phase_one', PHASE_ONE_KEY, 'Phase one compound'),
                _molecule('text_phase', TEXT_PHASE_KEY, 'Text phase compound'),
                _molecule('atrazine', ATRAZINE_KEY, 'Atrazine'),
                _molecule('caffeine', CAFFEINE_KEY, 'Caffeine'),
                # HMDB's own disease terms are not chemicals and are not claimed.
                _term('hmdb_disease', 'hmdb_disease', 'D1', 'A disease', 'ontology_class'),
            ],
            [],
        ),
        'chebi': (
            [
                _molecule(
                    'cortisol',
                    CORTISOL_KEY,
                    '11beta,17alpha,21-trihydroxypregn-4-ene-3,20-dione',
                    cortisol_ids,
                ),
                _molecule('menthol', MENTHOL_KEY, 'menthol'),
                _molecule('estradiol_ion', ESTRADIOL_ION_KEY, 'estradiol(1-)'),
                _term('role_metabolite', 'chebi', 'CHEBI:25212', 'metabolite'),
                _term('role_human_metabolite', 'chebi', 'CHEBI:77746', 'human metabolite'),
                _molecule('atrazine', ATRAZINE_KEY, 'atrazine'),
                _molecule('caffeine', CAFFEINE_KEY, 'caffeine'),
                _term('role_application', 'chebi', 'CHEBI:33232', 'application'),
                _term('role_pesticide', 'chebi', 'CHEBI:25944', 'pesticide'),
                _term('role_herbicide', 'chebi', 'CHEBI:24527', 'herbicide'),
            ],
            [
                _relation(
                    1,
                    'chebi',
                    'role_human_metabolite',
                    'subclass_of',
                    'role_metabolite',
                    **ontology
                ),
                _relation(
                    2,
                    'chebi',
                    'menthol',
                    'has_chemical_role',
                    'role_human_metabolite',
                    **ontology
                ),
                _relation(
                    3,
                    'chebi',
                    'cortisol',
                    'has_chemical_role',
                    'role_metabolite',
                    **ontology
                ),
                _relation(
                    4,
                    'chebi',
                    'estradiol_ion',
                    'has_chemical_role',
                    'role_human_metabolite',
                    **ontology
                ),
                _relation(
                    5,
                    'chebi',
                    'role_pesticide',
                    'subclass_of',
                    'role_application',
                    **ontology
                ),
                _relation(6, 'chebi', 'atrazine', 'has_chemical_role', 'role_herbicide', **ontology),
                _relation(
                    9,
                    'chebi',
                    'role_herbicide',
                    'subclass_of',
                    'role_pesticide',
                    **ontology
                ),
                _relation(7, 'chebi', 'caffeine', 'has_chemical_role', 'role_pesticide', **ontology),
                _relation(
                    8,
                    'chebi',
                    'caffeine',
                    'has_chemical_role',
                    'role_human_metabolite',
                    **ontology
                ),
            ],
        ),
        'kegg': (
            [_molecule('cortisol_17s', CORTISOL_17S_KEY, 'Cortisol (17S)')],
            [],
        ),
        'rhea': (
            [
                _molecule('lactate_ion', LACTATE_ION_KEY, '(S)-lactate'),
                _molecule('pyruvate', PYRUVATE_KEY, 'pyruvate'),
                _molecule('methotrexate', METHOTREXATE_KEY, 'methotrexate'),
                _term(
                    'rhea_reaction',
                    'rhea',
                    'RHEA:1',
                    'lactate dehydrogenase',
                    'molecular_activity',
                ),
            ],
            [
                _relation(1, 'rhea', 'rhea_reaction', 'has_input', 'pyruvate', **reaction),
                _relation(2, 'rhea', 'rhea_reaction', 'has_output', 'lactate_ion', **reaction),
                _relation(3, 'rhea', 'rhea_reaction', 'has_input', 'methotrexate', **reaction),
            ],
        ),
        'metatlas': (
            [
                # Resolution abstained: a native fallback with no structure key.
                _term('fallback', 'chebi', 'CHEBI:99999', 'unresolved metabolite'),
                _term(
                    'metatlas_reaction',
                    'metatlas',
                    'MAR1',
                    'a reaction',
                    'molecular_activity',
                ),
            ],
            [
                _relation(
                    1,
                    'metatlas',
                    'metatlas_reaction',
                    'has_input',
                    'fallback',
                    **reaction
                ),
            ],
        ),
        'chembl': (
            [
                _molecule('screening_compound', COMPOUND_KEY, 'CHEMBL1'),
                # Another resource's cross-reference to HMDB does not make an HMDB molecule.
                _molecule('xref_compound', XREF_KEY, 'CHEMBL2', [('hmdb', 'HMDB0099999')]),
                # Clinical phases: 4 is approved, 1 to 3 are trials in people, 0.5 is early
                # phase 1 and -1 unknown.
                _phase(_molecule('cortisol', CORTISOL_KEY, 'HYDROCORTISONE'), '4.0'),
                _phase(_molecule('sunitinib', SUNITINIB_KEY, 'SUNITINIB'), '4.0'),
                _phase(
                    _molecule('tamoxifen_citrate', TAMOXIFEN_CITRATE_KEY, 'TAMOXIFEN CITRATE'),
                    '2.0',
                ),
                _phase(_molecule('estradiol', ESTRADIOL_KEY, 'ESTRADIOL'), '4.0'),
                _phase(_molecule('methotrexate', METHOTREXATE_KEY, 'METHOTREXATE'), '4.0'),
                _phase(_molecule('early_phase', EARLY_PHASE_KEY, 'CHEMBL3'), '0.5'),
                _phase(_molecule('unknown_phase', UNKNOWN_PHASE_KEY, 'CHEMBL4'), '-1.0'),
                _phase(_molecule('phase_one', PHASE_ONE_KEY, 'CHEMBL5'), '1'),
                _phase(_molecule('text_phase', TEXT_PHASE_KEY, 'CHEMBL6'), 'unknown'),
                _term('receptor', 'uniprot', 'P04150', 'NR3C1', 'protein'),
            ],
            [
                _relation(1, 'chembl', 'cortisol', 'interacts_with', 'receptor', **protein),
                _relation(
                    2,
                    'chembl',
                    'screening_compound',
                    'interacts_with',
                    'receptor',
                    **protein
                ),
            ],
        ),
        # A resource that sorts before ChEBI gives the release label of menthol.
        'bindingdb': (
            [_molecule('menthol', MENTHOL_KEY, 'MENTHOL (BindingDB)')],
            [],
        ),
    }


ALL_SIGNALS = """\
classes:
  - {name: hmdb,              precedence: 1}
  - {name: chebi_role,        precedence: 2}
  - {name: metabolic_network, precedence: 3}
  - {name: none,              precedence: 4}
default: none
sources:
  - {resource: hmdb, priority: 1, class: hmdb}
  - {chebi_role_root: 'CHEBI:25212', priority: 2, class: chebi_role}
  - {predicates: [has_input, has_output], priority: 3, class: metabolic_network,
     resources: [kegg, rhea, recon3d, metatlas]}
exclude:
  - {chembl_min_phase: 1, from: [hmdb, metabolic_network], unless: [chebi_role]}
"""


# Step 2 of the non-metabolite filter, after step 1.
STEP_TWO = ALL_SIGNALS + """\
  - {chebi_role_root: 'CHEBI:33232', from: [hmdb, metabolic_network], unless: [chebi_role]}
"""


def write_release(root: Path, version: str = '2026.11') -> str:
    """
    Write the release under ``root``.

    Args:
        root: The data root.
        version: The version of the release.

    Returns:
        The version of the release.
    """

    return write_resources(root, resources(), version)


def write_rules(directory: Path, text: str = ALL_SIGNALS) -> Path:
    """
    Write a rule file into ``directory``; returns its path.
    """

    path = Path(directory) / 'metabolite_class.yaml'
    path.write_text(text)

    return path
