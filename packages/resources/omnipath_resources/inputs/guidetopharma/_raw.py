#!/usr/bin/env python
# -*- coding: utf-8 -*-

#
#  This file is part of the `omnipath_resources` Python module
#
#  Copyright 2014-2025
#  EMBL, EMBL-EBI, Uniklinik RWTH Aachen, Heidelberg University
#
#  Authors: see the file `README.rst`
#  Contact: Dénes Türei (turei.denes@gmail.com)
#
#  Distributed under the GPLv3 License.
#  See accompanying file LICENSE.txt or copy at
#      https://www.gnu.org/licenses/gpl-3.0.html
#
#  Website: https://docs.omnipathdb.org/resources/
#

from __future__ import annotations

from typing import Literal
from collections.abc import Generator

import csv

from omnipath_resources.share.downloads import dm
from omnipath_resources.resources import urls

__all__ = [
    'table',
]


TABLES = Literal[
    'ligands',
    'interactions',
    'targets_and_families',
    'ligand_id_mapping',
    'ligand_physchem_properties',
    'endogenous_ligand_pairings_all',
    'endogenous_ligand_detailed',
    'approved_drug_primary_target_interactions',
    'approved_drug_detailed_interactions',
    'peptides',
    'GtP_to_HGNC_mapping',
    'GtP_to_UniProt_mapping',
]


def table(name: TABLES) -> Generator[dict]:
    """
    Downloads a table from Guide2Pharma.

    Args:
        name
            The name of the table to download.

    Returns:
        Generator yielding the table as named tuples.
    """

    url = urls.urls['gtp']['url'] % name

    # Download file using download manager
    file_path = dm.download(
        url,
        filename=f'{name}.csv',
        subfolder='guidetopharma',
    )

    with open(file_path, 'r', encoding='utf-8') as f:
        g2p_version = next(f).strip()
        yield from csv.DictReader(f)
