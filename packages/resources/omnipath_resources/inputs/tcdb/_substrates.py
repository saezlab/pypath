#!/usr/bin/env python
# -*- coding: utf-8 -*-

#
#  This file is part of the `omnipath_resources` Python module
#
#  Copyright 2014-2023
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

from collections.abc import Generator
import collections
import csv
import gzip
import itertools
import logging
import time
from omnipath_resources.share import curl
from omnipath_resources.resources import urls
from omnipath_resources.inputs import uniprot
import pandas as pd
__all__ = ['tcdb_substrate']

from omnipath_resources.utils import reflists

_log = logging.getLogger(__name__)


def _fetch_locations_chunk(
    accessions: list,
    max_retries: int = 5,
    initial_delay: float = 5.0,
) -> dict:
    """Fetch UniProt subcellular locations for one chunk with retry.

    Retries on ``gzip.BadGzipFile`` (HTTP 502 returns an HTML page) and
    any other transient error.  Returns an empty dict if all retries are
    exhausted so the caller can proceed without location data.
    """
    for attempt in range(max_retries):
        try:
            return uniprot.uniprot_locations(
                accession=accessions,
                organism=None,
                reviewed=None,
            )
        except (gzip.BadGzipFile, OSError, Exception) as exc:
            if attempt < max_retries - 1:
                delay = initial_delay * (2 ** attempt)
                _log.warning(
                    'UniProt location query failed (attempt %d/%d): %s — '
                    'retrying in %.0fs',
                    attempt + 1, max_retries, exc, delay,
                )
                time.sleep(delay)
            else:
                _log.error(
                    'UniProt location query failed after %d retries: %s',
                    max_retries, exc,
                )
                raise

TcdbSubstrate = collections.namedtuple(
    'TcdbSubstrate',
    ['transporter_uniprot', 'substrate_id', 'substrate_name', 'location'],
)


def tcdb_substrate() -> Generator[TcdbSubstrate, None, None]:

    url_substrates = urls.urls['tcdb']['url_substrates']
    c = curl.Curl(url_substrates, large = True)
    tc_to_substrate = c.result
    url_acc2tc = urls.urls['tcdb']['url_acc2tc']
    c = curl.Curl(url_acc2tc, large = True)
    tc_to_uniprot = c.result

    #ID conversion
    tcdb_uniprot = collections.defaultdict(list)
    for line in tc_to_uniprot:
        uniprot_symbol, tcdb = line.strip('\n').split('\t')
        if uniprot_symbol:
            tcdb_uniprot[tcdb].append(uniprot_symbol.upper())

    all_uniprots = set().union(*tcdb_uniprot.values())
    all_uniprots = [
        u.split('.', maxsplit = 1)[0]
        for u in all_uniprots
        if uniprot.valid_uniprot(u)
    ]

    uniprot_locations = {}
    chunk_size = 98

    for i in range(0, len(all_uniprots), chunk_size):

        uniprot_locations.update(
            _fetch_locations_chunk(all_uniprots[i : i + chunk_size])
        )

    for line in tc_to_substrate:

        tcdb, substrates = line.strip('\n').split('\t')

        for substrate in substrates.split('|'):

            substrate_id, substrate_name = substrate.split(';')

            for transporter_uniprot in tcdb_uniprot[tcdb]:

                yield TcdbSubstrate(
                    transporter_uniprot,
                    substrate_id,
                    substrate_name,
                    uniprot_locations.get(transporter_uniprot),
                )


if __name__ == "__main__":
    species_proteins = set(reflists.get_reflist('uniprot', ncbi_tax_id=9606))
    count = 0
    with open('tcdb_substrates.csv', 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f)
        writer.writerow(['transporter_uniprot', 'substrate_id', 'substrate_name', 'location'])

        for record in tcdb_substrate():
            transporter_uniprot = record[0]
            is_species = transporter_uniprot in species_proteins
            if is_species:
                writer.writerow(record)
                count += 1

            if count % 1000 == 0:
                print(f"finished {count} lines...")
