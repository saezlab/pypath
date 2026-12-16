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

import collections

import omnipath_resources.resources.urls as urls
import omnipath_resources.share.curl as curl
import omnipath_resources.inputs.common as inputs_common
import omnipath_resources.utils.taxonomy as taxonomy


def mirecords_interactions():
    """
    Retrieves literature curated miRNA-target gene interactions from
    miRecords (c1.accurascience.com/miRecords/).
    """

    MirecordsInteraction = collections.namedtuple(
        'MirecordsInteraction',
        (
            'mirna_name',
            'target_refseq',
            'target_genesymbol',
            'mirna_organism',
            'target_organism',
            'pmid',
        ),
    )

    url = urls.urls['mirecords']['url_rescued']
    c = curl.Curl(url, silent = False, large = True)

    tbl = inputs_common.read_xls(c.fileobj.name)

    c.close()

    return [
        MirecordsInteraction(
            mirna_name = l[6],
            target_refseq = l[3],
            target_genesymbol = l[2],
            mirna_organism = taxonomy.ensure_ncbi_tax_id(l[1]),
            target_organism = taxonomy.ensure_ncbi_tax_id(l[5]),
            pmid = l[0].split('.')[0],
        )
        for l in
        ([f.strip() for f in ll] for ll in tbl[1:])
    ]
