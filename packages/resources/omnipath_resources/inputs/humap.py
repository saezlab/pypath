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

import itertools

import omnipath_resources.share.curl as curl
import omnipath_resources.resources.urls as urls
import omnipath_resources.utils.mapping as mapping
import omnipath_resources.internals.intera as intera


def humap1_complexes():

    url = urls.urls['humap']['humap_rescued']
    c = curl.Curl(url, large = True)

    complexes = {}

    for l in c.result:

        l = l.strip().split()

        for uniprots in itertools.product(*(
            mapping.map_name(entrez, 'entrez', 'uniprot')
            for entrez in l
        )):

            cplex = intera.Complex(
                components = uniprots,
                sources = 'hu.MAP',
            )

            complexes[cplex.__str__()] = cplex

    return complexes


def humap2and3_complexes(humap_version = 3, min_confidence = 0):

    url = urls.urls['humap']['humap%i_url' % humap_version]
    c = curl.Curl(url, large = True)

    complexes = {}

    _ = next(c.result)

    for l in c.result:

        l = l.strip().split(',')

        confidence = int(l[1])

        if confidence < min_confidence:

            continue

        for uniprots in itertools.product(*(
            mapping.map_name(uniprot, 'uniprot', 'uniprot')
            for uniprot in l[2].split()
        )):

            if not uniprots:

                continue

            cplex = intera.Complex(
                components = uniprots,
                sources = 'hu.MAP%i' % humap_version,
                attrs = {'humap%i_confidence' % humap_version: confidence},
            )

            complexes[cplex.__str__()] = cplex

    return complexes
