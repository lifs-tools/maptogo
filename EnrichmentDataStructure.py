"""
MIT License

Copyright (c) 2026 Dominik Kopczynski  -  dominik.kopczynski {at} univie.ac.at
                   Cristina Coman  -  cristina.coman {at} univie.ac.at
                   Nils Hoffmann  -  n.hoffmann {at} fz-juelich.de
                   Robert Ahrends  -  robert.ahrends {at} univie.ac.at

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
"""

import zstandard as zstd
import gzip
from pygoslin.parser.Parser import LipidParser
from pygoslin.domain.LipidLevel import LipidLevel
from pygoslin.domain.LipidFaBondType import LipidFaBondType
import scipy.stats as stats
import logging
import ctypes
import pathlib
from collections import defaultdict
import traceback
import os
from enum import Enum
from statsmodels.stats.multitest import multipletests
import time
from math import erfc, sqrt
from scipy.special import erfcinv
import numpy as np
from scipy.stats import gamma
# import warnings
# warnings.filterwarnings("error", category=RuntimeWarning)

def maptogo_profile(func):
    def wrapper(*args, **kwargs):
        start_time = time.time()
        result = func(*args, **kwargs)
        end_time = time.time()
        logger.info(f"Time elapsed for function '{func.__name__}': {end_time - start_time}s")
        return result
    return wrapper


lipid_parser = LipidParser()
MOLECULE_HANDLING_ERROR = "molecule_handling_error"
MOLECULE_HANDLING_REMOVE = "molecule_handling_remove"
MOLECULE_HANDLING_IGNORE = "molecule_handling_ignore"
LIPIDOMICS = "__lipidomics__"
PROTEOMICS = "__proteomics__"
METABOLOMICS = "__metabolomics__"
TRANSRIPTOMICS = "__transcriptomics__"


class TermType(Enum):
    # Undefined / non-inferable lipid level
    LIPID_CLASS = 1                 # special handling
    LIPID_SPECIES = 2               # special handling
    CARBON_CHAIN = 3                # special handling
    UNSPECIFIC_LIPID = 4            # special handling
    REVIEWED_PROTEIN = 5            # special handling
    UNREVIEWED_PROTEIN = 6          # special handling
    ENSEMBLE_PROTEIN = 7            # special handling
    METABOLITE = 8                  # special handling
    GENERIC_REACTION = 9
    ENSEMBLE_TRANSCRIPT = 10        # special handling
    ENSEMBLE_GENE = 11              # special handling
    GENE = 12
    SPHINGOLIPID_SUBCLASS = 13      # special handling
    DOMAIN_TERM = 99


class Domain(Enum):
    BIOLOGICAL_PROCESS = 1
    MOLECULAR_FUNCTION = 2
    CELLULAR_COMPONENT = 3
    ENZYMATIC_ACTIVITY_SP_TR = 4
    ENZYMATIC_ACTIVITY_SP = 5
    PHYSCICAL_CHEMICAL_PROPERTIES = 6
    PATHWAY = 7
    DISEASE = 8
    PHENOTYPE = 9


str_to_domain = {
    'Biological process': Domain.BIOLOGICAL_PROCESS,
    'Molecular function': Domain.MOLECULAR_FUNCTION,
    'Cellular component': Domain.CELLULAR_COMPONENT,
    'Enzymatic activity (Swiss-Prot + TrEMBL)': Domain.ENZYMATIC_ACTIVITY_SP_TR,
    'Enzymatic activity (Swiss-Prot)': Domain.ENZYMATIC_ACTIVITY_SP,
    'Physical or chemical properties': Domain.PHYSCICAL_CHEMICAL_PROPERTIES,
    'Metabolic and signalling pathway': Domain.PATHWAY,
    'Disease': Domain.DISEASE,
    'Phenotype': Domain.PHENOTYPE,
}
int_to_term_type = {term_type.value: TermType(term_type.value) for term_type in TermType}


current_path = pathlib.Path(__file__).parent.resolve()
logger = logging.getLogger(__name__)
try:
    fisher_exact = ctypes.CDLL(f"{current_path}/assets/fisher_exact.so")
    fisher_exact.exact_fisher.restype = ctypes.c_double
    exact_fisher = fisher_exact.exact_fisher
except Exception as e:
    logger.error("Unable to load c++ library file(s)")


CHEBI_synonym_table_filename = f"{current_path}/Data/CHEBI_synonyms.csv.gz"
CHEBI_synonym_table = {}

if os.path.isfile(CHEBI_synonym_table_filename):
    with gzip.open(CHEBI_synonym_table_filename, "rt") as input_stream:
        CHEBI_synonym_table = {tokens[0].lower(): tokens[1] for line in input_stream.read().split("\n") if len(line) > 0 and (tokens := line.split("\t")) and len(tokens) >= 2}
else:
    logger.warning("No ChEBI synonyms table found")




def check_user_input(
    separate_updown_switch,
    omics_included,
    omics_lists,
    ontology,
    ignore_unrecognizable_molecules,
    ignore_unknown,
):
    with_lipids, with_proteins, with_metabolites, with_transcripts = omics_included
    target_molecules = [
        {
            LIPIDOMICS: set(),
            PROTEOMICS: set(),
            METABOLOMICS: set(),
            TRANSRIPTOMICS: set(),
        },
        {
            LIPIDOMICS: set(),
            PROTEOMICS: set(),
            METABOLOMICS: set(),
            TRANSRIPTOMICS: set(),
        },

    ] if separate_updown_switch else {
        LIPIDOMICS: set(),
        PROTEOMICS: set(),
        METABOLOMICS: set(),
        TRANSRIPTOMICS: set(),
    }
    lipidome, regulated_lipids, upregulated_lipids, downregulated_lipids = {}, set(), set(), set()
    proteome, regulated_proteins, upregulated_proteins, downregulated_proteins = set(), set(), set(), set()
    metabolome, regulated_metabolites, upregulated_metabolites, downregulated_metabolites = set(), set(), set(), set()
    transcriptome, regulated_transcripts, upregulated_transcripts, downregulated_transcripts = set(), set(), set(), set()
    background_list = []

    (
        all_lipids_list,
        regulated_lipids_list,
        upregulated_lipids_list,
        downregulated_lipids_list,
        all_proteins_list,
        regulated_proteins_list,
        upregulated_proteins_list,
        downregulated_proteins_list,
        all_metabolites_list,
        regulated_metabolites_list,
        upregulated_metabolites_list,
        downregulated_metabolites_list,
        all_transcripts_list,
        regulated_transcripts_list,
        upregulated_transcripts_list,
        downregulated_transcripts_list,
    ) = omics_lists

    if with_lipids:
        if type(all_lipids_list) == str: all_lipids_list = all_lipids_list.split("\n")
        elif len(all_lipids_list) == 0:
            raise Exception("No background lipids are defined.")

        for lipid_name in all_lipids_list:
            if len(lipid_name) == 0: continue
            try:
                lipid = lipid_parser.parse(lipid_name)
            except Exception as e:
                lower_lipid_name = lipid_name.lower()
                if lower_lipid_name in ontology.unspecific_lipids:
                    lipid = ontology.unspecific_lipids[lower_lipid_name]
                else:
                    if ignore_unrecognizable_molecules == MOLECULE_HANDLING_IGNORE:
                        lipid = None
                    elif ignore_unrecognizable_molecules == MOLECULE_HANDLING_REMOVE:
                        continue
                    else:
                        raise Exception(f"Lipid name '{lipid_name}' unrecognizable! Maybe enable the 'Remove for analysis' option in the 'Handling of unrecognizable molecules' setting.")
            lipidome[lipid_name] = lipid

        if len(lipidome) == 0:
            raise Exception("No background lipid left after lipid recognition.")
        background_list += [{"value": k, "label": k} for k in lipidome.keys()]


        def check_lipids(regulated_lipids_list, updown_str, lipidome):
            if type(regulated_lipids_list) == str: regulated_lipids_list = regulated_lipids_list.split("\n")
            # elif len(regulated_lipids_list) == 0:
            #     raise Exception(f"No {updown_str}regulated lipids are defined.")
            regulated_lipids = set()
            for lipid_name in regulated_lipids_list:
                if len(lipid_name) == 0: continue
                if lipid_name not in lipidome:
                    if ignore_unknown == MOLECULE_HANDLING_REMOVE: continue
                    raise Exception(f"The {updown_str}regulated lipid '{lipid_name}' does not occur in the background list. Maybe enable the 'Remove for analysis' option in the 'Handling of non-background regulated molecules' setting.")
                regulated_lipids.add(lipid_name)

            # if len(regulated_lipids) == 0:
            #     raise Exception(f"No {updown_str}regulated lipid left after lipid recognition.")

            if len(regulated_lipids) > len(lipidome):
                raise Exception(f"Length of {updown_str}regulated lipid list must be smaller than background list.")

            left_lipids = regulated_lipids - lipidome.keys()
            if len(left_lipids) > 0:
                if ignore_unknown == MOLECULE_HANDLING_REMOVE:
                    for lipid_name in left_lipids:
                        del lipidome[lipid_name]
                else:
                    raise Exception(f"The {updown_str}regulated lipid" + (' ' if len(left_lipids) == 1 else 's ') + "'" + "', '".join(left_lipids) + ("' does" if len(left_lipids) == 1 else "' do") + " not occur in the background list. Maybe enable the 'Remove for analysis' option in the 'Handling of non-background regulated molecules' setting.")
            return regulated_lipids

        if separate_updown_switch:
            upregulated_lipids = check_lipids(upregulated_lipids_list, "up-", lipidome)
            downregulated_lipids = check_lipids(downregulated_lipids_list, "down-", lipidome)
            if len(mixed := upregulated_lipids & downregulated_lipids) > 0:
                raise Exception(f"The following lipids are listed in both up-regulated and down-regulated lists: {', '.join(mixed)}")
            target_molecules[0][LIPIDOMICS] |= upregulated_lipids
            target_molecules[1][LIPIDOMICS] |= downregulated_lipids

        else:
            regulated_lipids = check_lipids(regulated_lipids_list, "", lipidome)
            target_molecules[LIPIDOMICS] |= regulated_lipids

    if with_proteins:
        if type(all_proteins_list) == str: all_proteins_list = all_proteins_list.split("\n")
        elif len(all_proteins_list) == 0:
            raise Exception("No background proteins are defined.")

        proteome = set(protein for protein in all_proteins_list if len(protein) > 0)
        background_list += [{"value": pp, "label": p + (' (' + ontology.proteins[pp].name + ')' if (pp in ontology.proteins) else '')} for p in proteome if (pp := "UNIPROT:" + p)]
        proteome = set(p.split("-")[0] for p in proteome)

        left_proteins = proteome - ontology.clean_protein_ids
        if len(left_proteins) > 0:
            if ignore_unrecognizable_molecules == MOLECULE_HANDLING_IGNORE:
                pass
            elif ignore_unrecognizable_molecules == MOLECULE_HANDLING_REMOVE:
                proteome -= left_proteins
            else:
                raise Exception("The protein" + (' ' if len(left_proteins) == 1 else 's ') + "'" + "', '".join(left_proteins) + ("' is" if len(left_proteins) == 1 else "' are") + " unrecognizable in the background list. Maybe enable the 'Remove for analysis' option in the 'Handling of unrecognizable molecules' setting.")

        if len(proteome) == 0:
            raise Exception("No background protein left after protein recognition.")

        def check_proteins(regulated_proteins_list, updown_str, proteome):
            if type(regulated_proteins_list) == str: regulated_proteins_list = regulated_proteins_list.split("\n")
            # elif len(regulated_proteins_list) == 0:
            #     raise Exception(f"No {updown_str}regulated proteins are defined.")

            regulated_proteins = set(protein.split("-")[0] for protein in regulated_proteins_list if len(protein) > 0)
            left_proteins = regulated_proteins - ontology.clean_protein_ids
            if len(left_proteins) > 0:
                if ignore_unrecognizable_molecules == MOLECULE_HANDLING_IGNORE:
                    pass
                elif ignore_unrecognizable_molecules == MOLECULE_HANDLING_REMOVE:
                    regulated_proteins -= left_proteins
                else:
                    raise Exception("The protein" + (' ' if len(left_proteins) == 1 else 's ') + "'" + "', '".join(left_proteins) + ("' is" if len(left_proteins) == 1 else "' are") + f" unrecognizable in the {updown_str}regulated. Maybe enable the 'Remove for analysis' option in the 'Handling of unrecognizable molecules' setting.")

            left_proteins = regulated_proteins - proteome
            if len(left_proteins) > 0:
                if ignore_unknown == MOLECULE_HANDLING_REMOVE:
                    regulated_proteins -= left_proteins
                else:
                    raise Exception(f"The {updown_str}regulated protein" + (' ' if len(left_proteins) == 1 else 's ') + "'" + "', '".join(left_proteins) + ("' does" if len(left_proteins) == 1 else "' do") + " not occur in the background list. Maybe enable the 'Remove for analysis' option in the 'Handling of non-background regulated molecules' setting.")

            # if len(regulated_proteins) == 0:
            #     raise Exception(f"No {updown_str}regulated protein left after protein recognition.")

            if len(regulated_proteins) > len(proteome):
                raise Exception(f"Length of {updown_str}regulated protein list must be smaller than background list.")

            return set([f"UNIPROT:{protein}" for protein in regulated_proteins])

        if separate_updown_switch:
            upregulated_proteins = check_proteins(upregulated_proteins_list, "up-", proteome)
            downregulated_proteins = check_proteins(downregulated_proteins_list, "down-", proteome)
            if len(mixed := upregulated_proteins & downregulated_proteins) > 0:
                raise Exception(f"The following proteins are listed in both up-regulated and down-regulated lists: {', '.join(mixed)}")
            target_molecules[0][PROTEOMICS] |= upregulated_proteins
            target_molecules[1][PROTEOMICS] |= downregulated_proteins

        else:
            regulated_proteins = check_proteins(regulated_proteins_list, "", proteome)
            target_molecules[PROTEOMICS] |= regulated_proteins

        proteome = set([f"UNIPROT:{protein}" for protein in proteome])

    if with_metabolites:
        if type(all_metabolites_list) == str: all_metabolites_list = all_metabolites_list.split("\n")
        elif len(all_metabolites_list) == 0:
            raise Exception("No background metabolites are defined.")

        metabolome = set(metabolite for metabolite in all_metabolites_list if len(metabolite) > 0)
        background_list += [{"value": m, "label": m} for m in metabolome]
        left_metabolites = metabolome - ontology.clean_metabolite_ids - ontology.metabolites.keys()
        left_metabolites -= set([m for m in left_metabolites if m.lower() in ontology.metabolite_names.keys()])
        if len(left_metabolites) > 0:
            if ignore_unrecognizable_molecules == MOLECULE_HANDLING_IGNORE:
                pass
            elif ignore_unrecognizable_molecules == MOLECULE_HANDLING_REMOVE:
                metabolome -= left_metabolites
            else:
                raise Exception("The metabolite" + (' ' if len(left_metabolites) == 1 else 's ') + "'" + "', '".join(left_metabolites) + ("' is" if len(left_metabolites) == 1 else "' are") + " unrecognizable in the background list. Maybe enable the 'Remove for analysis' option in the 'Handling of unrecognizable molecules' setting.")
        if len(metabolome) == 0:
            raise Exception("No background metabolite left after metabolite recognition.")

        def check_metabolome(regulated_metabolites_list, updown_str, metabolome):
            if type(regulated_metabolites_list) == str: regulated_metabolites_list = regulated_metabolites_list.split("\n")
            # elif len(regulated_metabolites_list) == 0:
            #     raise Exception(f"No {updown_str}regulated metabolites are defined.")

            regulated_metabolites = set(metabolite for metabolite in regulated_metabolites_list if len(metabolite) > 0)
            left_metabolites = regulated_metabolites - ontology.clean_metabolite_ids - ontology.metabolites.keys()
            left_metabolites -= set([m for m in left_metabolites if m.lower() in ontology.metabolite_names.keys()])
            if len(left_metabolites) > 0:
                if ignore_unrecognizable_molecules == MOLECULE_HANDLING_IGNORE:
                    pass
                elif ignore_unrecognizable_molecules == MOLECULE_HANDLING_REMOVE:
                    regulated_metabolites -= left_metabolites
                else:
                    raise Exception("The metabolite" + (' ' if len(left_metabolites) == 1 else 's ') + "'" + "', '".join(left_metabolites) + ("' is" if len(left_metabolites) == 1 else "' are") + f" unrecognizable in the {updown_str}regulated. Maybe enable the 'Remove for analysis' option in the 'Handling of unrecognizable molecules' setting.")

            left_metabolites = regulated_metabolites - metabolome
            if len(left_metabolites) > 0:
                if ignore_unknown == MOLECULE_HANDLING_REMOVE:
                    regulated_metabolites -= left_metabolites
                else:
                    raise Exception(f"The {updown_str}regulated metabolite" + (' ' if len(left_metabolites) == 1 else 's ') + "'" + "', '".join(left_metabolites) + ("' does" if len(left_metabolites) == 1 else "' do") + " not occur in the background list. Maybe enable the 'Ignore regulated molecules that aren't in background' option.")

            # if len(regulated_metabolites) == 0:
            #     raise Exception(f"No regulated {updown_str}metabolite left after metabolite recognition.")

            if len(regulated_metabolites) > len(metabolome):
                raise Exception(f"Length of {updown_str}regulated metabolite list must be smaller than background list.")

            return set([f"CHEBI:{metabolite}" if (type(metabolite) == int or not metabolite.startswith("CHEBI:")) and metabolite.lower() not in ontology.metabolite_names else metabolite for metabolite in regulated_metabolites])

        if separate_updown_switch:
            upregulated_metabolites = check_metabolome(upregulated_metabolites_list, "up-", metabolome)
            downregulated_metabolites = check_metabolome(downregulated_metabolites_list, "down-", metabolome)
            if len(mixed := upregulated_metabolites & downregulated_metabolites) > 0:
                raise Exception(f"The following metabolits are listed in both up-regulated and down-regulated lists: {', '.join(mixed)}")
            target_molecules[0][METABOLOMICS] |= upregulated_metabolites
            target_molecules[1][METABOLOMICS] |= downregulated_metabolites

        else:
            regulated_metabolites = check_metabolome(regulated_metabolites_list, "", metabolome)
            target_molecules[METABOLOMICS] |= regulated_metabolites

        metabolome = set([f"CHEBI:{metabolite}" if (type(metabolite) == int or not metabolite.startswith("CHEBI:")) and metabolite.lower() not in ontology.metabolite_names else metabolite for metabolite in metabolome])

    if with_transcripts:
        if type(all_transcripts_list) == str: all_transcripts_list = all_transcripts_list.split("\n")
        elif len(all_transcripts_list) == 0:
            raise Exception("No background transcripts are defined.")

        transcriptome = set(transcript for transcript in all_transcripts_list if len(transcript) > 0)
        background_list += [{"value": t, "label": t + (' (' + ontology.transcripts[tt].name + ')' if (tt in ontology.transcripts) else '')} for t in transcriptome if (tt := t.split(".")[0])]
        transcript_keys = set(ontology.transcripts.keys())
        left_transcripts = set(t for t in transcriptome if t.split(".")[0] not in transcript_keys)
        if len(left_transcripts) > 0:
            if ignore_unrecognizable_molecules == MOLECULE_HANDLING_IGNORE:
                pass
            elif ignore_unrecognizable_molecules == MOLECULE_HANDLING_REMOVE:
                transcriptome -= left_transcripts
            else:
                raise Exception("The transcript" + (' ' if len(left_transcripts) == 1 else 's ') + "'" + "', '".join(left_transcripts) + ("' is" if len(left_transcripts) == 1 else "' are") + " unrecognizable in the background list. Maybe enable the 'Remove for analysis' option in the 'Handling of unrecognizable molecules' setting.")
        if len(transcriptome) == 0:
            raise Exception("No background transcript left after transcript recognition.")

        def check_transcripts(regulated_transcripts_list, updown_str, transcriptome):
            if type(regulated_transcripts_list) == str: regulated_transcripts_list = regulated_transcripts_list.split("\n")
            # elif len(regulated_transcripts_list) == 0:
            #     raise Exception(f"No {updown_str}regulated transcripts are defined.")

            regulated_transcripts = set(transcript for transcript in regulated_transcripts_list if len(transcript) > 0)
            left_transcripts = set(t for t in regulated_transcripts if t.split(".")[0] not in transcript_keys)
            if len(left_transcripts) > 0:
                if ignore_unrecognizable_molecules == MOLECULE_HANDLING_IGNORE:
                    pass
                elif ignore_unrecognizable_molecules == MOLECULE_HANDLING_REMOVE:
                    regulated_transcripts -= left_transcripts
                else:
                    raise Exception("The transcript" + (' ' if len(left_transcripts) == 1 else 's ') + "'" + "', '".join(left_transcripts) + ("' is" if len(left_transcripts) == 1 else "' are") + f" unrecognizable in the {updown_str}regulated. Maybe enable the 'Remove for analysis' option in the 'Handling of unrecognizable molecules' setting.")

            left_transcripts = regulated_transcripts - transcriptome
            if len(left_transcripts) > 0:
                if ignore_unknown == MOLECULE_HANDLING_REMOVE:
                    regulated_transcripts -= left_transcripts
                else:
                    raise Exception(f"The {updown_str}regulated transcript" + (' ' if len(left_transcripts) == 1 else 's ') + "'" + "', '".join(left_transcripts) + ("' does" if len(left_transcripts) == 1 else "' do") + " not occur in the background list. Maybe enable the 'Ignore regulated molecules that aren't in background' option.")

            # if len(regulated_transcripts) == 0:
            #     raise Exception(f"No {updown_str}regulated transcript left after transcript recognition.")

            if len(regulated_transcripts) > len(transcriptome):
                raise Exception(f"Length of {updown_str}regulated transcript list must be smaller than background list.")
            return regulated_transcripts

        if separate_updown_switch:
            upregulated_transcripts = check_transcripts(upregulated_transcripts_list, "up-", transcriptome)
            downregulated_transcripts = check_transcripts(downregulated_transcripts_list, "down-", transcriptome)
            if len(mixed := upregulated_transcripts & downregulated_transcripts) > 0:
                raise Exception(f"The following transcripts are listed in both up-regulated and down-regulated lists: {', '.join(mixed)}")
            target_molecules[0][TRANSRIPTOMICS] |= upregulated_transcripts
            target_molecules[1][TRANSRIPTOMICS] |= downregulated_transcripts

        else:
            regulated_transcripts = check_transcripts(regulated_transcripts_list, "", transcriptome)
            target_molecules[TRANSRIPTOMICS] |= regulated_transcripts

    return (
        target_molecules,
        lipidome,
        regulated_lipids,
        upregulated_lipids,
        downregulated_lipids,
        proteome,
        regulated_proteins,
        upregulated_proteins,
        downregulated_proteins,
        metabolome,
        regulated_metabolites,
        upregulated_metabolites,
        downregulated_metabolites,
        transcriptome,
        regulated_transcripts,
        upregulated_transcripts,
        downregulated_transcripts,
        background_list,
    )



class OntologyTerm:
    __slots__ = ("term_id", "term_id_str", "term_type", "name", "domains", "relations", "categories", "description")
    # Type hints for attributes
    term_id: list[str]
    term_id_str: str
    name: str
    term_type: TermType
    relations: list[int]
    domains: set[str]
    categories: list[str]
    description: str

    def __init__(
        self,
        category_dict: dict[str, int],
        domain_dict: dict[str, int],
        _term_id: str,
        _name: str,
        _term_type: str,
        _relations: str,
        _,
        _domains: str,
        _categories: str,
        _description: str,
    ):
        self.term_type = int_to_term_type[int(_term_type)]
        self.term_id = _term_id.split("|")
        self.term_id_str = _term_id
        self.name = _name
        self.relations = [int(p) for p in _relations.split("|")] if _relations else []
        self.domains = sum([(1 << domain_dict.setdefault(d, len(domain_dict))) for d in _domains.split("|")]) if _domains else 0
        self.categories = sum([(1 << category_dict.setdefault(c, len(category_dict))) for c in _categories.split("|")]) if _categories else 0
        if self.term_type == TermType.GENERIC_REACTION and self.categories == 0: self.categories = (1 << category_dict.setdefault("Unclassified reaction", len(category_dict)))
        self.description = _description


class OntologyResult:
    def __init__(
        self,
        _term,
        _pvalue,
        _source_terms,
        _fisher,
        _weights = None,
    ):
        if _fisher == None: _fisher = [0, 0, 0, 0]

        if type(_pvalue) == list:
            p1, p2 = _pvalue
            w1, w2 = _weights
            self.pvalue_up_down = list(_pvalue)
            if 0 < p1 < 1 and 0 < p2 < 1 and w1 > 0 and w2 > 0:
                self.pvalue = 0.5 * erfc((w1 * erfcinv(2 * p1) + w2 * erfcinv(2 * p2)) / (w1**2 + w2**2) ** 0.5)
            elif p1 == 1.0 and p2 < 1.0:
                self.pvalue = p2
            elif p2 == 1.0 and p1 < 1.0:
                self.pvalue = p1
            else:
                self.pvalue = min(p1, p2)

            if (min_f_up := min(_fisher[0])) < 0:
                logger.error(f"ERROR: {self.term.name} / {self.term.term_id_str} / {_fisher[0]}")

            if (min_f_down :=min(_fisher[1])) < 0:
                logger.error(f"ERROR: {self.term.name} / {self.term.term_id_str} / {_fisher[1]}")

            self.lor = [
                np.log2(_fisher[0][0] * _fisher[0][3] / (_fisher[0][1] * _fisher[0][2])) if min_f_up > 0 else 0,
                np.log2(_fisher[1][0] * _fisher[1][3] / (_fisher[1][1] * _fisher[1][2])) if min_f_down > 0 else 0,
            ]
            self.pvalue_corrected = [self.pvalue] + self.pvalue_up_down

        else:
            self.pvalue_up_down = None
            if (min_f := min(_fisher)) < 0:
                logger.error(f"ERROR: {self.term.name} / {self.term.term_id_str} / {_fisher}")
            self.lor = np.log2(_fisher[0] * _fisher[3] / (_fisher[1] * _fisher[2])) if min_f > 0 else 0
            self.pvalue = _pvalue
            self.pvalue_corrected = self.pvalue

        self.term = _term
        self.source_terms = _source_terms
        self.fisher_data = _fisher



class EnrichmentOntology:
    @maptogo_profile
    def __init__(self, file_name, ontology_name = "undefined"):
        self.ontology_terms = {}
        self.lipids = {}
        self.lipid_classes = {}
        self.lipid_subclasses = {}
        self.carbon_chains = {}
        self.transcripts = {}
        self.proteins = {}
        self.clean_protein_ids = set()
        self.metabolites = {}
        self.clean_metabolite_ids = set()
        self.domains = []
        self.metabolite_names = {}
        self.ontology_name = ontology_name
        self.reviewed_proteins = set()
        self.unspecific_lipids = {}
        self.categories = []

        category_dict, domain_dict = {}, {}
        ontology_terms = self.ontology_terms
        try:
            with zstd.open(file_name, mode="rt", encoding="utf-8", newline = "") as f:
                term_list = [(OntologyTerm(category_dict, domain_dict, *(row := line.strip("\n").split("\t"))), row[4]) for line in f]
                # term_list = []
                # for i, line in enumerate(f):
                #     try:
                #         term_list.append((OntologyTerm(category_dict, domain_dict, *(row := line.strip("\n").split("\t"))), row[4]))
                #     except Exception as e:
                #         print(i, e)

            for term, synonyms in term_list:
                term.relations = [term_list[p][0] for p in term.relations]
                synonyms = synonyms.split("|") if len(synonyms) > 0 else []
                for t_id in term.term_id: ontology_terms[t_id] = term
                term_id_str, _name = term.term_id_str, term.name

                match term.term_type:
                    case TermType.LIPID_CLASS: # lipid class
                        self.lipid_classes.setdefault(_name, [])
                        self.lipid_classes[_name].append(term)
                        for synonym in synonyms:
                            self.lipid_classes.setdefault(synonym, [])
                            self.lipid_classes[synonym].append(term)

                    case TermType.LIPID_SPECIES: # lipid species
                        self.lipids.setdefault(_name, term)

                    case TermType.SPHINGOLIPID_SUBCLASS: # lipid species
                        self.lipid_subclasses.setdefault(_name, term)

                    case TermType.CARBON_CHAIN: # carbon chain
                        self.carbon_chains.setdefault(_name, term)
                        for synonym in synonyms: self.carbon_chains[synonym] = term

                    case TermType.UNSPECIFIC_LIPID:
                        self.unspecific_lipids.setdefault(_name.lower(), term)
                        for synonym in synonyms:
                            if synonym.lower() not in self.unspecific_lipids: self.unspecific_lipids[synonym.lower()] = term

                    case TermType.REVIEWED_PROTEIN: # reviewed protein
                        if term_id_str not in self.proteins:
                            self.proteins[term_id_str] = term
                            self.reviewed_proteins.add(term_id_str)

                    case TermType.UNREVIEWED_PROTEIN: # unreviewed protein
                        self.proteins.setdefault(term_id_str, term)

                    case TermType.ENSEMBLE_PROTEIN | TermType.ENSEMBLE_TRANSCRIPT | TermType.ENSEMBLE_GENE: # ensemble
                        self.transcripts.setdefault(term_id_str, term)

                    case TermType.METABOLITE: # metabolite
                        for t_id in term.term_id:
                            self.metabolites.setdefault(t_id, term)

            self.categories = sorted(category_dict.keys(), key = lambda k: category_dict[k])
            self.domains = sorted(domain_dict.keys(), key = lambda k: domain_dict[k])
            del term_list

        except Exception as e:
            logger.error("".join(traceback.format_tb(e.__traceback__)))
            logger.error(e)

        self.clean_protein_ids = set([key.replace("UNIPROT:", "") for key in self.proteins.keys()])
        self.clean_metabolite_ids = set([key.replace("CHEBI:", "") for key in self.metabolites.keys()])
        self.metabolite_names = {term.name.lower(): term for term in self.metabolites.values()}
        for synonym, term_id in CHEBI_synonym_table.items():
            if term_id in self.metabolites: self.metabolite_names[synonym] = self.metabolites[term_id]

        # add additional knowlegde graph edges
        try:
            for line in open(f"{current_path}/Data/additional_links.csv").read().split("\n"):
                if len(line) < 2: continue
                tokens = line.split("\t")
                if len(tokens) < 2 or tokens[0] not in ontology_terms or tokens[1] not in ontology_terms: continue
                ontology_terms[tokens[0]].relations.append(ontology_terms[tokens[1]])
        except Exception as e:
            logger.warning(f"'{current_path}/Data/additional_links.csv' not available, skip")


    @maptogo_profile
    def set_background(
        self,
        lipid_dict = {},
        protein_set = set(),
        metabolite_set = set(),
        transcript_set = {},
        use_bounded_fatty_acyls = False,
        context_selected_entities = [],
    ):
        all_parent_nodes = {}
        all_paths = []
        start_term_counter = defaultdict(list)

        if lipid_dict:
            lipids = self.lipids
            lipid_classes = self.lipid_classes
            lipid_subclasses = self.lipid_subclasses
            carbon_chains = self.carbon_chains
            for lipid_input_name, lipid in lipid_dict.items():
                if lipid is None: continue
                elif type(lipid) == OntologyTerm:
                    all_parent_nodes[lipid_input_name] = (parent_nodes := {lipid: lipid_input_name, lipid_input_name: None})
                    all_paths.append([lipid_input_name, lipid, parent_nodes])
                    start_term_counter[lipid].append(lipid_input_name)
                    continue

                lipid.lipid.sort_fatty_acyl_chains() # only effects lipids on molecular species level or lower
                lipid_name = lipid.get_lipid_string()
                lipid_name_class = lipid.get_lipid_string(LipidLevel.CLASS)
                #lipid_name_class = lipid.get_extended_class()
                parent_nodes, start_term = {}, None
                all_parent_nodes[lipid_input_name] = parent_nodes
                lipid_term = lipids[lipid_name] if lipid_name in lipids else None

                if not lipid_term:
                    parent_nodes[lipid_input_name] = None
                    if lipid_input_name != lipid_name:
                        parent_nodes[lipid_name] = lipid_input_name
                        start_term = lipid_name
                    else:
                        start_term = lipid_input_name
                else:
                    if lipid_input_name != lipid_term.name:
                        parent_nodes[lipid_input_name] = None
                        parent_nodes[lipid_term] = lipid_input_name
                    else:
                        parent_nodes[lipid_term] = None
                    start_term = lipid_term

                if lipid_term != None:
                    all_paths.append([lipid_input_name, start_term, parent_nodes])
                    start_term_counter[start_term].append(lipid_input_name)

                try:
                    sphingolipid_subclass_name = lipid.get_sphingolipid_subclass()
                    if sphingolipid_subclass_name in lipid_subclasses:
                        subclass_term = lipid_subclasses[sphingolipid_subclass_name]
                        parent_nodes[subclass_term] = start_term
                        all_paths.append([lipid_input_name, subclass_term, parent_nodes])
                        start_term_counter[subclass_term].append(lipid_input_name)
                except Exception as e:
                    pass

                if lipid_name_class in lipid_classes:
                    for class_term in lipid_classes[lipid_name_class]:
                        parent_nodes[class_term] = start_term
                        all_paths.append([lipid_input_name, class_term, parent_nodes])
                        start_term_counter[class_term].append(lipid_input_name)

                if use_bounded_fatty_acyls:
                    for fa in lipid.lipid.fa_list:
                        if fa.num_carbon == 0: continue

                        if fa.lipid_FA_bond_type in {LipidFaBondType.LCB_REGULAR, LipidFaBondType.LCB_EXCEPTION}:
                            lcb_string = "L" + fa.to_string(LipidLevel.MOLECULAR_SPECIES)
                            if lcb_string in carbon_chains:
                                lcb_term = carbon_chains[lcb_string]
                                if lipid_term != lcb_term:
                                    parent_nodes[lipid_term] = start_term
                                    all_paths.append([lipid_input_name, lcb_term, parent_nodes])
                                    start_term_counter[lcb_term].append(lipid_input_name)
                            continue

                        fa_string = "FA " + fa.to_string(lipid.lipid.info.level)
                        if fa_string in lipids:
                            fa_term = lipids[fa_string]
                            if lipid_term != fa_term:
                                parent_nodes[fa_term] = start_term
                                all_paths.append([lipid_input_name, fa_term, parent_nodes])
                                start_term_counter[fa_term].append(lipid_input_name)

                        fa_string = "C" + fa.to_string(LipidLevel.MOLECULAR_SPECIES)
                        if fa_string in carbon_chains:
                            c_term = carbon_chains[fa_string]
                            if lipid_term != c_term:
                                parent_nodes[c_term] = start_term
                                all_paths.append([lipid_input_name, c_term, parent_nodes])
                                start_term_counter[c_term].append(lipid_input_name)

        if protein_set:
            proteins = self.proteins
            for protein_input_name in protein_set:
                if protein_input_name not in proteins: continue
                protein_term = proteins[protein_input_name]
                all_parent_nodes[protein_input_name] = (parent_nodes := {protein_term: None})
                all_paths.append([protein_input_name, protein_term, parent_nodes])
                start_term_counter[protein_term].append(protein_input_name)

        if metabolite_set:
            metabolites = self.metabolites
            metabolite_names = self.metabolite_names
            for metabolite_input_name in metabolite_set:
                if metabolite_input_name in metabolites:
                    metabolite_term = metabolites[metabolite_input_name]
                    all_parent_nodes[metabolite_input_name] = (parent_nodes := {metabolite_term: None})
                    all_paths.append([metabolite_input_name, metabolite_term, parent_nodes])
                    start_term_counter[metabolite_term].append(metabolite_input_name)
                    continue

                elif (metabolite_lower := metabolite_input_name.lower()) in metabolite_names:
                    metabolite_term = metabolite_names[metabolite_lower]
                    all_parent_nodes[metabolite_input_name] = (parent_nodes := {metabolite_term: None})
                    all_paths.append([metabolite_input_name, metabolite_term, parent_nodes])
                    start_term_counter[metabolite_term].append(metabolite_input_name)

        if transcript_set:
            transcripts = self.transcripts
            for transcript_input_name in transcript_set:
                transcript_name = transcript_input_name.split(".")[0]
                if transcript_name not in transcripts: continue
                transcript_term = transcripts[transcript_name]
                all_parent_nodes[transcript_input_name] = (parent_nodes := {transcript_term: None})
                all_paths.append([transcript_input_name, transcript_term, parent_nodes])
                start_term_counter[transcript_term].append(transcript_input_name)

        # run all registered molecules
        aggregated_paths = {}
        for molecule_input_name, start_term, parent_nodes in all_paths:
            if start_term in aggregated_paths: continue
            aggregated_paths[start_term] = [start_term_counter[start_term], parent_nodes if len(start_term_counter[start_term]) == 1 else {}]

        # traverse knowlegde graph in breadth-first-search fassion
        from collections import deque
        search_terms = {}
        def knowlegde_graph_traversal(start_term, search_terms, parent_nodes, molecule_input_names, start_weight = 1):
            queue = deque()
            queue.append((start_term, start_weight))
            while len(queue) > 0:
                term, weight = queue.popleft()
                if term.domains:
                    s = search_terms.setdefault(term, {})
                    s[molecule_input_names] = max(weight, s.setdefault(molecule_input_names, 0))
                for relation_term in term.relations:
                    new_weight = weight
                    if term.term_id_str.find("R-") > -1: new_weight *= 0.5

                    if relation_term in parent_nodes:
                        if relation_term.domains:
                            s = search_terms.setdefault(relation_term, {})
                            s[molecule_input_names] = max(new_weight, s.setdefault(molecule_input_names, 0))
                        continue
                    parent_nodes[relation_term] = term
                    queue.append((relation_term, new_weight))

        # run the knowlegde graph traversal function with the start terms
        for start_term, (molecule_input_names, parent_nodes) in aggregated_paths.items():
            knowlegde_graph_traversal(start_term, search_terms, parent_nodes, tuple(molecule_input_names))

        for _, start_term, parent_nodes in all_paths:
            if len(start_term_counter[start_term]) == 1: continue
            # do this weird stunt so that all entries in parent_nodes are preserved
            parent_nodes |= dict(aggregated_paths[start_term][1]) | parent_nodes

        # compute context boost
        context_molecule_boost = {}
        for molecule_input_name, start_term, parent_nodes in all_paths:
            context_count = 0
            for context_selected_entity in context_selected_entities:
                if "value" not in context_selected_entity: continue
                context_term_id = context_selected_entity["value"]
                if context_term_id not in self.ontology_terms: continue
                context_count += self.ontology_terms[context_term_id] in parent_nodes
            if context_count > 0: context_molecule_boost[molecule_input_name] = context_count

        # prepare search terms data structure for correct weight output
        search_term_results = {}
        len_context_selected_entities = len(context_selected_entities)
        for term, term_molecules in search_terms.items():
            weights = {}
            for molecules, weight in term_molecules.items():
                for molecule in molecules:
                    #w = weight * ((1 + 0.5 * (context_molecule_boost[molecule]**2 if molecule in context_molecule_boost else 0) / len_context_selected_entities) if len_context_selected_entities > 0 else 1)
                    w = weight * (sqrt(context_molecule_boost[molecule]) if molecule in context_molecule_boost else 1)
                    weights[molecule] = max(w, weights.setdefault(molecule, 0))
            search_term_results[term] = weights

        return search_term_results, all_parent_nodes



    def get_domains(self, domain_bit_field):
        return [self.domains[d] for d in range(domain_bit_field.bit_length()) if ((domain_bit_field >> d) & 1)]


    def gamma_pvalue(s_obs, alpha, theta, term_regulation = "greater"):
        """
        Berechnet p = 1 - F_Gamma(s_obs; alpha, theta)
        mit Shape-Parameter alpha > 0 und Scale-Parameter theta > 0.
        """
        if alpha <= 0 or theta <= 0:
            raise ValueError("alpha and theta must be positive")
        s_obs = max(0, s_obs)

        match term_regulation:
            case "greater":
                return float(gamma.sf(s_obs, a=alpha, scale=theta))
            case "less":
                return float(gamma.cdf(s_obs, a=alpha, scale=theta))
            case "two-sided":
                p_right = float(gamma.sf(s_obs, a=alpha, scale=theta))
                p_left = float(gamma.cdf(s_obs, a=alpha, scale=theta))
                return min(1.0, 2.0 * min(p_left, p_right))
            case _:
                raise ValueError(f"Unsupported term_regulation: {term_regulation}")


    ## code adapted from 10.1093/bioinformatics/btaf422
    ## sampling without replacement with finite population correction
    def compute_pvalue(N, targets, term_molecules, term_regulation = "greater"):
        k = len(targets)
        if k == 0: return 1.0, 0.0
        S = set(term_molecules.keys()) # associated
        t = {tar.replace("UNIPROT:", "") for tar in targets}
        S_obs = sum(term_molecules[molecule] for molecule in (t & term_molecules.keys()))
        v_all = np.array(list(term_molecules.values()) + [0] * (N - len(term_molecules)))
        v_s = np.asarray(tuple(term_molecules.values()), dtype=np.float64)
        m = v_s.size
        if N < 2 or m > N:
            raise ValueError("Invalid n_universe or |S| > N")
        if m == 0:
            bg_mean, bg_var = 0.0, 0.0
        else:
            v_bar = float(v_s.sum() / N)
            ss = float(np.sum((v_s - v_bar) ** 2) + (N - m) * (v_bar ** 2))
            bg_mean, bg_var = v_bar, ss / (N - 1)

        #hits_mean, hits_var = k * bg_mean, k * bg_var * (1 - (k - 1) / (N - 1))
        hits_mean, hits_var = k * bg_mean, k * bg_var * (1 - k / N)
        if hits_mean <= 0 or hits_var <= 0: return None, None
        alpha = hits_mean**2 / hits_var
        theta = hits_var / hits_mean
        if alpha <= 0 or theta <= 0 or np.isnan(alpha) or np.isnan(theta): return None, None
        return EnrichmentOntology.gamma_pvalue(S_obs, alpha, theta, term_regulation), S_obs


    def enrichment_analysis_separate_updown(self, separate_updown_switch, search_terms, background_molecules, target_molecules, enrichment_domains, term_regulation = "greater", multiple_test_correction = "no"):

        num_background = sum(len(moleculome) for moleculome in background_molecules.values())
        if (
            (
                sum(len(target) for target in target_molecules[0].values()) == 0
                and sum(len(target) for target in target_molecules[1].values()) == 0
            )
            or num_background < 2
            or len(enrichment_domains) == 0
        ): return []
        enrichment_domains = sum((1 << (self.domains.index(d))) for d in enrichment_domains)
        result_list = [None] * len(search_terms)
        targets_up = set.union(*target_molecules[0].values())
        targets_down = set.union(*target_molecules[1].values())
        len_target_set_up = len(targets_up)
        len_target_set_down = len(targets_down)

        try: # C++ implementation, just way faster
            side = 2 if term_regulation == "greater" else (1 if term_regulation == "less" else 0)
            for i, (term, term_molecules) in enumerate(search_terms.items()):
                if not (term.domains & enrichment_domains): continue
                target_number_up = len(term_molecules & targets_up)
                target_number_down = len(term_molecules & targets_down)

                p_hyp_up = exact_fisher(target_number_up, len(term_molecules), len_target_set_up, num_background, side)
                p_hyp_down = exact_fisher(target_number_down, len(term_molecules), len_target_set_down, num_background, side)
                if p_hyp_up == 0 and p_hyp_down == 0: continue
                result_list[i] = OntologyResult(
                    term,
                    [p_hyp_up, p_hyp_down],
                    term_molecules,
                    [
                        [
                            target_number_up,
                            len(term_molecules) - target_number_up,
                            len_target_set_up - target_number_up,
                            num_background - len(term_molecules) - len_target_set_up + target_number_up,
                        ],
                        [
                            target_number_down,
                            len(term_molecules) - target_number_down,
                            len_target_set_down - target_number_down,
                            num_background - len(term_molecules) - len_target_set_down + target_number_down,
                        ],
                    ],
                )

        except Exception as e:
            logger.error("".join(traceback.format_tb(e.__traceback__)))
            logger.error("C++ implementation of fisher exact test failed.")
            for i, (term, term_molecules) in enumerate(search_terms.items()):
                if not (term.domains & enrichment_domains): continue

                p_hyp_up, w_up = EnrichmentOntology.compute_pvalue(num_background, targets_up, term_molecules, term_regulation)
                p_hyp_down, w_down = EnrichmentOntology.compute_pvalue(num_background, targets_down, term_molecules, term_regulation)


                # target_number_up = len(term_molecules & targets_up)
                # target_number_down = len(term_molecules & targets_down)
                # a_up, b_up, c_up, d_up = (
                #     target_number_up,
                #     len(term_molecules) - target_number_up,
                #     len_target_set_up - target_number_up,
                #     num_background - len(term_molecules) - len_target_set_up + target_number_up,
                # )
                # a_down, b_down, c_down, d_down = (
                #     target_number_down,
                #     len(term_molecules) - target_number_down,
                #     len_target_set_down - target_number_down,
                #     num_background - len(term_molecules) - len_target_set_down + target_number_down,
                # )
                # p_hyp_up = stats.fisher_exact([[a_up, b_up], [c_up, d_up]], alternative = term_regulation)[1]
                # p_hyp_down = stats.fisher_exact([[a_down, b_down], [c_down, d_down]], alternative = term_regulation)[1]
                if p_hyp_up in {0, np.nan, None} or p_hyp_down in {0, np.nan, None}: continue
                result_list[i] = OntologyResult(
                    term,
                    [p_hyp_up, p_hyp_down],
                    term_molecules,
                    [
                        [1, 2, 3, 4],
                        [5, 6, 7, 8],
                    ],
                    [w_up, w_down],
                )
        results = [result for result in result_list if result != None]

        if multiple_test_correction != "no" and len(results) > 1:
            pvalues = [r.pvalue for r in results]
            pvalues = multipletests(pvalues, method = multiple_test_correction)[1]
            pvalues_up = [r.pvalue_up_down[0] for r in results]
            pvalues_up = multipletests(pvalues_up, method = multiple_test_correction)[1]
            pvalues_down = [r.pvalue_up_down[1] for r in results]
            pvalues_down = multipletests(pvalues_down, method = multiple_test_correction)[1]
            for pvalue, pvalue_up, pvalue_down, r in zip(pvalues, pvalues_up, pvalues_down, results):
                r.pvalue_corrected = [pvalue, pvalue_up, pvalue_down]

        results.sort(key = lambda row: (row.pvalue_corrected, row.term.name))
        return results


    def enrichment_analysis(self, separate_updown_switch, search_terms, background_molecules, target_molecules, enrichment_domains, term_regulation = "greater", multiple_test_correction = "no"):
        if separate_updown_switch:
            return self.enrichment_analysis_separate_updown(
                separate_updown_switch,
                search_terms,
                background_molecules,
                target_molecules,
                enrichment_domains,
                term_regulation,
                multiple_test_correction,
            )

        num_background = sum(len(moleculome) for moleculome in background_molecules.values())
        if (
            sum(len(target) for target in target_molecules.values()) == 0
            or num_background < 2
            or len(enrichment_domains) == 0
        ): return []
        enrichment_domains = sum((1 << (self.domains.index(d))) for d in enrichment_domains)
        result_list = [None] * len(search_terms)
        targets = set.union(*target_molecules.values())
        len_target_set = len(targets)

        # U: Hintergrundmenge aller identifizierten Biomoleküle, Größe $N = \vert{}U\vert{}$.
        # H ⊂ U: Menge der regulierten Biomoleküle (Treffer), Größe $k = \vert{}H\vert{}$.
        # S ⊂ U: Menge der mit Pathway $P$ assoziierten Biomoleküle, Größe $m = \vert{}S\vert{}$.
        # v_i = w falls i in S
        # v = 0 sonst

        try: # C++ implementation, just way faster
            side = 2 if term_regulation == "greater" else (1 if term_regulation == "less" else 0)
            for i, (term, term_molecules) in enumerate(search_terms.items()):
                if not (term.domains & enrichment_domains): continue
                target_number = len(term_molecules & targets)
                p_hyp = exact_fisher(target_number, len(term_molecules), len_target_set, num_background, side)
                if p_hyp == 0: continue
                result_list[i] = OntologyResult(
                    term,
                    p_hyp,
                    term_molecules,
                    [
                        target_number,
                        len(term_molecules) - target_number,
                        len_target_set - target_number,
                        num_background - len(term_molecules) - len_target_set + target_number,
                    ],
                )


        except Exception as e:

            logger.error("".join(traceback.format_tb(e.__traceback__)))
            logger.error("C++ implementation of fisher exact test failed.")
            for i, (term, term_molecules) in enumerate(search_terms.items()):
                if not (term.domains & enrichment_domains): continue
                p_hyp, _ = EnrichmentOntology.compute_pvalue(num_background, targets, term_molecules, term_regulation)
                if p_hyp in {0, np.nan, None}: continue
                result_list[i] = OntologyResult(
                    term,
                    p_hyp,
                    term_molecules,
                    [1, 2, 3, 4],
                )


                # target_number = len(term_molecules & targets)
                # a, b, c, d = (
                #     target_number,
                #     len(term_molecules) - target_number,
                #     len_target_set - target_number,
                #     num_background - len(term_molecules) - len_target_set + target_number,
                # )
                # p_hyp = stats.fisher_exact([[a, b], [c, d]], alternative = term_regulation)[1]
                # if p_hyp == 0: continue
                # result_list[i] = OntologyResult(
                #     term,
                #     p_hyp,
                #     term_molecules,
                #     [a, b, c, d]
                # )

        results = [result for result in result_list if result != None]
        if multiple_test_correction != "no" and len(results) > 1:
            pvalues = [r.pvalue for r in results]
            pvalues = multipletests(pvalues, method = multiple_test_correction)[1]
            for pvalue, r in zip(pvalues, results): r.pvalue_corrected = pvalue
        results.sort(key = lambda row: (row.pvalue_corrected, row.term.name))
        return results




