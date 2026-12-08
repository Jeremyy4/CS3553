# Python 3 port of MutationFinder 1.1 (Caporaso et al., 2007).
# Copyright (c) 2007 Regents of the University of Colorado. MIT license, see LICENSE.txt.
# Only the MutationFinder extractor is ported; regex.txt is used unchanged.

import re
from pathlib import Path

THREE_TO_ONE = {
    "ALA": "A", "GLY": "G", "LEU": "L", "MET": "M", "PHE": "F", "TRP": "W", "LYS": "K",
    "GLN": "Q", "GLU": "E", "SER": "S", "PRO": "P", "VAL": "V", "ILE": "I", "CYS": "C",
    "TYR": "Y", "HIS": "H", "ARG": "R", "ASN": "N", "ASP": "D", "THR": "T", "XAA": "X",
    "GLX": "Z", "ASX": "B",
}
NAME_TO_ONE = {
    "ALANINE": "A", "GLYCINE": "G", "LEUCINE": "L", "METHIONINE": "M", "PHENYLALANINE": "F",
    "TRYPTOPHAN": "W", "LYSINE": "K", "GLUTAMINE": "Q", "GLUTAMIC ACID": "E", "GLUTAMATE": "E",
    "ASPARTATE": "D", "SERINE": "S", "PROLINE": "P", "VALINE": "V", "ISOLEUCINE": "I",
    "CYSTEINE": "C", "TYROSINE": "Y", "HISTIDINE": "H", "ARGININE": "R", "ASPARAGINE": "N",
    "ASPARTIC ACID": "D", "THREONINE": "T",
}
LOOKUP = {c: c for c in "ABCDEFGHIKLMNPQRSTVWXYZ"}
LOOKUP.update(THREE_TO_ONE)
LOOKUP.update(NAME_TO_ONE)
DEFAULT_REGEX = Path(__file__).with_name("regex.txt")


class MutationError(Exception):
    pass


class PointMutation:
    def __init__(self, position, wt, mut):
        try:
            self.position = int(position)
        except ValueError:
            raise MutationError("Position must be an integer")
        if self.position < 1:
            raise MutationError("Position must be greater than 0")
        self.wt = self._norm(wt)
        self.mut = self._norm(mut)

    @staticmethod
    def _norm(residue):
        try:
            return LOOKUP[residue.upper()]
        except KeyError:
            raise MutationError("Input residue not recognized: " + residue)

    def __str__(self):
        return f"{self.wt}{self.position}{self.mut}"

    def __eq__(self, other):
        return (self.position, self.wt, self.mut) == (other.position, other.wt, other.mut)

    def __hash__(self):
        return hash(str(self))


class MutationFinder:
    def __init__(self, regular_expressions):
        self.regexes = []
        for r in regular_expressions:
            if r.endswith("[CASE_SENSITIVE]"):
                self.regexes.append(re.compile(r[:r.rindex("[")]))
            else:
                self.regexes.append(re.compile(r, re.IGNORECASE))

    def __call__(self, raw_text):
        result = {}
        for regex in self.regexes:
            for m in regex.finditer(raw_text):
                mutation = PointMutation(m.group("pos"), m.group("wt_res"), m.group("mut_res"))
                span = (min(m.start("wt_res"), m.start("pos"), m.start("mut_res")),
                        max(m.end("wt_res"), m.end("pos"), m.end("mut_res")))
                result.setdefault(mutation, []).append(span)
        for mutation in [k for k in result if k.wt == k.mut]:
            del result[mutation]
        return result


def mutation_finder_from_regex_filepath(path=DEFAULT_REGEX):
    with open(path, encoding="utf-8") as f:
        lines = [l.strip() for l in f]
    return MutationFinder([l for l in lines if l and not l.startswith("#")])
