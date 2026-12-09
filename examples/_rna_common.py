# Copyright 2026 Hiroshi Nakayama and RIKEN
# SPDX-License-Identifier: BSD-3-Clause

"""Shared domain helpers for constructing RNase T1 oligonucleotide formulas."""

from molformula import Formula, sum_formulas

# Ribonucleotide residue formulas (dehydrated mononucleotide)
residues = {
    "A": Formula("C10H12N5O6P"),
    "C": Formula("C9H12N3O7P"),
    "G": Formula("C10H12N5O7P"),
    "m1Ψ": Formula("C10H13N2O8P"),
}
h2o = Formula("H2O")
triphosphate = Formula("H3O9P3")  # 5'-ppp relative to 5'-OH


def parse_residues(body: str) -> list[str]:
    """Parse a oligonucleotide body such as 'C(m1Ψ)G' into residue tokens."""
    tokens = []
    i = 0
    while i < len(body):
        if body[i] == "(":
            j = body.index(")", i)
            tokens.append(body[i + 1: j])
            i = j + 1
        else:
            tokens.append(body[i])
            i += 1
    return tokens


def oligo_formula(sequence: str) -> Formula:
    """Build the unlabeled Formula from the '5primeterminus_body_3primeterminus' Ariadne notation."""
    prefix, body, suffix = sequence.split("_")
    
    # The extracted oligonucleotides from Table S5 contain only 4 terminal groups: 5'-OH, 5'-ppp (triphosphate), 3'-cp (2',3'-cyclic phosphate), and 3'-p (phosphate).
    if prefix not in ("OH", "ppp"):
        raise ValueError(f"Unsupported 5' terminus: {prefix}")
    if suffix not in ("p", "cp"):
        raise ValueError(f"Unsupported 3' terminus: {suffix}")

    # Aggregating residues yields the OH_N...N_cp formula.
    components = [residues[tok] for tok in parse_residues(body)]
    
    if prefix == "ppp":
        components.append(triphosphate)
    if suffix == "p":
        components.append(h2o)

    return sum_formulas(*components)