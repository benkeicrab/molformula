# Copyright 2026 Hiroshi Nakayama and RIKEN
# SPDX-License-Identifier: BSD-3-Clause

"""Operational construction of lipid adduct ions and RNase T1 oligonucleotide
adduct anions sharing a single H-to-Na substitution operator.

The examples construct [M+H]+, [M+Na]+, and [M+HCOO]- for representative membrane
lipids such as PC 34:1, SM 34:1, and Cer 34:1.
The same H-to-Na substitution operator enables multi-charged Na-adduct anions for
a distinct biomolecular class, RNA oligonucleotide.
"""

import csv
from pathlib import Path

from _lipid_common import lipid_formula_map
from _rna_common import oligo_formula
from molformula import (
    Formula,
    deprotonated,
    ion_mz,
    make_formula_change,
    protonated,
    to_str,
)

EXAMPLES_DIR = Path(__file__).resolve().parent
RNA_NA_TSV = EXAMPLES_DIR / "data" / "table_s5_na_adducts.tsv"

# Reusable pre-ionization formula-change operators
c13_10_labeled = make_formula_change(
    gains=(Formula("[13C]10"),),
    losses=(Formula("C10"),),
)

identity = make_formula_change()  # identity mapping
formic_acid_added = make_formula_change(
    gains=(Formula("HCOOH"),)
)

# Shared across lipid cations and RNA anions
sodium_substituted = make_formula_change(
    gains=(Formula("Na"),),
    losses=(Formula("H"),),
)


def row_dicts(path: Path) -> csv.DictReader[str]:
    with path.open(newline="", encoding="utf-8") as f:
        row_dicts = csv.DictReader(f, delimiter="\t")
    return row_dicts


def main() -> None:
    # Membrane lipids: [M+H]+, [M+HCOO]-, and [M+Na]+ (n = 1)
    n = 1
    print("=== Representative Membrane Lipids ===")
    for name, lipid in lipid_formula_map().items():
        h_ion = protonated(identity(lipid), n)
        hcoo_ion = deprotonated(formic_acid_added(lipid), n)
        na_adduct_cation = protonated(sodium_substituted(lipid), n)

        print(
            f"{name:8s} ({to_str(lipid):12s})  "
            f"[M+H]+ {ion_mz(h_ion):8.4f}  "
            f"[M+HCOO]- {ion_mz(hcoo_ion):8.4f}  "
            f"[M+Na]+ {ion_mz(na_adduct_cation):8.4f}"
        )

    # RNase T1 oligonucleotides: optional 13C10 + shared H-to-Na + deprotonation
    print("\n=== RNase T1 Oligonucleotide Na Adducts ===")
    with RNA_NA_TSV.open(newline="", encoding="utf-8") as fin:
        print(f'Short label\tSequence\tn_proton\tObserved_mz\tCalculated_mz\tError(ppm)')
        for row in csv.DictReader(fin, delimiter="\t"):
            oligo = oligo_formula(row["sequence"])
            label_op = (
                c13_10_labeled
                if row["is_labeled"].strip().lower() == "true"
                else identity
            )
            n_deproton = int(row["n_deproton"])

            na_adduct_anion = deprotonated(
                sodium_substituted(label_op(oligo)),
                n_deproton
            )
            calc_mz = ion_mz(na_adduct_anion)
            obs_mz = float(row["observed_mz"])
            err_ppm = (obs_mz - calc_mz) / calc_mz * 1e6

            print(
                f'{row['peak_id']}\t{row['short_label']}\t'
                f'{row["sequence"]}\t{row['is_labeled']}\t'
                f'{row['n_deproton']}\t{obs_mz}\t'
                f'{calc_mz}\t{err_ppm}'
            )


if __name__ == "__main__":
    main()