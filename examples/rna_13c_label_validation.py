# Copyright 2026 Hiroshi Nakayama and RIKEN
# SPDX-License-Identifier: BSD-3-Clause

"""Calculate theoretical m/z values for 1,070 unlabeled and 13C10-labeled
RNase T1 oligonucleotide anions using molformula.
"""

import csv
from pathlib import Path

from _rna_common import oligo_formula
from molformula import (
    Formula,
    deprotonated,
    ion_mz,
    make_formula_change
)

EXAMPLES_DIR = Path(__file__).resolve().parent
INPUT_TSV = EXAMPLES_DIR / "data" / "table_s5_c13_ions.tsv"
OUTPUT_TSV = EXAMPLES_DIR.parent / "reproducibility" / "output" / "table_s5_c13_calculated.tsv"

# Reusable pre-ionization formula-change operators
identity = make_formula_change()  # identity mapping

c13_10_labeled = make_formula_change(
    gains=(Formula("[13C]10"),),
    losses=(Formula("C10"),),
)


def transformed_oligo(oligo: Formula, is_labeled: bool) -> Formula:
    if is_labeled:
        return c13_10_labeled(oligo)
    else:
        return identity(oligo)


def main(
    input_tsv: Path = INPUT_TSV,
    output_tsv: Path = OUTPUT_TSV
    ) -> None:
    output_tsv.parent.mkdir(parents=True, exist_ok=True)

    with input_tsv.open(newline="", encoding="utf-8") as fin, output_tsv.open(
        "w", newline="", encoding="utf-8"
    ) as fout:
        reader = csv.DictReader(fin, delimiter="\t")
        fieldnames = list(reader.fieldnames or []) + ["calculated_mz"]
        writer = csv.DictWriter(
            fout, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()

        for row in reader:
            oligo = oligo_formula(row["sequence"])
            is_labeled = row["is_labeled"].strip().lower() == "true"
            n_deproton = int(row["n_deproton"])

            oligo_anion = deprotonated(
                transformed_oligo(oligo, is_labeled),
                n_deproton
            )
            row["calculated_mz"] = f"{ion_mz(oligo_anion):.8f}"
            writer.writerow(row)


if __name__ == "__main__":
    main()