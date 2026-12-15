# Reproducing the computational results

The `examples/` directory contains computational examples corresponding to Figures 2–4 and Codes S1–S4 of the manuscript. These examples require only molformula and the Python standard library.

The `reproducibility/` directory contains dataset preprocessing and visualization scripts specific to the study. Matplotlib is required only for generating the mass-error histogram in Figure 2A.

## Input data

`reproducibility/table_s5.tsv` was derived from Table S5 of Nakayama et al., *Anal. Chem.* **2023**, *95*, 1366–1375 (ref 7 in the manuscript).

The preprocessed datasets are included in `examples/data/` so that the example scripts can be executed without repeating the preprocessing steps.

## Installation

From the repository root:

```bash
python -m pip install .
```

## Dataset preprocessing

To regenerate the input datasets:

```bash
awk -f reproducibility/filter_table_s5.awk \
    reproducibility/table_s5.tsv \
    > examples/data/table_s5_c13_ions.tsv

awk -f reproducibility/filter_table_s5_na.awk \
    reproducibility/table_s5.tsv \
    > examples/data/table_s5_na_adducts.tsv
```

## Computational examples

```bash
python examples/rna_13c_label_validation.py
python examples/intra_transaction_order.py
python examples/acetaminophen_fragmentation.py
python examples/lipid_rna_adducts.py
python examples/peptide_msms.py
```

## Summary statistics and Figure 2A (lower panel)

Install the additional visualization dependency and execute the plotting script:

```bash
python -m pip install -r reproducibility/requirements.txt
python reproducibility/plot_fig_2a_hist.py
```

The calculated oligonucleotide m/z values and generated histogram files are written to `reproducibility/output/`.