# Copyright 2026 Hiroshi Nakayama and RIKEN
# SPDX-License-Identifier: BSD-3-Clause

"""Shared domain helpers for constructing representative membrane lipids."""

from molformula import Formula, apply_formula_change


# Construct representative lipid formulas from building blocks via dehydration
h2o = Formula('H2O')
glycerol = Formula('C3H8O3')
phosphocholine = Formula('C5H14NO4P')
sphingosine = Formula('C18H37NO2')
palmitic_acid = Formula('C16H32O2')
oleic_acid = Formula('C18H34O2')

pc_34_1 = apply_formula_change(
    glycerol,
    gains=(phosphocholine, palmitic_acid, oleic_acid),
    losses=(h2o, h2o, h2o)
)

sm_34_1 = apply_formula_change(
    sphingosine,
    gains=(phosphocholine, palmitic_acid),
    losses=(h2o, h2o)
)

cer_34_1 = apply_formula_change(
    sphingosine,
    gains=(palmitic_acid,),
    losses=(h2o,)
)

def lipid_formula_map() -> dict[str, Formula]:
    return {
        "PC 34:1": pc_34_1,
        "SM 34:1": sm_34_1,
        "Cer 34:1": cer_34_1,
    }
