from molformula import Formula, FormulaChangeError, make_formula_change, to_str

serine_residue = Formula('C3H5NO2')

# Reusable formula changes
phosphorylated = make_formula_change(gains=(Formula('HPO3'),))
h3po4_loss = make_formula_change(losses=(Formula('H3PO4'),))

h3po4_loss_after_phosphorylation = make_formula_change(
    gains=(Formula('HPO3'),), losses=(Formula('H3PO4'),)
)

# Application both at once (Net formula change)
net_applied = h3po4_loss_after_phosphorylation(serine_residue)

# Sequential application 1: +HPO3 -> -H3PO4
phosphorylation_first = h3po4_loss(phosphorylated(serine_residue))
assert to_str(net_applied) == to_str(phosphorylation_first)

# Sequential application 2: -H3PO4 -> +HPO3; raises an error
try:
    h3po4_loss(serine_residue)
except FormulaChangeError as err:
    assert err.deficits == {'O': 2, 'P': 1}
    print(f'Rejected H3PO4 loss from Serine residue (C3H5NO2); deficits: {err.deficits}')
else:
    raise AssertionError("Expected FormulaChangeError")

