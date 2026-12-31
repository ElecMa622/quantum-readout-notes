# Pair-probe design

[Manuscript](manuscript.md) · Independent AI-assisted technical working draft. No peer review or experimental data. The criterion is full-frame conditioning, with a binary measurement effect and variable pairing at fixed excitation number.

固定激发数下改变探针配对，优化全重建的条件数。该指标不能直接换算为指定二元验收的实验成本。

Run `python3 certificate.py` here using Python 3.9 or later with assertions enabled. This overwrites certificate.csv in the current directory. All 50 exact primal/dual checks must pass. The weight and ratio columns are decimal approximations. kappa2 is the exact squared condition number. This test checks the reduced programs, assuming the spectral derivation in the manuscript. It does not simulate 100 qubits.
