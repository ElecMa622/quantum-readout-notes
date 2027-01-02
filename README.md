# Quantum Readout & Probe Design Notes

**Author:** Xing-Yu Ma  
**Updated:** January 2, 2027

This repository collects five self-contained manuscripts and exact reproduction scripts studying the operational boundaries of quantum readout, delayed measurement, sequential Markov decoding, pairwise probe design, and entanglement depth under correlated dephasing.

The research in this repository is primarily assisted by GPT. These working drafts have not been peer reviewed; the results are model predictions or numerical checks, not hardware measurements.

## Manuscripts

| # | Directory | Title | Key Artifacts |
|---|---|---|---|
| 1 | [`01-repeat-readout/`](01-repeat-readout/) | *How repeated access to a shared displacement changes the cost of homodyne discrimination* | [`paper.pdf`](01-repeat-readout/paper.pdf) · [`paper.tex`](01-repeat-readout/paper.tex) · `code/` |
| 2 | [`02-delayed-readout-flags/`](02-delayed-readout-flags/) | *Optimal Delayed Qubit Readout with Imperfect Memory Flags* | [`paper.pdf`](02-delayed-readout-flags/paper.pdf) · [`paper.tex`](02-delayed-readout-flags/paper.tex) · `verify.py` |
| 3 | [`03-sequential-markov-readout/`](03-sequential-markov-readout/) | *When Can a Quantum Signal Be Measured Immediately?* | [`paper.pdf`](03-sequential-markov-readout/paper.pdf) · [`paper.tex`](03-sequential-markov-readout/paper.tex) · `numerics/` |
| 4 | [`04-pair-probe-design/`](04-pair-probe-design/) | *Optimal Experimental Design with Pairwise Quantum Probes in Fixed-Excitation Subspaces* | [`paper.pdf`](04-pair-probe-design/paper.pdf) · [`paper.tex`](04-pair-probe-design/paper.tex) · `certificate.py` |
| 5 | [`05-entanglement-depth-phase-tests/`](05-entanglement-depth-phase-tests/) | *Entanglement Depth and Noise-Regime Transitions in Phase Discrimination* | [`paper.pdf`](05-entanglement-depth-phase-tests/paper.pdf) · [`paper.tex`](05-entanglement-depth-phase-tests/paper.tex) · `test_k.py` |

## Quick Verification

Run the unified verification entry point from the repository root:

```bash
python3 test.py
```

All five `.tex` files are self-contained and compile cleanly with `lualatex` without external `.bib` or image dependencies.
