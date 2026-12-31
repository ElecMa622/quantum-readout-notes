# Sequential Markov readout

[PDF](sequential-markov-readout-v2.1.pdf) · [Manuscript v2.1](manuscript.md) · Independent AI-assisted working draft, not peer reviewed. No hardware measurements. This study tests equality with the collective minimum error for one final binary label. Earlier signal pairs are pure, distinct and nonorthogonal. See the paper for transition and final-state assumptions.

本文研究二元马尔可夫信号逐轮测量何时能达到联合测量的最小错误率。结论针对指定的最终标签，数值表来自计算。

In this directory, use a clean Python 3.9 environment and run

```
python -m pip install -r requirements.txt
python -Werror check.py
```

The runner copies six scripts and one historical input (old_bounds.csv, seven earlier comparison brackets) to a temporary directory. It regenerates nine tables and checks labels, dimensions, finite values and agreement with the supplied outputs (absolute tolerance 1e-9, relative 1e-8, allowing for solver and BLAS differences). It separately checks 178 positive gap lower estimates and 218 cases consistent with equality within 1e-8. Run without -O. These floating-point tests do not certify the analytic claims. hardware.csv contains model outputs only.
