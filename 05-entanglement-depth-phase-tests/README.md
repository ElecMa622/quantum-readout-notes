# Working paper 5

AI-assisted research draft. No peer review or hardware measurements. paper.md is the editable manuscript. Reference output tables and test_k.py cover the depth extension. The four-site illustration is a reanalysis of an earlier simulation.

Use a fresh Python 3.9 environment with NumPy 1.26.4. Run python -Werror test_k.py with assertions enabled in a new directory. The script writes partition.csv, walk.csv, stress.csv, loops.csv and budget24.csv. sector/fixed = 1 restricts the input to half filling. The last two stress columns must not exceed 1e-7. Ratio checks are relative to the number of sites in a preparation group. Rows use sparse distributions and do not exhaust the continuous family. Float roundoff can vary by LAPACK implementation.

For the archived illustration use the pinned dependencies in illustration/requirements.txt in a separate environment. From illustration run python check.py. The script reconstructs blind decisions from the stored local simulation results, checks the per-shot plan and rejects malformed records. The summary of 60J tests at the end refers to earlier tests, not the new 60K sample. No external jobs are needed.
