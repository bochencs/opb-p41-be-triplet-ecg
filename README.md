# Beryllium triplet dipole response

`submission/answer.json` contains four polarizabilities in atomic units. `Proof.md` gives the contractions, angular factors, signed interval correction, convergence tables and uncertainty estimates. `basis.npz` stores nonlinear parameters only, with no matrix elements, energies, transition strengths or polarizabilities.

## Recompute

Use Python 3.11 or newer with NumPy and SciPy, and a C++17 compiler. Run from this directory. The large dense solves are intended for a 32 GB host. Run the commands sequentially.

```sh
clang++ -std=c++17 -O3 -ffast-math -pthread -Wall -Wextra -Werror -shared ecg.cpp -o ecg.so
export WORKERS=8 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 components.py
python3 ladder.py diffuse
python3 ladder.py full
python3 ladder.py spectrum
python3 ladder.py cal
python3 ladder.py singlet
python3 ladder.py study
python3 ladder.py states
python3 refine.py
python3 "$FORMAT_CHECK" submission
```

Set `FORMAT_CHECK` to the task's `files/format_check.py` (or run the official checker in format-only mode). The local format check validates the submission schema only; the official intake bot evaluates the four submitted values against the hidden reference key. `format_check_output.txt` records the format-check output.

- `components.py` prints the static, dynamic and first-moment columns. Use the first entries of `zz` and `xx` and the second entry of `scalar`.
- `diffuse` prints the two P energies, S energy, upper interval, raw S polarizability, interval-corrected S polarizability, finite-field check, S TRK sum rule, and signed lower/upper pole contributions (`results/diffuse.txt`). The last number on the `states` line is the S submission value.
- `full` compares the two preceding spaces and performs finite fields and even-sector spectral sums. `spectrum` checks the signed odd-sector sum. `cal` and `singlet` cover He and Be. `study` and `states` reproduce the smaller ladders. `refine.py` compares analytic and finite-difference energy derivatives (`results/refine.txt`).

## Basis search

`python3 generate.py` starts a separate nonlinear search in a new `search` directory. It uses `run.py` for stochastic selection, `refine.py` for local optimization, `expand.py` and `enrich.py` for block growth, and `images.py` for angular transfer and radial scaling. The search is not required for the fixed-basis calculation. Selection and optimizer trajectories can vary with floating-point arithmetic. The archived parameters fix the precise spaces used for the tables.

Every row contains four radial coefficients, six pair coefficients in order 21, 31, 32, 41, 42, 43, and a zero-based angular label. The label identifies the polar coordinate or the second quadratic coordinate; the first quadratic coordinate is on electron four. The archive keys are `diffuse` (odd P), `wide` (initial S), `trace` (intermediate S), `dplus` (D), `aplus` (axial P), `hef`, `hepf` (He), `bef`, `beimage`, `becal` (Be singlet). Smaller spaces use row prefixes.
