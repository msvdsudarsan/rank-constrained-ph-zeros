# Zeros of rank-constrained port-Hamiltonian descriptor systems

This repository holds the code and the full output for the paper

> **Zeros of rank-constrained port-Hamiltonian descriptor systems: generic structure, two-graph tests for circuits, and controllability and stabilizability thresholds**
> Sri Venkata Durga Sudarsan Madhyannapu (corresponding author), K. G. R. Deepthi, A. Rushi Kesava, A. Kiran Kumar, G. Ravi, Nimmala Gouthami, Kankipati Subbarao.
> Dr. RVR NRI Institute of Technology (Deemed to be University); Vishnu Institute of Technology, Bhimavaram; Marri Laxman Reddy Institute of Technology and Management (Autonomous), Dundigal, Hyderabad; S R K R Engineering College, Bhimavaram; Malla Reddy Engineering College and Management Sciences (Autonomous), Kistapur, India.
> Prepared for submission to the *Journal of the Franklin Institute*.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25801223.svg)](https://doi.org/10.5281/zenodo.25801223)

Archived on Zenodo: https://doi.org/10.5281/zenodo.25801223

The same content is supplied to the editor and the referees as a code archive with the Supplementary Material. The manuscript and its supplementary material are not included here; they will be linked once the paper is published. The supplementary material contains the proofs of the auxiliary lemmas, the explicit data for the controllability classification and the full list of computational checks.
Everything below can be rerun on an ordinary computer with Python, and every verification
script checks its own results and stops with an error if any check fails.

## What the paper is about

Port-Hamiltonian descriptor systems

    d/dt (E x) = (J - R) Q x + B u,    y = B^* Q x,

with `J = -J^*`, `R = R^* >= 0` and `E^* Q = Q^* E >= 0`, are a standard way to model
energy-based networks such as electrical circuits and power grids. The matrix `E` is often
singular, because some network nodes carry no storage element. The paper asks what is true
for *almost every* such system once the rank of `E` is bounded by a number `r`, that is,
on the set of systems with `rank E <= r`. Three classes are treated, over the real and the
complex field: conservative (`R = 0`), semi-dissipative (`R >= 0`) and strictly dissipative
(`R > 0`).

## Main results

- **Zero location and degree (Theorem 3.3).** For square systems with `n` states and
  `m < n` inputs, the collocated zero polynomial has degree at most `min{r, n - m}`, and this
  degree is reached for almost every dissipative system and for complex conservative systems.
  For real conservative systems the polynomial is even or odd according to the parity of
  `n - m`, so the generic degree drops by one when `min{r, n - m}` and `n - m` differ in
  parity, and the polynomial vanishes identically when `r = 0` and `n - m` is odd.
  The zeros lie in the open left half-plane when `R > 0` and on the imaginary axis when `R = 0`.
- **Minimum phase (Corollary 3.5).** Strict minimum phase holds for almost every dissipative
  system at every rank bound. For conservative systems it holds generically only when `r = 0`
  (complex case) or `r <= 1` with `n - m` even (real case).
- **Structure at infinity and a lower bound (Theorem 3.8).** For *every* such system with a
  non-zero zero polynomial `p`, the Rosenbrock pencil has index at most two and exactly
  `rank E - deg p` Jordan blocks of size two at infinity. Hence
  `max{0, 2 rank E - n - m} <= deg p <= min{rank E, n - m}`. Unstructured descriptor systems
  have no such lower bound (a triple integrator is a counterexample, Remark 3.9).
- **Generic simple zeros (Theorem 3.10).** Whenever the generic degree is non-negative (that is,
  unless `p = 0` for every system of the set), almost every system has only simple zeros, and
  the full Weierstrass form of the Rosenbrock pencil is determined.
- **Graph criteria for electrical networks (Theorem 4.2, Corollary 4.3).** For network models with grounded
  capacitors, RL branches and conductances, two graphs built from the circuit decide, for all
  positive element values with a fixed pattern of vanishing elements, whether `deg p` reaches the number `s_I` of internal storage elements and
  whether `lambda = 0` is a zero. DC networks whose converters act through series branches and
  that have no internal path to ground have a zero at the origin for all positive element values;
  if their internal nodes are connected and their internal branches without resistance form a forest,
  one shunt conductance of any positive value removes it.
- **Controllability and stabilizability (Theorems 6.1 and 6.2).** The rank thresholds at
  which the various controllability and stabilizability notions become generic are the same
  in all three classes and over both fields; for the full rank bound they agree with those of
  unstructured descriptor systems. In the critical case `l = n + m`, `r >= 1`
  (`l` equations), neither behavioural stabilizability nor its failure is generic.
- **Applications (Section 5).** Lumped RLC circuits (Examples 5.1 to 5.3, circuits A1, A2, B, C) and a four-node
  DC microgrid with the published element values of Cucuzzella et al. (2019) (Example 5.4, circuit D), and a
  two-inertia drive bench with the measured frequency response of Ruderman et al. (2019) (Example 5.5, circuit E),
  used as a consistency check because the inertias were fitted to the same measurement.
  The microgrid has a zero at the origin for **all** positive element values, as Corollary 4.3
  predicts: the line incidence matrix annihilates the all-ones vector. A whole family of physical networks
  therefore lies in the complement of the relative generic set of the minimum-phase result. Since the internal
  nodes are connected and every internal branch has a resistance, one shunt conductance of any positive
  value removes this zero (Corollary 4.3).

## Scripts and what each one reproduces

All symbolic checks (zero polynomials, ranks, determinants, Routh tests) use exact arithmetic (SymPy) over the
rationals and the Gaussian rationals. Numerical roots, plotted zero locations and the frequencies of Example 5.5 are
floating-point evaluations of these exact expressions. Random data are drawn with the `random` module of Python and
fixed seeds (11 and 5 in `zero_structure_checks.py`; 7, 3, 11, 5 and 6 in `stabilizability_zero_checks.py`), so every
run gives the same cases.
Each script ends with a non-zero exit status if a check fails, and refuses to run under `python -O`.

| Script | Paper item | What it checks | Run time |
|---|---|---|---|
| `scripts/stabilizability_zero_checks.py` | Theorem 3.3, Corollary 3.5, Lemma 2.4, Lemmas S2.2 and S2.3 of the supplement | Data of Theorem 3.3(c) (399 cases); degree bound and zero location on 300 random systems; `p = 0` for real conservative systems with `r = 0` and `n - m` odd; explicit witnesses in the critical case; deliberate faults | about 3 min |
| `scripts/witness_checks.py` | Lemma S2.1 of the supplement; proof of Theorems 6.1 and 6.2 | Rank data for free initializability, impulse controllability and strong controllability, and the data for G1 (1524 cases) | about 10 s |
| `scripts/zero_structure_checks.py` | Theorems 3.8, 3.10, 4.2 and Remark 3.9 | 160 random port-Hamiltonian systems of all classes (structure at infinity and two-sided bound), the lower-bound data in all 43 admissible cases with n <= 7, a non-port-Hamiltonian control that must break the conclusions, the data of Theorem 3.10 in 520 cases (degree, simple zeros, structure at infinity), and the graph criteria of Theorem 4.2 against the exact zero polynomial on 600 random networks | about 10 min |
| `scripts/rlc_worked_examples.py` | Examples 5.1 to 5.3 (circuits A1, A2, B, C) and their rows in Table 1 | Port-Hamiltonian structure, zero polynomial, its degree against the bound of Theorem 3.3, zeros, and comparison with the driving-point impedance | a few seconds |
| `scripts/berger_reis_mna_crosscheck.py` | Section 5 and Supplement S3, cross-check | The same circuits rebuilt in the modified nodal analysis form of Berger and Reis (J. Franklin Inst. 2014); the zero polynomials agree up to a constant factor | a few seconds |
| `scripts/dc_microgrid_zeros.py` | Example 5.4 (rows D1, D2 of Table 1) | Four-node DC microgrid with and without line inductances: zero polynomial against the zero dynamics, exact Routh test, `p(0) = 0` for all positive values, and removal of that zero by a shunt conductance | about 20 s |
| `scripts/two_inertia_check.py` | Example 5.5 (row E of Table 1) | Rosenbrock determinant of the two-inertia bench, the graph predictions of Theorem 4.2, and the frequency ratio sqrt(2) at the published inertias (578.4 Hz predicted from the measured 409 Hz antiresonance, against the measured 583 Hz) | a few seconds |
| `scripts/make_figure.py` | Figure 1 | (a) generic degree of Theorem 3.3 against the rank bound for n = 8, m = 3; (b) the microgrid zeros, read from `logs/dc_microgrid_zeros.log`; writes `figures/figure1.pdf` and `figures/figure1.png` | a few seconds |
| `scripts/make_graphical_abstract.py` | Graphical abstract | Built from the same results as Figure 1; writes `figures/graphical_abstract.*` | a few seconds |

Main numbers reported in the paper and found in `logs/`:

- Microgrid D1 (resistive-inductive lines): `rank E = 12`, degree of `p` equal to 8, zeros (in units of 10^4 per second) at 0, -3.41, -1.75 ± 1.15i, -1.34 ± 1.78i, -1.63 ± 2.60i.
- Microgrid D2 (resistive lines): `rank E = 8`, degree of `p` equal to 4 (below the bound 8, as the paper explains), zeros (in units of 10^4 per second) at 0, -1.24, -1.87, -3.12.
- 1524 rank-data cases checked with 0 failures; 45 exact conservative witnesses in the critical case.
- Network criteria: 600 random networks, 224 with a zero at the origin and 130 with `deg p < s_I`, all decided correctly by the graphs; the deliberately wrong criterion (ignoring loops of lossless branches) fails on 57 of them.

## How to run

Python 3.12 or later (the checks were run with Python 3.13 and the versions pinned in `requirements.txt`: SymPy 1.14.0, NumPy 2.5.3, Matplotlib 3.11.2).

```
pip install -r requirements.txt
python scripts/stabilizability_zero_checks.py
python scripts/witness_checks.py
python scripts/zero_structure_checks.py
python scripts/rlc_worked_examples.py
python scripts/berger_reis_mna_crosscheck.py
python scripts/dc_microgrid_zeros.py
python scripts/two_inertia_check.py
python scripts/make_figure.py
python scripts/make_graphical_abstract.py
```

Of the nine scripts, seven are verification scripts, and each of them can be shown to fail on purpose. These runs insert a deliberate error and must end with a failure:

```
python scripts/witness_checks.py --fault
python scripts/zero_structure_checks.py --fault
python scripts/rlc_worked_examples.py --fault
python scripts/berger_reis_mna_crosscheck.py --fault
python scripts/dc_microgrid_zeros.py --fault
python scripts/two_inertia_check.py --fault
```

`stabilizability_zero_checks.py` runs its own deliberate faults (Part 8 of its output). The other two scripts, `make_figure.py` and `make_graphical_abstract.py`, produce the figures; they are not checks and have no fault run.
The output of every check run and every fault run, standard output and error messages together, is saved in `logs/`; the last line of each log gives the exit status (0 for a passed check, 1 for a fault run that failed as it should). The logs were produced in a fresh environment built from `requirements.txt`.

## Data

Component values in circuits A1, A2, B and C are symbolic; the numerical zeros use the value 1
for every element and are illustrations, not measured data. The microgrid values are those of
the simulation study in M. Cucuzzella, S. Trip, C. De Persis, X. Cheng, A. Ferrara and
A. van der Schaft, IEEE Trans. Control Syst. Technol. 27 (2019) 1583-1595,
doi:10.1109/TCST.2018.2834878 (Tables II and III); they are not measurements.

## Repository layout

```
scripts/   the Python scripts listed above
logs/      output of every check run and every fault run
figures/   Figure 1 (PDF and 600 dpi PNG) and the graphical abstract
requirements.txt
LICENSE
```

## How to cite

Please cite the paper (full reference to be added after publication):

S. V. D. S. Madhyannapu, K. G. R. Deepthi, A. Rushi Kesava, A. Kiran Kumar, G. Ravi, N. Gouthami, K. Subbarao, Zeros of rank-constrained port-Hamiltonian descriptor systems:
generic structure, two-graph tests for circuits, and controllability and stabilizability thresholds, prepared for
submission to the Journal of the Franklin Institute, 2026. Code: https://doi.org/10.5281/zenodo.25801223.

## Contact

Sri Venkata Durga Sudarsan Madhyannapu (corresponding author), ORCID 0009-0001-2126-6428, GitHub @msvdsudarsan.

## License

MIT, see `LICENSE`.
