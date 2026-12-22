# Collocated invariant zeros of rank-constrained port-Hamiltonian descriptor systems

This repository holds the code and the full output for the paper

> **Generic collocated invariant zeros, controllability and stabilizability of rank-constrained port-Hamiltonian descriptor systems**
> Sri Venkata Durga Sudarsan Madhyannapu, Department of Mathematics, Dr. RVR NRI Institute of Technology (Deemed to be University), India.
> Prepared for submission to the *Journal of the Franklin Institute*.

The manuscript and its supplementary material are not included here; they will be linked once the paper is published. The supplementary material contains the proofs of the auxiliary lemmas and the full list of computational checks.
Everything below can be rerun on an ordinary computer with Python, and every script
checks its own results and stops with an error if any check fails.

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
- **Controllability and stabilizability (Theorems 4.4 and 4.5).** The rank thresholds at
  which the various controllability and stabilizability notions become generic are the same
  as for unstructured descriptor systems. In the critical case `l = n + m`, neither
  behavioural stabilizability nor its failure is generic.
- **Applications (Section 5).** Lumped RLC circuits (Examples 5.1 to 5.3, circuits A1, A2, B, C) and a four-node
  DC microgrid with the published element values of Cucuzzella et al. (2019) (Example 5.4, circuit D).
  The microgrid has a zero at the origin for **all** positive element values, because the line
  incidence matrix annihilates the all-ones vector. A whole family of physical networks
  therefore lies in the exceptional set of the minimum-phase result. A small shunt
  conductance removes this zero.

## Scripts and what each one reproduces

All computations use exact arithmetic (SymPy) over the rationals and the Gaussian rationals.
Each script ends with a non-zero exit status if a check fails, and refuses to run under `python -O`.

| Script | Paper item | What it checks | Run time |
|---|---|---|---|
| `scripts/stabilizability_zero_checks.py` | Theorem 3.3, Corollary 3.5, Lemmas 2.4, 4.2, 4.3 | Data of Theorem 3.3(c) (399 cases); degree bound and zero location on 300 random systems; `p = 0` for real conservative systems with `r = 0` and `n - m` odd; explicit witnesses in the critical case; planted faults | about 3 min |
| `scripts/witness_checks.py` | Lemma 4.1; proof of Theorems 4.4 and 4.5 | Rank data for free initializability, impulse controllability and strong controllability, and the data for G1 (1524 cases) | about 10 s |
| `scripts/rlc_worked_examples.py` | Examples 5.1 to 5.3 (circuits A1, A2, B, C) and their rows in Table 1 | Port-Hamiltonian structure, zero polynomial, its degree against the bound of Theorem 3.3, zeros, and comparison with the driving-point impedance | a few seconds |
| `scripts/berger_reis_mna_crosscheck.py` | Section 5, cross-check | The same circuits rebuilt in the modified nodal analysis form of Berger and Reis (J. Franklin Inst. 2014); the zero polynomials agree up to a constant factor | a few seconds |
| `scripts/dc_microgrid_zeros.py` | Example 5.4 (rows D1, D2 of Table 1) | Four-node DC microgrid with and without line inductances: zero polynomial against the zero dynamics, exact Routh test, `p(0) = 0` for all positive values, and removal of that zero by a shunt conductance | about 20 s |
| `scripts/make_figure.py` | Figure 1 | (a) generic degree of Theorem 3.3 against the rank bound for n = 8, m = 3; (b) the microgrid zeros, read from `logs/dc_microgrid_zeros.log`; writes `figures/figure1.pdf` and `figures/figure1.png` | a few seconds |
| `scripts/make_graphical_abstract.py` | Graphical abstract | Built from the same results as Figure 1; writes `figures/graphical_abstract.*` | a few seconds |

Main numbers reported in the paper and found in `logs/`:

- Microgrid D1 (resistive-inductive lines): `rank E = 12`, degree of `p` equal to 8, zeros (in units of 10^4 per second) at 0, -3.41, -1.75 ± 1.15i, -1.34 ± 1.78i, -1.63 ± 2.60i.
- Microgrid D2 (resistive lines): `rank E = 8`, degree of `p` equal to 4 (below the bound 8, as the paper explains), zeros (in units of 10^4 per second) at 0, -1.24, -1.87, -3.12.
- 1524 rank-data cases checked with 0 failures; 45 exact conservative witnesses in the critical case.

## How to run

Python 3.10 or later.

```
pip install -r requirements.txt
python scripts/stabilizability_zero_checks.py
python scripts/witness_checks.py
python scripts/rlc_worked_examples.py
python scripts/berger_reis_mna_crosscheck.py
python scripts/dc_microgrid_zeros.py
python scripts/make_figure.py
python scripts/make_graphical_abstract.py
```

Each check can be shown to fail on purpose. These runs plant a deliberate error and must end with a failure:

```
python scripts/witness_checks.py --fault
python scripts/rlc_worked_examples.py --fault
python scripts/berger_reis_mna_crosscheck.py --fault
python scripts/dc_microgrid_zeros.py --fault
```

`stabilizability_zero_checks.py` runs its own planted faults (Part 8 of its output).
The output of every run, including the planted-fault runs, is saved in `logs/`.

## Data

Component values in circuits A1, A2, B and C are symbolic; the numerical zeros use the value 1
for every element and are illustrations, not measured data. The microgrid values are those of
the simulation study in M. Cucuzzella, S. Trip, C. De Persis, X. Cheng, A. Ferrara and
A. van der Schaft, IEEE Trans. Control Syst. Technol. 27 (2019) 1583-1595,
doi:10.1109/TCST.2018.2834878 (Tables II and III); they are not measurements.

## Repository layout

```
scripts/   the Python scripts listed above
logs/      output of every run, including the planted-fault runs
figures/   Figure 1 (PDF and 600 dpi PNG) and the graphical abstract
requirements.txt
LICENSE
```

## How to cite

Please cite the paper (full reference to be added after publication):

S. V. D. S. Madhyannapu, Generic collocated invariant zeros, controllability and
stabilizability of rank-constrained port-Hamiltonian descriptor systems, prepared for
submission to the Journal of the Franklin Institute, 2026.

## Contact

Sri Venkata Durga Sudarsan Madhyannapu, ORCID 0009-0001-2126-6428, GitHub @msvdsudarsan.

## License

MIT, see `LICENSE`.
