# Collocated invariant zeros of rank-constrained port-Hamiltonian descriptor systems

Code and output for the paper "Generic collocated invariant zeros, controllability and
stabilizability of rank-constrained port-Hamiltonian descriptor systems"
(S. V. D. S. Madhyannapu, prepared for submission to the Journal of the Franklin Institute).

All computations use exact arithmetic (SymPy) over the rationals and the Gaussian rationals.
Each script stops with a non-zero exit status if a check fails and refuses to run under `python -O`.

| Script | What it checks | Run time |
|---|---|---|
| `scripts/stabilizability_zero_checks.py` | Data of Theorem 3.3(c) (399 cases), degree bound and zero location on 300 random systems, p = 0 for real conservative systems with r = 0 and n - m odd, Lemmas 2.4, 4.2 and 4.3, planted faults | about 3 min |
| `scripts/witness_checks.py` | Rank data of Lemma 4.1 and of G1 in the proof of Theorems 4.4 and 4.5 (1524 cases) | about 10 s |
| `scripts/rlc_worked_examples.py` | Circuits A1, A2, B and C of Section 5: zero polynomial, degree, zeros, comparison with the driving-point impedance | a few seconds |
| `scripts/berger_reis_mna_crosscheck.py` | The same circuits rebuilt in the modified nodal analysis form of Berger and Reis; the zero polynomials agree up to a constant factor | a few seconds |

Planted-fault runs (each must end with a failure):

```
python scripts/witness_checks.py --fault
python scripts/rlc_worked_examples.py --fault
python scripts/berger_reis_mna_crosscheck.py --fault
```

`stabilizability_zero_checks.py` runs its planted faults itself (Part 8 of its output).

## Reproduce

```
pip install -r requirements.txt
python scripts/stabilizability_zero_checks.py
python scripts/witness_checks.py
python scripts/rlc_worked_examples.py
python scripts/berger_reis_mna_crosscheck.py
```

The output of each run, including the planted-fault runs, is in `logs/`.
Component values in the circuit examples are symbolic; numerical zeros use the normalized value 1
for every element and are illustrations, not measured data.

## License

MIT, see `LICENSE`.
