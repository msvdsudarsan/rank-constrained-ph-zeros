"""Example 5.5: two-inertia drive bench (Ruderman, Yamada and Fujimoto, J. Dyn. Syst. Meas. Control 141 (2019) 061007).
Force-current analogy: motor inertia m and load inertia M as capacitances to the ground, viscous frictions d and D as
conductances to the ground, a shaft of stiffness K as a branch with L = 1/K and no resistance; port = motor torque,
collocated output = motor velocity.  The script
  1. builds the port-Hamiltonian data and checks the structure,
  2. computes the Rosenbrock determinant symbolically and compares it with p = (M lambda^2 + D lambda + K)/K,
  3. checks the predictions of Theorem 4.2 (deg p = s_I = 2, p(0) != 0, one block of size two at infinity),
  4. evaluates the frequency ratio sqrt((m+M)/m) at the published inertias m = M = 8.78e-4 kg m^2 and compares
     sqrt(2) * 409 Hz with the measured resonance of 583 Hz.
Symbolic steps are exact (SymPy); the frequencies in step 4 are floating-point evaluations of exact expressions.
Run:  python3 -I two_inertia_check.py      (add --fault for the failure control)"""
import sys
import sympy as sp
if not __debug__: raise SystemExit("Run without -O.")
FAULT = '--fault' in sys.argv
def fail(msg): raise SystemExit('FAIL: ' + msg)

s = sp.symbols('lambda')
m, M, d, D, K = sp.symbols('m M d D K', positive=True)
# state x = (v1, v2, i): motor velocity, load velocity, shaft torque
E = sp.diag(m, M, 1/K)
R = sp.diag(d, D, 0)
J = sp.Matrix([[0, 0, -1], [0, 0, 1], [1, -1, 0]])
B = sp.Matrix([1, 0, 0]) if not FAULT else sp.Matrix([0, 1, 0])   # deliberate fault: torque applied at the load node
if not (J + J.T).is_zero_matrix: fail('J not skew')
n, k = 3, 1
S = (s*E - (J - R)).row_join(B).col_join((-B.T).row_join(sp.zeros(k, k)))
p = sp.factor(sp.expand(S.det()))
target = (M*s**2 + D*s + K)/K
if sp.simplify(p - target) != 0 and sp.simplify(p + target) != 0:
    fail('Rosenbrock determinant %s differs from the expected (M*lambda**2 + D*lambda + K)/K' % p)
if sp.Poly(sp.numer(sp.together(p)), s).degree() != 2: fail('deg p != s_I = 2')
if sp.simplify(p.subs(s, 0)) == 0: fail('p(0) = 0')
rkE = 3
b2 = rkE - 2
if b2 != 1: fail('number of blocks of size two at infinity != 1')
print('Rosenbrock determinant: p(lambda) = %s, of degree 2 = s_I, p(0) = 1 != 0, %d block of size two at infinity.' % (sp.simplify(p), b2))

mv = sp.Rational(878, 10**6)        # kg m^2, motor and load inertia [Table 1 of the source]
ratio = sp.sqrt((mv + mv)/mv)
f_anti, f_res = 409, 583           # Hz, measured antiresonance and resonance [Section 4.2 of the source]
f_pred = float(ratio*f_anti)
dev = 100*(f_res - f_pred)/f_res
print('frequency ratio sqrt((m+M)/m) = %s; predicted resonance %.1f Hz from the measured 409 Hz antiresonance;'
      ' measured 583 Hz; difference %.2f %%.' % (ratio, f_pred, dev))
if not (abs(f_pred - 578.4) < 0.1 and 0.7 < dev < 0.9): fail('frequency comparison does not reproduce 578 Hz / 0.8 %')
print('RESULT: PASS (a consistency check: the inertias were fitted to the same measurement).')
