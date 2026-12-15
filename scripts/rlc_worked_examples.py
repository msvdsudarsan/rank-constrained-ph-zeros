"""Worked examples for Theorem 3.3 on RLC circuits in modified nodal analysis form
(the port-Hamiltonian descriptor structure of Mehl-Mehrmann-Wojtylak 2018, Example 1),
with a current-source port: input u = injected current, output y = B^T x = port voltage.
Q = I, E = diag(capacitances, 0 for nodes without a capacitor, inductances).
Component values: symbolic, and the normalized illustrative values 1 (not measured data).
Exact arithmetic (sympy). Run:  python3 -I rlc_worked_examples.py      (add --fault for the failure control)"""
import sys, itertools
import sympy as sp
if not __debug__: raise SystemExit("Run without -O.")
s = sp.symbols('lambda')
FAULT = '--fault' in sys.argv

def fail(msg): raise SystemExit('FAIL: ' + msg)
def psd(M, strict=False):
    """strict: all leading principal minors > 0 (positive definite);
    otherwise: all principal minors >= 0 (positive semidefinite)."""
    k = M.shape[0]
    if strict:
        return all(sp.simplify(M[:i, :i].det()) > 0 for i in range(1, k + 1))
    return all(sp.simplify(M.extract(list(I), list(I)).det()) >= 0
               for size in range(1, k + 1) for I in itertools.combinations(range(k), size))

def dstar(n, m, r, cls):
    k = n - m; d = min(r, k)
    if cls == 'H':                      # real conservative: parity rule
        while d >= 0 and (d - k) % 2: d -= 1
    return d

def analyse(name, E, J, R, B, cls, subs):
    n, m = E.shape[0], B.shape[1]
    if not (J + J.T).is_zero_matrix: fail(name + ': J not skew')
    if not psd(E.subs(subs)): fail(name + ': E not >= 0')
    if cls == 'dH' and not psd(R.subs(subs), strict=True): fail(name + ': R not > 0')
    if cls == 'H' and not R.is_zero_matrix: fail(name + ': R not 0')
    r = E.rank()
    S = (s*E - (J - R)).row_join(B).col_join((-B.T).row_join(sp.zeros(m, m)))
    p = sp.factor(sp.expand(S.det()))
    d = dstar(n, m, r, cls)
    deg = sp.Poly(p, s).degree()
    if deg > d: fail(name + ': degree bound violated')
    pn = sp.Poly(sp.expand(p.subs(subs)), s)
    zeros = pn.nroots(n=20)
    if cls == 'dH' and not all(sp.re(z) < 0 for z in zeros): fail(name + ': dH zero not in open left half-plane')
    if cls == 'H':
        if not all(abs(sp.re(z)) < 1e-15 for z in zeros): fail(name + ': H zero off the imaginary axis')
        if sp.expand(p.subs(s, -s) - (-1)**(n + m) * p) != 0: fail(name + ': parity rule violated')
    # transfer function check: G(s) = B^T (sE - (J-R))^{-1} B ; its numerator zeros = invariant zeros here
    G = sp.factor(sp.simplify((B.T * (s*E - (J - R)).inv() * B)[0, 0]))
    num, den = sp.fraction(sp.together(G))
    detA = sp.factor((s*E - (J - R)).det())
    if sp.simplify(G - p / detA) != 0 and sp.simplify(G + p / detA) != 0:
        fail(name + ': p/det(sE-A) differs from the transfer function')
    print(f'{name}\n  class {cls}, n = {n}, m = {m}, rank E = {r}, n - m = {n-m}, predicted generic degree d* = {d}, actual degree = {deg}')
    print(f'  p(lambda) = {p}')
    print(f'  driving-point function y/u = {G}')
    print(f'  zeros at normalized values: ' + ', '.join(str(sp.N(z, 6)) for z in zeros))
    if cls == 'dH': print(f'  p(0) at normalized values = {sp.N(pn.eval(0), 6)} (non-zero, as Proposition 3.4 states)')
    return deg, d

C1, C2, L, L1, L2, G1, Ga, Gb, RL = sp.symbols('C1 C2 L L1 L2 G1 Ga Gb R_L', positive=True)
one = {v: 1 for v in (C1, C2, L, L1, L2, G1, Ga, Gb, RL)}
if FAULT: one = dict(one); one[RL] = -3   # planted fault: negative winding resistance

# Example A: lossy ladder with a node without capacitor (states V1, V2, V3, I_L).
# C1: node1-ground, leakage G1 at node 1, inductor L (series resistance R_L) node1->node2,
# C2: node2-ground, conductance Ga node2-node3, conductance Gb node3-ground; node 3 has no capacitor.
E = sp.diag(C1, C2, 0, L)
J = sp.zeros(4, 4); J[0, 3], J[3, 0], J[1, 3], J[3, 1] = -1, 1, 1, -1
R = sp.Matrix([[G1, 0, 0, 0], [0, Ga, -Ga, 0], [0, -Ga, Ga + Gb, 0], [0, 0, 0, RL]])
eA1 = analyse('Example A1 (port at node 1, a capacitive node)', E, J, R, sp.Matrix([1, 0, 0, 0]), 'dH', one)
eA2 = analyse('Example A2 (port at node 3, the node without capacitor)', E, J, R, sp.Matrix([0, 0, 1, 0]), 'dH', one)
# Example B: lossless LC network, node 1 without capacitor (states V1, V2, I1, I2):
# L1 node1->node2, C2 node2-ground, L2 node2-ground.
EB = sp.diag(0, C2, L1, L2)
JB = sp.zeros(4, 4); JB[0, 2], JB[2, 0], JB[1, 2], JB[2, 1], JB[1, 3], JB[3, 1] = -1, 1, 1, -1, -1, 1
eB = analyse('Example B (lossless, port at node 1, n - m odd)', EB, JB, sp.zeros(4, 4), sp.Matrix([1, 0, 0, 0]), 'H', one)
# Example C: lossless LC ladder (states V1, V2, I_L): C1 node1-ground, L node1->node2, C2 node2-ground.
EC = sp.diag(C1, C2, L)
JC = sp.zeros(3, 3); JC[0, 2], JC[2, 0], JC[1, 2], JC[2, 1] = -1, 1, 1, -1
eC = analyse('Example C (lossless ladder, port at node 1, n - m even)', EC, JC, sp.zeros(3, 3), sp.Matrix([1, 0, 0]), 'H', one)
print('Summary (actual degree, d*):', {'A1': eA1, 'A2': eA2, 'B': eB, 'C': eC})
print('All worked-example checks passed.')
