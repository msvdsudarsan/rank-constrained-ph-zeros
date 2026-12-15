"""Cross-check of the worked-example circuits against the MNA model of Berger and Reis, J. Franklin Inst. 351 (2014).

Each circuit is rebuilt from its element incidence matrices in the MNA form
  sE - A = [[s A_C C A_C^T + A_R G A_R^T, A_L], [-A_L^T, s L]],  B = C^T = [-A_I; 0],
with one current source at the port (no voltage sources). The invariant-zero polynomial
det [[sE - A, -B], [-C, 0]] is compared with the polynomial p of the port-Hamiltonian model
used in rlc_worked_examples.py; they must agree up to a factor free of s.
This script checks the algebraic agreement only.
Run: python berger_reis_mna_crosscheck.py [--fault]   (--fault swaps one inductor for a capacitor)
"""
import sys
import sympy as sp

s = sp.symbols('lambda')
FAULT = '--fault' in sys.argv
C1, C2, L, L1, L2, G1, Ga, Gb, RL = sp.symbols('C1 C2 L L1 L2 G1 Ga Gb R_L', positive=True)

def inc(nodes, edges):
    """Reduced incidence matrix (ground = node 0 removed); edges as (from, to)."""
    M = sp.zeros(len(nodes), len(edges))
    for k, (a, b) in enumerate(edges):
        if a: M[nodes.index(a), k] = 1
        if b: M[nodes.index(b), k] = -1
    return M

def mna_zero_poly(nodes, caps, res, inds, isrc):
    AC, AR = inc(nodes, [e for e, _ in caps]), inc(nodes, [e for e, _ in res])
    AL, AI = inc(nodes, [e for e, _ in inds]), inc(nodes, [isrc])
    Cm = sp.diag(*[v for _, v in caps]) if caps else sp.zeros(0, 0)
    Gm = sp.diag(*[v for _, v in res]) if res else sp.zeros(0, 0)
    Lm = sp.diag(*[v for _, v in inds])
    ne, nL = len(nodes), len(inds)
    top = (s * AC * Cm * AC.T if caps else sp.zeros(ne, ne)) + (AR * Gm * AR.T if res else sp.zeros(ne, ne))
    P = top.row_join(AL).col_join((-AL.T).row_join(s * Lm))
    B = (-AI).col_join(sp.zeros(nL, 1))
    Ros = P.row_join(-B).col_join((-B.T).row_join(sp.zeros(1, 1)))
    return sp.expand(Ros.det())

# polynomials p printed by rlc_worked_examples.py (log of 15 Dec)
p_A1 = C2*Ga*L*s**2 + C2*Ga*RL*s + C2*Gb*L*s**2 + C2*Gb*RL*s + Ga*Gb*L*s + Ga*Gb*RL + Ga + Gb
p_A2 = (C1*C2*L*s**3 + C1*C2*RL*s**2 + C1*Ga*L*s**2 + C1*Ga*RL*s + C1*s + C2*G1*L*s**2
        + C2*G1*RL*s + C2*s + G1*Ga*L*s + G1*Ga*RL + G1 + Ga)
p_B = s*(C2*L1*L2*s**2 + L1 + L2)
p_C = C2*L*s**2 + 1

# Circuit A: series R_L expanded with an extra node 4 between L and R_L (an MNA model needs one element per branch).
nA = [1, 2, 3, 4]
capsA = [((1, 0), C1), ((2, 0), C2)]
resA = [((1, 0), G1), ((4, 2), 1/RL), ((2, 3), Ga), ((3, 0), Gb)]
indsA = [((1, 4), L)]
nB, capsB, indsB = [1, 2], [((2, 0), C2)], [((1, 2), L1), ((2, 0), L2)]
nC, capsC, indsC = [1, 2], [((1, 0), C1), ((2, 0), C2)], [((1, 2), L)]
if FAULT:   # planted fault: the inductor L2 of circuit B is replaced by a capacitor of the same value
    capsB, indsB = capsB + [((2, 0), L2)], [((1, 2), L1)]

cases = [('A1', nA, capsA, resA, indsA, (1, 0), p_A1), ('A2', nA, capsA, resA, indsA, (3, 0), p_A2),
         ('B', nB, capsB, [], indsB, (1, 0), p_B), ('C', nC, capsC, [], indsC, (1, 0), p_C)]
ok = True
for name, nodes, caps, res, inds, port, p in cases:
    q = mna_zero_poly(nodes, caps, res, inds, port)
    ratio = sp.simplify(q / p)
    match = q != 0 and not ratio.has(s)
    ok &= match
    zs = sp.Poly(q.subs({v: 1 for v in (C1, C2, L, L1, L2, G1, Ga, Gb, RL)}), s).nroots()
    print(f'{name}: MNA zero polynomial / p = {ratio}  ->  {"MATCH" if match else "MISMATCH"}; '
          f'zeros at unit values: {[sp.N(z, 5) for z in zs]}')
print('RESULT: PASS' if ok else 'RESULT: FAIL')
sys.exit(0 if ok else 1)
