"""Collocated invariant zeros of the four-node DC microgrid of Cucuzzella, Trip, De Persis,
Cheng, Ferrara and van der Schaft, IEEE Trans. Control Syst. Technol. 27 (2019) 1583-1595
(arXiv:1708.04608v2): model (3) of that paper, topology of its Fig. 2, element values of its
Tables II and III (converter filters R_t, L_t, C_t; lines R_ij, L_ij).

Port-Hamiltonian descriptor form with Q = I and state x = (I_t, V, I):
  E = diag(L_t, C_t, L),  J - R = [[-R_t, -I, 0], [I, 0, B_inc], [0, -B_inc^T, -R]],
input u = buck converter output voltages, output y = B^T x = I_t (converter currents), m = 4.
Load currents I_L enter as an exogenous input and do not change the Rosenbrock pencil.
Variant RL : resistive-inductive lines (as in the source), rk E = 12.
Variant R  : line inductances neglected (resistive lines), rk E = 8.
Exact rational arithmetic (sympy). Run:  python3 -I dc_microgrid_zeros.py   (add --fault)"""
import sys, itertools
import sympy as sp
if not __debug__: raise SystemExit("Run without -O.")
lam = sp.symbols('lambda')
FAULT = '--fault' in sys.argv
def fail(msg): raise SystemExit('FAIL: ' + msg)
Rt = lambda x: sp.Rational(x)

# Tables II and III of the source (SI units)
R_t = [Rt('0.2'), Rt('0.3'), Rt('0.5'), Rt('0.1')]                    # ohm
L_t = [Rt('1.8')/1000, Rt('2.0')/1000, Rt('3.0')/1000, Rt('2.2')/1000]  # H
C_t = [Rt('2.2')/1000, Rt('1.9')/1000, Rt('2.5')/1000, Rt('1.7')/1000]  # F
lines = [(1, 2, Rt(70)/1000, Rt('2.1')/10**6), (2, 3, Rt(50)/1000, Rt('2.3')/10**6),
         (3, 4, Rt(80)/1000, Rt('2.0')/10**6), (1, 4, Rt(60)/1000, Rt('1.8')/10**6)]
N, M = 4, len(lines)
Binc = sp.zeros(N, M)
for k, (i, j, _, _) in enumerate(lines):
    Binc[i-1, k] = 1; Binc[j-1, k] = -1
if (sp.ones(1, N) * Binc) != sp.zeros(1, M): fail('incidence matrix')

def model(line_L=True, shunt=None):
    n = 2*N + M
    Lmat = sp.diag(*[l[3] for l in lines]) if line_L else sp.zeros(M, M)
    E = sp.diag(sp.diag(*L_t), sp.diag(*C_t), Lmat)
    J = sp.zeros(n, n)
    J[0:N, N:2*N] = -sp.eye(N); J[N:2*N, 0:N] = sp.eye(N)
    J[N:2*N, 2*N:] = Binc;      J[2*N:, N:2*N] = -Binc.T
    R = sp.diag(sp.diag(*R_t), sp.zeros(N, N), sp.diag(*[l[2] for l in lines]))
    if shunt is not None: R[N, N] = shunt               # control: conductance at node 1
    if FAULT and line_L: J[N, 2*N] = 2                  # planted fault: J no longer skew
    B = sp.zeros(n, N); B[0:N, 0:N] = sp.eye(N)
    return E, J, R, B

def principal_psd(Mx):
    k = Mx.shape[0]
    return all(Mx.extract(list(I), list(I)).det() >= 0
               for s in range(1, k+1) for I in itertools.combinations(range(k), s)
               if any(Mx[i, i] != 0 for i in I) or s == 1)

def hurwitz(poly):
    """Routh test in exact arithmetic: True iff all roots in the open left half-plane."""
    c = sp.Poly(poly, lam).all_coeffs()
    if any(x <= 0 for x in c) if c[0] > 0 else any(x >= 0 for x in c): return False
    deg = len(c) - 1
    rows = [c[0::2], c[1::2] + [0]*(len(c[0::2]) - len(c[1::2]))]
    for _ in range(deg - 1):
        a, b = rows[-2], rows[-1]
        if b[0] == 0: return False
        new = [(b[0]*a[i+1] - a[0]*b[i+1]) / b[0] for i in range(len(a) - 1)] + [0]
        rows.append(new)
    return all(r[0] > 0 for r in rows[:deg+1]) if c[0] > 0 else all(r[0] < 0 for r in rows[:deg+1])

# self-test of the Routh routine on polynomials with known root location
for poly, expect in (((lam+1)**2, True), ((lam-1)*(lam+1), False), (lam**2+1, False),
                     ((lam+1)*(lam**2-lam+5), False), (-(lam+2)*(lam+3), True),
                     (lam**3+lam**2+2*lam+8, False), ((lam+1)**3*(lam+2), True)):
    if hurwitz(sp.expand(poly)) != expect: fail('Routh routine self-test')

def analyse(name, E, J, R, B, cls):
    n, m = E.shape[0], B.shape[1]
    if not (J + J.T).is_zero_matrix: fail(name + ': J not skew-symmetric')
    if any(E[i, j] != 0 for i in range(n) for j in range(n) if i != j) or any(E[i, i] < 0 for i in range(n)):
        fail(name + ': E not diagonal >= 0')
    if not (R == R.T and all(R[i, i] >= 0 for i in range(n)) and R.is_diagonal()): fail(name + ': R not diagonal >= 0')
    if cls == 'sdH' and R.det() != 0: fail(name + ': expected singular R (semi-dissipative)')
    r = E.rank(); k = n - m; d = min(r, k)
    S = (lam*E - (J - R)).row_join(B).col_join((-B.T).row_join(sp.zeros(m, m)))
    p = sp.Poly(sp.expand(S.det()), lam)
    if p.degree() > d: fail(name + ': degree bound of Theorem 3.3(b) violated')
    # independent route: zero dynamics with I_t = 0
    Ct = sp.diag(*C_t)
    if E[2*N, 2*N] != 0:
        Lm = E[2*N:, 2*N:]; Rl = R[2*N:, 2*N:]
        Az = sp.zeros(N + M, N + M)
        Az[0:N, 0:N] = -Ct.inv()*R[N:2*N, N:2*N]; Az[0:N, N:] = Ct.inv()*Binc
        Az[N:, 0:N] = -Lm.inv()*Binc.T;            Az[N:, N:] = -Lm.inv()*Rl
    else:
        Rl = R[2*N:, 2*N:]
        Az = -Ct.inv()*(R[N:2*N, N:2*N] + Binc*Rl.inv()*Binc.T)
    q = Az.charpoly(lam)
    if sp.expand(p.monic().as_expr() - q.as_expr()) != 0: fail(name + ': pencil and zero dynamics disagree')
    roots = sorted(sp.Poly(p.monic(), lam).nroots(n=30), key=lambda z: (sp.re(z), sp.im(z)))
    return r, d, p, roots

out = []
for name, lineL in (('RL', True), ('R', False)):
    E, J, R, B = model(lineL)
    r, d, p, roots = analyse(name, E, J, R, B, 'sdH')
    if p.eval(0) != 0: fail(name + ': expected a zero at lambda = 0')
    rest = sp.quo(p.as_expr(), lam, lam)
    if sp.Poly(rest, lam).eval(0) == 0: fail(name + ': zero at 0 is not simple')
    if not hurwitz(rest): fail(name + ': remaining zeros not in the open left half-plane')
    out.append((name, r, d, p.degree(), roots))
    print(f'{name}: n={E.shape[0]} m=4 rk E={r} n-m={E.shape[0]-4} d*={d} deg p={p.degree()}')
    print('   zeros (1/s):', ', '.join(sp.N(z, 6).__str__() for z in roots))
    print('   simple zero at 0; remaining zeros pass the exact Routh test (open left half-plane)')

# control: a shunt conductance of 1/100 S at node 1 (R > 0 on the voltage block entry) removes the zero at 0
E, J, R, B = model(True, shunt=sp.Rational(1, 100))
S = (lam*E - (J - R)).row_join(B).col_join((-B.T).row_join(sp.zeros(4, 4)))
if sp.expand(S.det()).subs(lam, 0) == 0: fail('control: shunt conductance should give p(0) != 0')
print('control: with a 0.01 S shunt conductance at node 1, p(0) != 0')

# symbolic: p(0) = 0 for all positive element values (charge conservation, 1^T B_inc = 0)
sy = sp.symbols('a1:5 b1:5 c1:5 g1:5 h1:5', positive=True)
Es = sp.diag(*sy[0:4], *sy[8:12], *sy[16:20]); Js = J
Rs = sp.diag(*sy[4:8], 0, 0, 0, 0, *sy[12:16])
Ss = (-(Js - Rs)).row_join(B).col_join((-B.T).row_join(sp.zeros(4, 4)))
if sp.simplify(Ss.det()) != 0: fail('symbolic: p(0) should vanish identically')
print('symbolic: p(0) = 0 for every choice of positive element values')
if out[0][3] != out[0][2] or out[1][3] >= out[1][2]: fail('degree pattern')
print('RESULT: PASS')
