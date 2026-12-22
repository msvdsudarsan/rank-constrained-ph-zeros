"""Exact checks for the zero-structure results of the paper:
  Part A  Theorem 3.8 (structure at infinity and two-sided degree bound) on random
          port-Hamiltonian systems of all three classes, with a non-port-Hamiltonian
          control that must violate the conclusions;
  Part B  Theorem 3.10 (generic simple zeros): explicit data with deg p = d_star and
          square-free p for every class, both fields, n <= 7, every m < n and every r;
  Part C  Theorem 4.2 (network theorem): random lumped networks with random ports; the
          graph criteria for p(0) != 0 and for deg p = s_I are compared with the exact
          zero polynomial, and a wrong criterion is shown to fail.
All arithmetic is exact (rationals and Gaussian rationals).
Run:  python scripts/zero_structure_checks.py [--fault]
--fault replaces the network criterion by one that ignores loops of lossless branches;
the comparison in Part C must then fail (Parts A and B are skipped in the fault run)."""
import sys, random, itertools
import sympy as sp
from sympy.polys.matrices import DomainMatrix
if not __debug__:
    raise SystemExit('Run without -O.')
FAULT = '--fault' in sys.argv
lam, mu = sp.symbols('lam mu')
I_ = sp.I
def fail(msg):
    print('FAIL:', msg); sys.exit(1)

def rosen(E, J, R, Q, B):
    n, m = E.shape[0], B.shape[1]
    A = (J - R) * Q
    Et = sp.diag(E, sp.zeros(m, m))
    At = sp.Matrix(sp.BlockMatrix([[A, -B], [B.H * Q, sp.zeros(m, m)]]))
    return Et, At          # S(lam) = lam*Et - At (equal to the Rosenbrock matrix up to signs of blocks)

def _det_poly(M):
    dM = DomainMatrix.from_Matrix(M)
    d = dM.det()
    return sp.Poly(dM.domain.to_sympy(d), lam)

def _rank(M):
    return DomainMatrix.from_Matrix(M).rank()

def zero_poly(E, J, R, Q, B):
    Et, At = rosen(E, J, R, Q, B)
    return _det_poly(lam * Et - At)

def inf_chain_counts(Et, At, jmax=3):
    """kappa_j = number of Jordan chains at infinity of length >= j (regular pencil)."""
    N = Et.shape[0]
    F0, F1 = Et, -At
    dims = [0]
    for j in range(1, jmax + 1):
        T = sp.zeros(N * j, N * j)
        for a in range(j):
            T[a*N:(a+1)*N, a*N:(a+1)*N] = F0
            if a >= 1:
                T[a*N:(a+1)*N, (a-1)*N:a*N] = F1
        dims.append(N * j - _rank(T))
    return [dims[j] - dims[j-1] for j in range(1, jmax + 1)]

# ------------------------------------------------------------------ Part A
random.seed(11)
def rint(a, b): return sp.Integer(random.randint(a, b))
def rand_ph(n, m, r, cls, cplx):
    E0 = sp.zeros(n, n)
    for i in range(r): E0[i, i] = 1
    G = sp.Matrix(r, r, lambda i, j: rint(-2, 2) + (I_ * rint(-1, 1) if cplx else 0))
    Q = sp.zeros(n, n); Q[:r, :r] = G * G.H + (sp.eye(r) if random.random() < 0.5 else sp.zeros(r, r))
    for i in range(r, n):
        for j in range(n):
            Q[i, j] = random.choice([0, 0, 1, -1, 2]) + (I_ * random.choice([0, 1]) if cplx else 0)
    K = sp.Matrix(n, n, lambda i, j: random.choice([0, 0, 1, -1, 2]) + (I_ * random.choice([0, 0, 1]) if cplx else 0))
    J = K - K.H
    if cls == 'H':
        R = sp.zeros(n, n)
    else:
        M = sp.Matrix(n, n, lambda i, j: random.choice([0, 0, 1, -1]))
        R = M * M.T + (sp.eye(n) if cls == 'dH' else sp.zeros(n, n))
    B = sp.Matrix(n, m, lambda i, j: random.choice([0, 0, 1, -1, 2]))
    while True:   # random invertible S, T (a congruence keeps the class)
        S = sp.Matrix(n, n, lambda i, j: rint(-1, 1)) + 3 * sp.eye(n)
        T = sp.Matrix(n, n, lambda i, j: rint(-1, 1)) + 3 * sp.eye(n)
        if _rank(S) == n and _rank(T) == n:
            break
    return S*E0*T, S*J*S.H, S*R*S.H, S.H.inv()*Q*T, S*B

def check_A(E, J, R, Q, B, expect_ok=True):
    n, m = E.shape[0], B.shape[1]
    r = E.rank()
    p = zero_poly(E, J, R, Q, B)
    if p.is_zero:
        return None
    d = p.degree()
    k = inf_chain_counts(*rosen(E, J, R, Q, B))
    ok = (k[2] == 0 and k[0] == n + m - r and k[1] == r - d and max(0, 2*r - n - m) <= d <= min(r, n - m))
    return ok, d, r, k

cnt = 0; lower_hits = 0
while cnt < (0 if FAULT else 160):
    n = random.randint(2, 5); m = random.randint(1, n - 1); r = random.randint(0, n)
    cls = random.choice(['H', 'sdH', 'dH']); cplx = random.random() < 0.3
    E, J, R, Q, B = rand_ph(n, m, r, cls, cplx)
    if _rank(Q) < n:
        continue
    res = check_A(E, J, R, Q, B)
    if res is None:
        continue
    ok, d, rr, k = res
    if not ok:
        fail('Theorem 3.8 violated: n=%d m=%d r=%d class=%s deg=%d chains=%s' % (n, m, rr, cls, d, k))
    lower_hits += (d == max(0, 2*rr - n - m) and 2*rr - n - m > 0)
    cnt += 1
if FAULT:
    print('Part A: random systems skipped in the fault run.')
else:
    print('Part A: %d random port-Hamiltonian systems (all classes, real and complex, Q invertible, p != 0):' % cnt)
    print('        index <= 2, exactly rk E - deg p blocks of size two at infinity, and the two-sided bound hold in every case;')
    print('        the lower bound 2 rk E - n - m > 0 was attained in %d of them.' % lower_hits)
# explicit attainment of the lower bound in the conservative class (Remark 3.9)
att = 0
for n in range(2, 8):
    for m in range(1, n):
        for r in range(0, n + 1):
            if m > r or (n - r) > (r - m):
                continue
            E = sp.diag(*([1]*r + [0]*(n - r))); J = sp.zeros(n, n)
            ports = list(range(m)); W = [i for i in range(n) if i not in ports]
            st = [i for i in W if i < r]; al = [i for i in W if i >= r]
            for a, b in zip(st, al):
                J[a, b] = -1; J[b, a] = 1
            B = sp.zeros(n, m)
            for c, i in enumerate(ports): B[i, c] = 1
            p = zero_poly(E, J, sp.zeros(n, n), sp.eye(n), B)
            if p.degree() != 2*r - n - m:
                fail('lower-bound example n=%d m=%d r=%d gives degree %d' % (n, m, r, p.degree()))
            att += 1
print('        explicit conservative data attain the lower bound in all %d admissible cases with n <= 7.' % att)
# failure control: a non-port-Hamiltonian system must break the conclusions
E = sp.diag(1, 1, 1, 0); A = sp.Matrix([[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0]])
B = sp.Matrix([0, 0, 0, 1]); C = sp.Matrix([[1, 0, 0, 0]])
Et = sp.diag(E, sp.zeros(1, 1)); At = sp.Matrix(sp.BlockMatrix([[A, -B], [-C, sp.zeros(1, 1)]]))
pc = _det_poly(lam*Et - At)
kc = inf_chain_counts(Et, At)
if not pc.is_zero and kc[2] == 0:
    fail('control: the unstructured system did not produce a chain of length 3 at infinity')
print('        control: an unstructured descriptor system with C != B^T Q has a chain of length >= 3 at infinity (counts %s), so the check can fail.' % kc[:3])

# ------------------------------------------------------------------ Part B
def d_star(n, m, r, cls, field):
    k = n - m; s0 = min(r, k)
    if cls != 'H' or field == 'C':
        return s0
    js = [j for j in range(s0 + 1) if (k - j) % 2 == 0]
    return max(js) if js else -1

def witness(n, m, r, cls, field):
    k = n - m; d = d_star(n, m, r, cls, field)
    storage = list(range(r)); alg = list(range(r, n))
    Wst = storage[:d]; Wal = alg[:k - d]
    W = Wst + Wal
    ports = [i for i in range(n) if i not in W]
    E = sp.diag(*([1]*r + [0]*(n - r)))
    J = sp.zeros(n, n); R = sp.zeros(n, n)
    if cls in ('sdH', 'dH'):
        for t, i in enumerate(range(n)): R[i, i] = t + 1
    elif field == 'C':
        for t, i in enumerate(W): J[i, i] = I_ * (t + 1)
    else:
        for t in range(0, len(Wst) - 1, 2):
            a, b = Wst[t], Wst[t+1]; J[a, b] = t + 1; J[b, a] = -(t + 1)
        for t in range(0, len(Wal) - 1, 2):
            a, b = Wal[t], Wal[t+1]; J[a, b] = 1; J[b, a] = -1
    B = sp.zeros(n, m)
    for c, i in enumerate(ports): B[i, c] = 1
    return E, J, R, sp.eye(n), B, d

nb = 0
for n in (range(2, 8) if not FAULT else []):
    for m in range(1, n):
        for r in range(0, n + 1):
            for cls, field in (('dH', 'R'), ('sdH', 'C'), ('H', 'C'), ('H', 'R')):
                E, J, R, Q, B, d = witness(n, m, r, cls, field)
                if d < 0:
                    continue
                p = zero_poly(E, J, R, Q, B)
                if p.is_zero or p.degree() != d:
                    fail('Part B degree: n=%d m=%d r=%d %s/%s' % (n, m, r, cls, field))
                if d >= 2 and sp.discriminant(p.as_expr(), lam) == 0:
                    fail('Part B multiple zero: n=%d m=%d r=%d %s/%s' % (n, m, r, cls, field))
                k = inf_chain_counts(*rosen(E, J, R, Q, B), jmax=3)
                if k[2] != 0 or k[1] != r - d or k[0] != n + m - r:
                    fail('Part B structure at infinity: n=%d m=%d r=%d %s/%s %s' % (n, m, r, cls, field, k))
                nb += 1
if FAULT:
    print('Part B: skipped in the fault run.')
else:
    print('Part B: %d explicit data sets (n <= 7, every m < n, every r, dH/sdH, complex H, real H): deg p = d_star,' % nb)
    print('        all zeros simple, and r - d_star blocks of size two at infinity in every case.')

# ------------------------------------------------------------------ Part C
def network(rng):
    N = rng.randint(1, 4)                 # nodes 1..N, ground 0
    C = [rng.choice([0, 0, 1, 2]) for _ in range(N)]
    cond = []
    for _ in range(rng.randint(0, 3)):
        a, b = rng.sample(range(N + 1), 2); cond.append((a, b, rng.choice([1, 2])))
    br = []
    for _ in range(rng.randint(1, 4)):
        a, b = rng.choice([rng.sample(range(N + 1), 2), [rng.randint(0, N)] * 2]) if rng.random() < 0.1 else rng.sample(range(N + 1), 2)
        L = rng.choice([0, 1, 1, 2]); rho = rng.choice([0, 1, 2]) if L > 0 else rng.choice([1, 2])
        br.append((a, b, L, rho))
    nb_ = len(br); n = N + nb_
    G = sp.zeros(N, N)
    for a, b, g in cond:
        for u, v in ((a, b), (b, a)):
            if u: G[u-1, u-1] += g
            if u and v: G[u-1, v-1] -= g
    Ainc = sp.zeros(N, nb_)
    for j, (a, b, L, rho) in enumerate(br):
        if a: Ainc[a-1, j] += 1
        if b: Ainc[b-1, j] -= 1
    E = sp.diag(*(C + [x[2] for x in br]))
    J = sp.Matrix(sp.BlockMatrix([[sp.zeros(N, N), -Ainc], [Ainc.T, sp.zeros(nb_, nb_)]]))
    R = sp.diag(G, sp.diag(*[x[3] for x in br])) if nb_ else G
    m = rng.randint(1, n - 1) if n >= 2 else 0
    ports = sorted(rng.sample(range(n), m)) if m else []
    return N, C, cond, br, E, J, R, ports

class DSU:
    def __init__(s, items): s.p = {x: x for x in items}
    def f(s, x):
        while s.p[x] != x:
            s.p[x] = s.p[s.p[x]]; x = s.p[x]
        return x
    def u(s, a, b):
        a, b = s.f(a), s.f(b)
        if a == b: return False
        s.p[a] = b; return True

def criterion_origin(N, C, cond, br, ports, ignore_lossless_loops=False):
    gnd = 'G'
    node_port = {i + 1 for i in ports if i < N}
    br_port = {i - N for i in ports if i >= N}
    mp = lambda v: gnd if (v == 0 or v in node_port) else v
    verts = [gnd] + [v for v in range(1, N + 1) if v not in node_port]
    d = DSU(verts)
    for a, b, g in cond: d.u(mp(a), mp(b))
    lossless = DSU(verts); forest = True
    for j, (a, b, L, rho) in enumerate(br):
        if j in br_port: continue
        d.u(mp(a), mp(b))
        if rho == 0 and not lossless.u(mp(a), mp(b)):
            forest = False
    grounded = all(d.f(v) == d.f(gnd) for v in verts)
    return grounded and (forest or ignore_lossless_loops)

def criterion_degree(N, C, cond, br, ports):
    gnd = 'G'
    node_port = {i + 1 for i in ports if i < N}
    br_port = {i - N for i in ports if i >= N}
    alg = [v for v in range(1, N + 1) if v not in node_port and C[v-1] == 0]
    mp = lambda v: v if v in alg else gnd
    d = DSU([gnd] + alg)
    for a, b, g in cond: d.u(mp(a), mp(b))
    for j, (a, b, L, rho) in enumerate(br):
        if j in br_port or L > 0: continue
        d.u(mp(a), mp(b))
    s = sum(1 for v in range(1, N + 1) if v not in node_port and C[v-1] > 0) + \
        sum(1 for j, x in enumerate(br) if j not in br_port and x[2] > 0)
    return all(d.f(v) == d.f(gnd) for v in alg), s

rng = random.Random(5)
nc = 0; zero_at_0 = 0; deg_short = 0; mism = 0
while nc < 600:
    N, C, cond, br, E, J, R, ports = network(rng)
    n = E.shape[0]
    if not ports or len(ports) >= n:
        continue
    B = sp.zeros(n, len(ports))
    for c, i in enumerate(ports): B[i, c] = 1
    p = zero_poly(E, J, R, sp.eye(n), B)
    crit0 = criterion_origin(N, C, cond, br, ports, ignore_lossless_loops=FAULT)
    critd, s = criterion_degree(N, C, cond, br, ports)
    p0 = p.eval(0) if not p.is_zero else 0
    if (p0 != 0) != crit0:
        mism += 1
        if not FAULT:
            fail('origin criterion: nodes=%d C=%s cond=%s br=%s ports=%s p=%s' % (N, C, cond, br, ports, p.as_expr()))
    if not p.is_zero and p.degree() > s:
        fail('degree bound s_I violated')
    if (not p.is_zero and p.degree() == s) != critd:
        fail('degree criterion: nodes=%d C=%s cond=%s br=%s ports=%s p=%s s=%d' % (N, C, cond, br, ports, p.as_expr(), s))
    zero_at_0 += (p0 == 0); deg_short += (p.is_zero or p.degree() < s)
    nc += 1
if FAULT:
    if mism == 0:
        fail('fault run: the wrong criterion was not detected')
    print('FAULT RUN: the criterion that ignores loops of lossless branches disagrees with p(0) in %d of %d networks.' % (mism, nc))
    print('RESULT: FAIL (as intended)'); sys.exit(1)
print('Part C: %d random networks (1-4 nodes, conductances, RL/L/R branches, random node and branch ports):' % nc)
print('        p(0) = 0 exactly when the graph criterion fails (%d cases with a zero at the origin);' % zero_at_0)
print('        deg p = s_I exactly when the high-frequency criterion holds (%d cases with deg p < s_I).' % deg_short)
print('RESULT: PASS')
