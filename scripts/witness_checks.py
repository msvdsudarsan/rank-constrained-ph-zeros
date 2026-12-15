"""Exact check of the rank data used for free initializability, impulse
controllability and the rank part of strong controllability (Lemma 4.1 and the
data for G1 in the proof of Theorems 4.4 and 4.5).

For every l, n <= 6, m <= 3, every r <= min(l, n), the classes H (rho = 0) and
dH (rho = 1), over R and over C, the script builds the data of Lemma 4.1 in exact
arithmetic and checks
  * J = -J^*, R = rho I, E0^* Q Hermitian positive semidefinite, rank E0 = r;
  * rk[E, AZ, B] = min(l, n+m) and rk[E, A, B] = min(l, r+n+m);
  * the G1 data give rk[E, B] = min(l, r+m).
With --fault the block H of J is replaced by 0 after X is built; the rank identities must then fail
for some case, and the script exits with a non-zero status.
"""
import sys, itertools
import sympy as sp

if not __debug__:
    sys.exit("Refusing to run under python -O.")

FAULT = "--fault" in sys.argv

def omega(p):
    H = sp.zeros(p, p)
    for i in range(0, p - 1, 2):
        H[i, i + 1] = 1; H[i + 1, i] = -1
    return H

def is_psd(M):
    if M != M.H:
        return False
    k = M.shape[0]
    return all(sp.simplify(M.extract(list(I), list(I)).det()) >= 0
               for s in range(1, k + 1) for I in itertools.combinations(range(k), s))

def unit(p, i):
    v = sp.zeros(p, 1); v[i] = 1; return v

def build(l, n, m, r, rho, field):
    p, q = l - r, n - r
    E = sp.zeros(l, n)
    for i in range(r): E[i, i] = 1
    if p == 0:
        Q = sp.zeros(l, n); Q[:r, :r] = sp.eye(r)
        J = sp.zeros(l, l); R = rho * sp.eye(l); B = sp.zeros(l, m)
        return E, J, R, Q, B
    H = sp.I * sp.eye(p) if field == "C" else omega(p)
    N = H - rho * sp.eye(p)
    t = min(q, p - 1)
    X = sp.zeros(p, q)
    for j in range(t):
        sol, params = N.gauss_jordan_solve(unit(p, j))
        X[:, j] = sol.subs({s: 0 for s in params})
    cols = [unit(p, i) for i in range(t, p)]
    D = sp.zeros(p, m); C = sp.zeros(p, r)
    k = 0
    for j in range(m):
        if k < len(cols): D[:, j] = cols[k]; k += 1
    for j in range(r):
        if k < len(cols): C[:, j] = cols[k]; k += 1
    Q = sp.zeros(l, n); Q[:r, :r] = sp.eye(r); Q[r:, r:] = X
    if FAULT:  # planted fault: X is built for H, but J carries 0 in its place
        H = sp.zeros(p, p)
    J = sp.zeros(l, l); J[:r, r:] = -C.H; J[r:, :r] = C; J[r:, r:] = H
    R = rho * sp.eye(l)
    B = sp.zeros(l, m); B[r:, :] = D
    return E, J, R, Q, B

def g1_data(l, n, m, r, rho):
    p = l - r
    E = sp.zeros(l, n)
    for i in range(r): E[i, i] = 1
    B = sp.zeros(l, m)
    for j in range(min(p, m)): B[r + j, j] = 1
    return E, sp.zeros(l, l), rho * sp.eye(l), E.copy(), B

cases = fails = 0
for l, n, m in itertools.product(range(1, 7), range(1, 7), range(1, 4)):
    for r in range(0, min(l, n) + 1):
        for rho, field in [(0, "R"), (0, "C"), (1, "R"), (1, "C")]:
            E, J, R, Q, B = build(l, n, m, r, rho, field)
            A = (J - R) * Q
            Z = sp.zeros(n, n - r)
            for i in range(n - r): Z[r + i, i] = 1
            ok = (J == -J.H and R == rho * sp.eye(l) and E.rank() == r
                  and is_psd(E.H * Q)
                  and sp.Matrix.hstack(E, A * Z, B).rank() == min(l, n + m)
                  and sp.Matrix.hstack(E, A, B).rank() == min(l, r + n + m))
            if field == "R":
                ok = ok and all(x.is_real for x in list(J) + list(Q) + list(B))
            E1, J1, R1, Q1, B1 = g1_data(l, n, m, r, rho)
            ok = ok and is_psd(E1.H * Q1) and sp.Matrix.hstack(E1, B1).rank() == min(l, r + m)
            cases += 1
            if not ok:
                fails += 1
                if fails <= 5:
                    print(f"FAIL l={l} n={n} m={m} r={r} rho={rho} field={field}")

print(f"{cases} cases checked (l, n <= 6, m <= 3, every r, H and dH, real and complex), {fails} failures.")
if fails:
    print("RESULT: FAIL")
    sys.exit(1)
print("RESULT: PASS")
