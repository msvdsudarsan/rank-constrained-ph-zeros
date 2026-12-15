"""Exact checks for the stabilizability / invariant-zero study of rank-constrained
port-Hamiltonian descriptor systems  d/dt(Ex) = (J-R)Qx + Bu,  y = B^*Qx.
Run:  python3 stabilizability_zero_checks.py   (needs sympy, numpy)"""
import itertools, random
import sympy as sp, numpy as np
if not __debug__: raise SystemExit("Run without -O: the checks use assert statements.")
x = sp.symbols('x')
random.seed(7)

def psd(M):   # all principal minors >= 0 (exact)
    k = M.shape[0]
    return all(M.extract(list(I), list(I)).det() >= 0
               for s in range(1, k + 1) for I in itertools.combinations(range(k), s))

def pd(M):    # Sylvester criterion (exact)
    return all(M[:s, :s].det() > 0 for s in range(1, M.shape[0] + 1))

def ph_ok(E, J, R, Q, cls):
    S = E.T * Q
    ok = (J + J.T).is_zero_matrix and S == S.T and psd(S)
    if cls == 'H':
        return ok and R.is_zero_matrix
    return ok and R == R.T and pd(R)

# ---- Part 1: critical case l = n+m, explicit dH witnesses ------------------
def witness(n, m, r, rho, c):
    l, p, q = n + m, n + m - r, n - r
    E = sp.zeros(l, n); E[:r, :r] = sp.eye(r)
    Q = sp.zeros(l, n); Q[:r, :r] = sp.eye(r); Q[r:r+q, r:] = sp.eye(q)
    J = sp.zeros(l, l); R = rho * sp.eye(l); B = sp.zeros(l, m); B[r+q:, :] = sp.eye(m)
    if c:                       # coupling that pushes one zero into the right half-plane
        J[0, r+q] = c; J[r+q, 0] = -c; Q[r+q, 0] = 1
    return E, J, R, Q, B

cnt = 0
for n in range(1, 6):
    for m in range(1, 4):
        for r in range(1, n + 1):
            for (c, target) in ((0, lambda r: (x + 1)**r), (2, lambda r: (x - 1)*(x + 1)**(r - 1))):
                E, J, R, Q, B = witness(n, m, r, 1, c)
                assert ph_ok(E, J, R, Q, 'dH')
                P = (x*E - (J - R)*Q).row_join(B)
                assert sp.expand(P.det() - target(r)) == 0, (n, m, r, c)
                cnt += 1
print(f"Part 1: {cnt} exact dH witnesses with l=n+m verified (det = (x+1)^r and (x-1)(x+1)^(r-1)).")

# ---- Part 2: collocated invariant zeros, l = n -----------------------------
def rand_int(a, b, k=2):
    return sp.Matrix(a, b, lambda i, j: random.randint(-k, k))

def sample(n, m, r, cls):
    while True:
        E = sp.zeros(n, n); E[:r, :r] = sp.eye(r)
        G = rand_int(r, r); Q = sp.zeros(n, n)
        Q[:r, :r] = G.T * G; Q[r:, :r] = rand_int(n - r, r); Q[r:, r:] = rand_int(n - r, n - r)
        W = rand_int(n, n); J = W - W.T
        if cls == 'H':
            R = sp.zeros(n, n)
        else:
            V = rand_int(n, n); R = V.T * V + sp.eye(n)
        B = rand_int(n, m)
        if Q.det() != 0 and B.rank() == m:
            return E, J, R, Q, B

def rosenbrock_det(E, J, R, Q, B):
    n, m = E.shape[0], B.shape[1]
    S = (x*E - (J - R)*Q).row_join(B).col_join((-B.T*Q).row_join(sp.zeros(m, m)))
    return sp.Poly(sp.expand(S.det()), x)

def expected_deg(n, m, r, cls, field='R'):
    """d* of Theorem 3.3(b); -1 means that p vanishes identically."""
    d = min(r, n - m)
    if cls == 'H' and field == 'R' and (d - (n - m)) % 2:
        d -= 1
    return d

bad = 0; tot = 0; reached = set(); combos = set()
for n in range(2, 6):
    for m in range(1, n):
        for r in range(0, n + 1):
            for cls in ('H', 'dH'):
                combos.add((n, m, r, cls))
                for _ in range(3):
                    E, J, R, Q, B = sample(n, m, r, cls)
                    assert ph_ok(E, J, R, Q, cls)
                    p = rosenbrock_det(E, J, R, Q, B)
                    tot += 1
                    if expected_deg(n, m, r, cls) < 0:      # real H, r = 0, n - m odd
                        assert p.is_zero; reached.add((n, m, r, cls)); continue
                    if p.is_zero:
                        bad += 1; continue
                    d = p.degree()
                    assert d <= expected_deg(n, m, r, cls), (n, m, r, cls, d)
                    if d < expected_deg(n, m, r, cls):
                        bad += 1          # degenerate draw; generic degree not reached
                    else:
                        reached.add((n, m, r, cls))
                    if d:
                        roots = np.roots([float(cf) for cf in p.all_coeffs()])
                        if cls == 'dH':
                            assert roots.real.max() < -1e-9, (n, m, r, roots)
                        else:
                            assert np.abs(roots.real).max() < 1e-7 * max(1, np.abs(roots).max()), roots
                            assert sp.expand(p.as_expr().subs(x, -x) - (-1)**(n + m) * p.as_expr()) == 0
print(f"Part 2: {tot} exact Rosenbrock determinants; degree bound held in all, "
      f"generic degree reached in {tot - bad}; dH zeros in open left half-plane, H zeros on the imaginary axis.")
assert reached == combos, combos - reached
print(f"Generic degree attained by an exact witness in all {len(combos)} dimension/class cases.")


# ---- Part 3: all-dimension witnesses for Theorem 3.3(c) (Q = I, E = E0) ------
from functools import reduce
I = sp.I
def chain(l,rho):
    M=sp.zeros(l,l)
    for i in range(l-1): M[i,i+1]=1; M[i+1,i]=-1
    return M-rho*sp.eye(l)
def sympl(k):
    J=sp.zeros(k,k)
    for i in range(0,k-1,2): J[i,i+1]=1; J[i+1,i]=-1
    return J
def zwit(n,m,r,cls,field):
    k=n-m; s=min(r,k); E=sp.zeros(n,n); E[:r,:r]=sp.eye(r); J=sp.zeros(n,n); R=sp.zeros(n,n)
    if cls=='dH': R=sp.eye(n); Wi=list(range(k)); Bi=list(range(k,n))
    elif field=='C': Wi=list(range(k)); Bi=list(range(k,n)); 
    else:
        if (k-s)%2==0: Wi=list(range(k)); Bi=list(range(k,n))
        else: Wi=list(range(1,k+1)); Bi=[0]+list(range(k+1,n))
    if cls=='H':
        t=sum(1 for w in Wi if w<r)   # E-directions inside W
        blk=Wi[t:]                     # non-E directions in W
        if field=='C':
            for w in blk: J[w,w]=I
        else:
            Js=sympl(len(blk))
            for a,wa in enumerate(blk):
                for b,wb in enumerate(blk): J[wa,wb]=Js[a,b]
    B=sp.zeros(n,m)
    for c,i in enumerate(Bi): B[i,c]=1
    return E,J,R,sp.eye(n),B
def dstar(n,m,r,cls,field):
    k=n-m; s=min(r,k)
    if cls=='H' and field=='R':
        d=s if (s-k)%2==0 else s-1
        return d   # -1 means p identically 0
    return s
cnt=0
for n in range(2,8):
  for m in range(1,n):
    for r in range(0,n+1):
      for cls,field in (('dH','R'),('H','R'),('H','C')):
        E,J,R,Q,B=zwit(n,m,r,cls,field)
        assert (J+J.H).is_zero_matrix and R.is_hermitian and (E.H*Q).is_hermitian
        S=(x*E-(J-R)*Q).row_join(B).col_join((-B.H*Q).row_join(sp.zeros(m,m)))
        p=sp.expand(S.det()); d=dstar(n,m,r,cls,field)
        if d<0: assert p==0
        else: assert sp.Poly(p,x).degree()==d, (n,m,r,cls,field,p)
        cnt+=1
print(f'Part 3: {cnt} exact Theorem 3.3(c) witnesses (n <= 7, every m < n, every r, dH, real H, complex H): exact degree d* attained.')
# real H, r=0, n-m odd: random data gives p identically 0
import random; random.seed(3)
z=0
for n in range(2,7):
  for m in range(1,n):
    if (n-m)%2==0: continue
    for _ in range(3):
      W=sp.Matrix(n,n,lambda i,j:random.randint(-3,3)); J=W-W.T
      Q=sp.Matrix(n,n,lambda i,j:random.randint(-3,3)); B=sp.Matrix(n,m,lambda i,j:random.randint(-3,3))
      S=(-J*Q).row_join(B).col_join((-B.T*Q).row_join(sp.zeros(m,m)))
      assert S.det()==0; z+=1
print(f'Part 4: real H with r = 0 and n - m odd: p = 0 identically in all {z} random cases.')
# behavioural-controllability witnesses, l != n+m
def bwit(l,n,m,r,rho):
    p,q=l-r,n-r; E=sp.zeros(l,n); E[:r,:r]=sp.eye(r)
    Q=sp.zeros(l,n); Q[:r,:r]=sp.eye(r)
    for i in range(min(p,q)): Q[r+i,r+i]=1
    M=chain(l,rho); B=sp.zeros(l,m)
    if l<n+m: rows=list(range(min(l,n)-1,l))
    else: rows=list(range(n+1,n+m+1))
    for c,i in enumerate(rows): B[i,c]=1
    return E,M,Q,B
cb=0
for l in range(1,7):
 for n in range(1,6):
  for m in range(1,4):
   if l==n+m: continue
   for r in range(0,min(l,n)+1):
    for rho in (0,1):
     E,M,Q,B=bwit(l,n,m,r,rho)
     assert (E.T*Q).is_symmetric()
     P=(x*E-M*Q).row_join(B); N=min(l,n+m)
     mins=[]
     if l<n+m:
       for C in itertools.combinations(range(n+m),l): mins.append(sp.expand(P.extract(list(range(l)),list(C)).det()))
     else:
       for Rw in itertools.combinations(range(l),n+m): mins.append(sp.expand(P.extract(list(Rw),list(range(n+m))).det()))
     g=reduce(sp.gcd,[mm for mm in mins if mm!=0])
     assert sp.Poly(g,x).degree()==0, (l,n,m,r,rho,g)
     assert max(sp.Poly(mm,x).degree() for mm in mins if mm!=0)==r, (l,n,m,r,rho)
     cb+=1
print(f'Part 5: {cb} exact chain witnesses for behavioural controllability (l != n+m, l <= 6, n <= 5, m <= 3, every r, H and dH): gcd of maximal minors is 1 and a minor of exact degree r exists.')


# ---------------------------------------------------------------------------
# Part 6: explicit conservative (H) witness at l = n+m for Theorem S.
# J = [[C_r, e1 e_p^T], [-e_p e1^T, C_p]], Q = [[I_r, 0], [-e_p e1^T, [I_q;0]]],
# E = diag(I_r, 0), R = 0, B = [e_{r+1}, e_{n+2}, ..., e_l].
# Claim: det P(x) = c * charpoly(C_r - e1 e1^T), c != 0, so degree r, all roots Re < 0.
def chain0(k):
    C=sp.zeros(k,k)
    for i in range(k-1): C[i,i+1]=1; C[i+1,i]=-1
    return C
def hwit(n,m,r,flip=False):
    l=n+m; p=l-r; q=n-r
    J=sp.zeros(l,l); J[:r,:r]=chain0(r); J[0,l-1]=1; J[l-1,0]=-1; J[r:,r:]=chain0(p)
    Q=sp.zeros(l,n)
    for i in range(n): Q[i,i]=1
    Q[l-1,0]=-1
    E=sp.zeros(l,n); E[:r,:r]=sp.eye(r)
    cols=[r]+[r+s for s in range(q+1,p)]
    B=sp.zeros(l,m)
    for c_,i in enumerate(cols): B[i,c_]=1
    if flip: J=-J
    return E,J,Q,B
def hurwitz(poly):
    return all(sp.re(z)<0 for z in sp.Poly(poly,x).nroots(n=30))
ch=0
for n in range(1,6):
  for m in range(1,4):
    for r in range(1,n+1):
      E,J,Q,B=hwit(n,m,r)
      if not ((J+J.T).is_zero_matrix and (E.T*Q).is_symmetric()): raise SystemExit('Part 6 FAIL: pH constraints')
      d=sp.expand(((x*E-J*Q).row_join(B)).det())
      M=chain0(r)-sp.eye(r)[:,0]*sp.eye(r)[0,:]
      cp=(x*sp.eye(r)-M).det()
      ratio=sp.simplify(d/cp)
      if not (ratio.is_number and ratio!=0): raise SystemExit(f'Part 6 FAIL: det P not a multiple of charpoly {(n,m,r)}')
      if not hurwitz(d): raise SystemExit(f'Part 6 FAIL: root with Re >= 0 {(n,m,r)}')
      dm=sp.expand(((x*E+J*Q).row_join(B)).det())   # J -> -J
      if hurwitz(dm) or not all(sp.re(z)>0 for z in sp.Poly(dm,x).nroots(n=30)): raise SystemExit('Part 6 FAIL: mirror')
      ch+=1
print(f'Part 6: {ch} exact conservative witnesses at l = n+m (n <= 5, m <= 3, 1 <= r <= n): det P = c*charpoly(C_r - e1 e1^T), degree r, all zeros in the open left half-plane; J -> -J puts all zeros in the open right half-plane.')

# ---------------------------------------------------------------------------
# Part 7: Lemma 2.4 construction (rank increase inside the class), exact arithmetic.
# Normal form E = diag(I_r', 0) (l x n), Q = [[Q11, 0], [Q21, Q22]], Q11 Hermitian >= 0.
# E' = E + eps [0;x][0;y]^*, Q11' = Q11 + delta I, Q12' = eps a y^*, y = (x^* Q22')^*, a = Q21^* x.
def psd(M):
    k=M.shape[0]
    for size in range(1,k+1):
        for S_ in itertools.combinations(range(k),size):
            v=sp.nsimplify(M.extract(list(S_),list(S_)).det())
            if sp.re(v)<0 or sp.im(v)!=0: return False
    return True
def lemmaD(l,n,rp,field,rng,eta,mutate=None):
    ri=lambda: sp.Rational(rng.randint(-3,3)) + (sp.I*rng.randint(-3,3) if field=='C' else 0)
    G=sp.Matrix(rp,rp,lambda i,j: ri()); Q11=G.H*G
    if rp>0 and rng.random()<0.5: Q11=sp.zeros(rp,rp)          # singular Q11 case
    Q21=sp.Matrix(l-rp,rp,lambda i,j: ri()); Q22=sp.Matrix(l-rp,n-rp,lambda i,j: ri())
    if rng.random()<0.4: Q22=sp.zeros(l-rp,n-rp)                # Q22 = 0 case
    E=sp.zeros(l,n); E[:rp,:rp]=sp.eye(rp)
    Q=sp.zeros(l,n); Q[:rp,:rp]=Q11; Q[rp:,:rp]=Q21; Q[rp:,rp:]=Q22
    Q22p=Q22.copy()
    if Q22p.is_zero_matrix: Q22p[0,0]=eta
    j=[i for i in range(l-rp) if not Q22p[i,:].is_zero_matrix][0]
    xv=sp.zeros(l-rp,1); xv[j]=1
    y=(xv.H*Q22p).H; a=Q21.H*xv
    delta=eta; Q11p=Q11+delta*sp.eye(rp)
    s=(a.H*Q11p.inv()*a)[0] if rp>0 else 0
    eps=min(eta, 1/(1+sp.re(s)))
    if mutate=='no_Q12': Q12p=sp.zeros(rp,n-rp)
    else: Q12p=eps*a*y.H
    if mutate=='big_eps': eps=10*(1+sp.re(s)); Q12p=eps*a*y.H; Q11p=Q11
    Ep=E.copy(); Ep[rp:,rp:]+=eps*xv*y.H
    Qp=sp.zeros(l,n); Qp[:rp,:rp]=Q11p; Qp[:rp,rp:]=Q12p; Qp[rp:,:rp]=Q21; Qp[rp:,rp:]=Q22p
    H=sp.expand(Ep.H*Qp)
    ok = sp.expand(H-H.H).is_zero_matrix and psd(H) and Ep.rank()==rp+1
    small = max(abs(v) for v in list(Ep-E)+list(Qp-Q)) <= eta*max(1,max([abs(v) for v in list(a)+list(y)]+[1]))**2
    return ok and small
rng=random.Random(11); cd=0
for l in range(1,5):
  for n in range(1,5):
    for rp in range(0,min(l,n)):
      for field in ('R','C'):
        for _ in range(2):
          if not lemmaD(l,n,rp,field,rng,sp.Rational(1,100)): raise SystemExit(f'Part 7 FAIL {(l,n,rp,field)}')
          cd+=1
print(f'Part 7: {cd} exact Lemma 2.4 perturbations (l, n <= 4, every r\' < min(l,n), real and complex, singular Q11 and Q22 = 0 included): E\'*Q\' Hermitian PSD, rank r\'+1, perturbation of size O(eta) with eta = 1/100.')

# ---------------------------------------------------------------------------
# Part 8: failure controls. Each planted fault must make the corresponding check fail.
fc=[]
# (i) Part 3 check on a wrong witness: real H, k - s odd, but using the unshifted input set.
n_,m_,r_=5,2,2; k_=n_-m_
E_=sp.zeros(n_,n_); E_[:r_,:r_]=sp.eye(r_); J_=sp.zeros(n_,n_); blk=list(range(r_,k_)); Js=sympl(len(blk))
for a_,wa in enumerate(blk):
  for b_,wb in enumerate(blk): J_[wa,wb]=Js[a_,b_]
B_=sp.zeros(n_,m_)
for c_,i in enumerate(range(k_,n_)): B_[i,c_]=1
S_=(x*E_-J_).row_join(B_).col_join((-B_.T).row_join(sp.zeros(m_,m_)))
pp=sp.expand(S_.det()); fc.append(('unshifted real-H witness must miss degree d_H', pp==0 or sp.Poly(pp,x).degree()!=dstar(n_,m_,r_,'H','R')))
# (ii) Part 6 check with J -> -J must report a non-Hurwitz determinant.
E,J,Q,B=hwit(4,2,3,flip=True); fc.append(('flipped H witness must fail the Hurwitz test', not hurwitz(sp.expand(((x*E-J*Q).row_join(B)).det()))))
# (iii) Part 7 check without the Q12 compensation must fail; with a large eps must fail.
rng=random.Random(5); fails=0; tries=0
for _ in range(40):
    st=rng.getstate(); r1=lemmaD(3,3,1,'R',rng,sp.Rational(1,100),mutate='no_Q12'); tries+=1
    if not r1: fails+=1
fc.append(('Lemma 2.4 without Q12 compensation must fail in most draws', fails>=tries//2))
rng=random.Random(6); fails=sum(1 for _ in range(40) if not lemmaD(3,3,1,'R',rng,sp.Rational(1,100),mutate='big_eps'))
fc.append(('Lemma 2.4 with large eps must fail in some draws', fails>=1))
for name,okk in fc:
    if not okk: raise SystemExit('Part 8 FAIL: control did not fail: '+name)
print(f'Part 8: {len(fc)} failure controls: each planted fault was rejected by its check.')
print('All checks passed.')
