"""Figure 1 of the paper: (a) generic degree of the collocated zero polynomial (Theorem 3.3)
against the rank bound r for n = 8, m = 3; (b) zeros of the four-node DC microgrid
(Example 5.4, cases D1 and D2), read from logs/dc_microgrid_zeros.log.
Run:  python scripts/make_figure.py [output_folder]"""
import os, re, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

here = os.path.dirname(os.path.abspath(__file__))
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, '..', 'figures')
os.makedirs(out, exist_ok=True)

def d_star(r, n, m, real_conservative):
    k = n - m; s0 = min(r, k)
    if not real_conservative:
        return s0
    js = [j for j in range(0, s0 + 1) if (k - j) % 2 == 0]
    return max(js) if js else -1

def zeros_from_log(path):
    txt = open(path).read()
    blocks = re.findall(r'zeros \(1/s\): (.*)', txt)
    if len(blocks) != 2:
        raise SystemExit('FAIL: expected two zero lists in the log')
    res = []
    for b in blocks:
        zs = []
        for item in b.split(','):
            item = item.strip().replace(' ', '')
            m_ = re.fullmatch(r'([-+]?[\d.]+)(?:([-+][\d.]+)\*I)?', item)
            if not m_:
                raise SystemExit('FAIL: cannot read zero ' + item)
            zs.append(complex(float(m_.group(1)), float(m_.group(2) or 0)))
        res.append(zs)
    return res

n, m = 8, 3
rs = list(range(0, n + 1))
gen = [d_star(r, n, m, False) for r in rs]
rc = [d_star(r, n, m, True) for r in rs]
# checks against Definition 3.1 of the paper
if gen != [min(r, 5) for r in rs] or rc[0] != -1 or rc[1] != 1 or rc[6] != 5:
    raise SystemExit('FAIL: generic degree table')

D1, D2 = zeros_from_log(os.path.join(here, '..', 'logs', 'dc_microgrid_zeros.log'))
if len(D1) != 8 or len(D2) != 4 or 0j not in D1 or 0j not in D2:
    raise SystemExit('FAIL: microgrid zero counts')

plt.rcParams.update({'font.size': 9, 'font.family': 'serif', 'mathtext.fontset': 'cm'})
fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.0), constrained_layout=True)
a = ax[0]
a.plot(rs, gen, 'o-', color='#1f77b4', lw=1.6, ms=5, label=r'sdH, dH (both fields); H over $\mathbb{C}$')
a.plot(rs, rc, 's--', color='#d62728', lw=1.4, ms=5, label=r'H over $\mathbb{R}$ (parity rule)')
a.axhline(0, color='0.6', lw=0.6)
a.annotate(r'$p\equiv 0$', xy=(0, -1), xytext=(0.6, -0.9), color='#d62728', fontsize=8)
a.set_xlabel(r'rank bound $r$ ($n=8$, $m=3$)')
a.set_ylabel(r'generic degree $d_\star$')
a.set_xticks(rs); a.set_yticks(range(-1, 6)); a.set_ylim(-1.5, 5.8)
a.set_title('(a) Generic number of zeros', fontsize=9)
a.legend(fontsize=7, loc='lower right', frameon=False)
a.grid(alpha=0.25)
b = ax[1]
s = 1e-4
b.axvline(0, color='0.6', lw=0.6); b.axhline(0, color='0.6', lw=0.6)
b.plot([z.real * s for z in D1 if z != 0], [z.imag * s for z in D1 if z != 0], 'o', color='#1f77b4', ms=6, mfc='none', mew=1.4, label=r'D1: RL lines, $\deg p=8$')
b.plot([z.real * s for z in D2 if z != 0], [z.imag * s for z in D2 if z != 0], 's', color='#2ca02c', ms=5, label=r'D2: R lines, $\deg p=4$')
b.plot([0], [0], '*', color='#d62728', ms=11, label=r'$p(0)=0$ for all positive element values')
b.set_xlabel(r'Re $\lambda$ ($10^4\,\mathrm{s}^{-1}$)'); b.set_ylabel(r'Im $\lambda$ ($10^4\,\mathrm{s}^{-1}$)')
b.set_xlim(-5.6, 0.6); b.set_ylim(-3.0, 3.0)
b.set_title('(b) Zeros of the four-node DC microgrid', fontsize=9)
b.legend(fontsize=7, loc='upper left', frameon=True, framealpha=0.9)
b.grid(alpha=0.25)
for ext, kw in (('pdf', {}), ('png', {'dpi': 600})):
    fig.savefig(os.path.join(out, 'figure1.' + ext), **kw)
print('Figure written to', os.path.abspath(out))
print('generic degree (sdH/dH, H over C):', gen)
print('generic degree (H over R):', rc)
print('RESULT: PASS')
