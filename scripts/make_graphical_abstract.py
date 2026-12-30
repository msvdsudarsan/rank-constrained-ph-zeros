"""Graphical abstract for the paper, built from its own results: the generic degree of
Theorem 3.3 (n = 8, m = 3) and the zeros of the DC microgrid of Example 5.4 (Corollary 4.3),
read from logs/dc_microgrid_zeros.log.
Run:  python scripts/make_graphical_abstract.py [output_folder]"""
import os, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_figure import d_star, zeros_from_log   # also re-runs the checks of make_figure

here = os.path.dirname(os.path.abspath(__file__))
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, '..', 'figures')
os.makedirs(out, exist_ok=True)
n, m = 8, 3
rs = list(range(n + 1))
gen = [d_star(r, n, m, False) for r in rs]
rc = [d_star(r, n, m, True) for r in rs]
D1, D2 = zeros_from_log(os.path.join(here, '..', 'logs', 'dc_microgrid_zeros.log'))

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'cm', 'font.size': 12})
fig = plt.figure(figsize=(13.28, 5.31))
fig.text(0.5, 0.94, 'Port-Hamiltonian descriptor systems: how many invariant zeros, and where?',
         ha='center', fontsize=17, weight='bold', color='#1a3a5c')
fig.text(0.5, 0.875, r'$\frac{d}{dt}Ex=(J-R)Qx+Bu,\quad y=B^{*}Qx,\quad \mathrm{rk}\,E\leq r$',
         ha='center', fontsize=15)
fig.text(0.5, 0.825, r'Zero-structure results: square systems ($\ell=n$, $1\leq m<n$); controllability results: any $\ell$, $n$, $m$',
         ha='center', fontsize=11.5, style='italic', color='0.25')
ax1 = fig.add_axes([0.05, 0.13, 0.27, 0.62])
ax1.plot(rs, gen, 'o-', color='#1f77b4', lw=2, ms=6, label=r'dissipative; conservative over $\mathbb{C}$')
ax1.plot(rs, rc, 's--', color='#d62728', lw=1.8, ms=6, label=r'conservative over $\mathbb{R}$')
ax1.annotate(r'$p\equiv0$', xy=(0, -1), xytext=(0.6, -0.9), color='#d62728')
ax1.set_xlabel(r'rank bound $r$  ($n=8$, $m=3$)'); ax1.set_ylabel(r'generic degree $d_\star$')
ax1.set_xticks(rs); ax1.set_ylim(-1.5, 5.8); ax1.grid(alpha=0.25)
ax1.legend(fontsize=10, loc='lower right', frameon=False)
ax1.set_title('Generic zero count (Theorem 3.3)', fontsize=12)
ax2 = fig.add_axes([0.385, 0.13, 0.27, 0.62])
s = 1e-4
ax2.axvline(0, color='0.6', lw=0.6); ax2.axhline(0, color='0.6', lw=0.6)
ax2.plot([z.real*s for z in D1 if z != 0], [z.imag*s for z in D1 if z != 0], 'o', color='#1f77b4', mfc='none', mew=1.6, ms=8, label=r'RL lines: $\deg p=8$')
ax2.plot([z.real*s for z in D2 if z != 0], [z.imag*s for z in D2 if z != 0], 's', color='#2ca02c', ms=7, label=r'R lines: $\deg p=4$')
ax2.plot([0], [0], '*', color='#d62728', ms=15, label=r'$p(0)=0$ for all positive values (Cor. 4.3)')
ax2.set_xlim(-9.2, 0.6); ax2.set_ylim(-3, 3)
ax2.set_xlabel(r'Re $\lambda$ ($10^4\,\mathrm{s}^{-1}$)'); ax2.set_ylabel(r'Im $\lambda$ ($10^4\,\mathrm{s}^{-1}$)')
ax2.legend(fontsize=10, loc='upper left', framealpha=0.9); ax2.grid(alpha=0.25)
ax2.set_title('DC microgrid, published element values', fontsize=12)
msgs = [('Degree and parity', '$\\deg p=\\min\\{r,\\,n-m\\}$ and simple zeros generically\n(when $p\\neq0$); real conservative: parity rule'),
        ('Index and lower bound', 'index $\\leq2$ and $\\deg p\\geq\\max\\{0,\\,2\\,\\mathrm{rk}\\,E-n-m\\}$\nfor every system with $p\\neq0$'),
        ('Circuits', 'for each fixed pattern of vanishing elements,\ntwo graphs decide when the degree is\nmaximal and when $\\lambda=0$ is a zero'),
        ('Controllability and stabilizability', 'thresholds depend on $r$, $\\ell$, $n$, $m$,\nbut not on the class or the field')]
y = 0.735
for head, body in msgs:
    fig.text(0.70, y, head, fontsize=12.5, weight='bold', color='#1a3a5c')
    fig.text(0.70, y - 0.045, body, fontsize=11.5, va='top')
    y -= 0.165 if head != 'Circuits' else 0.205
for ext, kw in (('pdf', {}), ('png', {'dpi': 500}), ('tif', {'dpi': 500, 'pil_kwargs': {'compression': 'tiff_lzw'}})):
    fig.savefig(os.path.join(out, 'graphical_abstract.' + ext), **kw)
print('Graphical abstract written to', os.path.abspath(out))
print('RESULT: PASS')
