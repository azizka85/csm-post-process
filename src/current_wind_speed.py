r"""
Figure 11 from figure11_points.csv (written by table11_szcompas.py): daily points shown faintly, medians and
interquartile ranges in wind-speed bins, and least-squares power laws fitted to all daily points.
Usage: python figure11_binned.py [figure11_points.csv]
Writes Figure11.png, Figure11.pdf and figure11_bins.csv. Needs numpy, matplotlib.
"""
import sys, csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter, NullFormatter

BINS = [1.5, 3, 4, 5, 6, 7, 8, 9, 14]

rows = list(csv.DictReader(open(sys.argv[1] if len(sys.argv) > 1 else 'figure11_points.csv')))
W = np.array([float(r['wind']) for r in rows])
M = np.array([float(r['model_pct']) for r in rows]); S = np.array([float(r['sz_pct']) for r in rows])
bm = np.polyfit(np.log(W), np.log(M), 1); bs = np.polyfit(np.log(W), np.log(S), 1)
rng = np.random.default_rng(0)
boot = np.array([[np.polyfit(np.log(W[i]), np.log(M[i]), 1)[0], np.polyfit(np.log(W[i]), np.log(S[i]), 1)[0]]
                 for i in (rng.integers(0, len(W), len(W)) for _ in range(2000))])
ci = np.percentile(boot, [2.5, 97.5], axis=0)
print(f'{len(W)} points; model ~ W^{bm[0]:.2f} (95% {ci[0, 0]:.2f} to {ci[1, 0]:.2f}), '
      f'SZ-COMPAS ~ W^{bs[0]:.2f} (95% {ci[0, 1]:.2f} to {ci[1, 1]:.2f})')

stats = []
for lo, hi in zip(BINS[:-1], BINS[1:]):
    m = (W > lo) & (W <= hi)
    if m.sum() < 3:
        continue
    q = lambda a: np.percentile(a[m], [25, 50, 75])
    stats.append((lo, hi, int(m.sum()), np.median(W[m]), *q(M), *q(S)))
with open('figure11_bins.csv', 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['wind_from', 'wind_to', 'n', 'wind_median', 'model_p25', 'model_median', 'model_p75', 'sz_p25', 'sz_median', 'sz_p75'])
    for s in stats:
        w.writerow([f'{x:.3g}' for x in s])
st = np.array(stats)

fig, ax = plt.subplots(figsize=(5, 4.5))
ax.scatter(W, M, s=6, c='C0', alpha=0.15, lw=0)
ax.scatter(W, S, s=6, c='C1', alpha=0.15, lw=0, marker='s')
ax.errorbar(st[:, 3] * 0.97, st[:, 5], yerr=[st[:, 5] - st[:, 4], st[:, 6] - st[:, 5]], fmt='o', c='C0', ms=6, capsize=3,
            label=f'Present model ($\\propto W^{{{bm[0]:.2f}}}$)')
ax.errorbar(st[:, 3] * 1.03, st[:, 8], yerr=[st[:, 8] - st[:, 7], st[:, 9] - st[:, 8]], fmt='s', c='C1', ms=6, capsize=3,
            label=f'SZ-COMPAS ($\\propto W^{{{bs[0]:.2f}}}$)')
x = np.linspace(W.min(), W.max(), 50)
ax.plot(x, np.exp(np.polyval(bm, np.log(x))), 'C0-', lw=1.2)
ax.plot(x, np.exp(np.polyval(bs, np.log(x))), 'C1-', lw=1.2)
ax.set_xscale('log'); ax.set_yscale('log')
ax.set_xticks([2, 3, 4, 5, 6, 8, 10, 13]); ax.set_yticks([0.3, 0.5, 1, 2, 3])
for a in (ax.xaxis, ax.yaxis):
    a.set_major_formatter(ScalarFormatter()); a.set_minor_formatter(NullFormatter())
ax.set_xlabel('Wind speed (m s$^{-1}$)'); ax.set_ylabel('Current / wind speed at 1 m (%)')
ax.grid(True, which='major', alpha=0.3); ax.legend(fontsize=8, loc='lower left')
fig.tight_layout(); fig.savefig('Figure11.png', dpi=200); fig.savefig('Figure11.pdf')
print('written Figure11.png, Figure11.pdf, figure11_bins.csv')
