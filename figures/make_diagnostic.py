"""Generate figures/diagnostic.png from witnesses/w8_31.txt."""
import math
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.ticker import FuncFormatter
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
WITNESS_PATH = ROOT / 'witnesses' / 'w8_31.txt'
OUT_PATH = ROOT / 'figures' / 'diagnostic.png'

ink = '#132e43'
blue = '#1c6681'
red = '#c04532'
soft = '#e6f0f4'

mpl.rcParams.update({
    'font.family': 'DejaVu Sans',
    'font.size': 11,
    'text.color': ink,
    'axes.labelcolor': ink,
    'xtick.color': ink,
    'ytick.color': ink,
})

lines = WITNESS_PATH.read_text().splitlines()
data = np.array([[int(x) for x in line] for line in lines])
assert data.shape == (31, 31), f'expected 31x31, got {data.shape}'
assert int(data.sum()) == 186, f'expected 186 red edges, got {int(data.sum())}'

# Verify exact PG(2, 5) incidence property (every column pair shares exactly 1 red row)
gram = data.T @ data
off_diag = gram - np.diag(np.diag(gram))
assert np.all(off_diag == 1 - np.eye(31, dtype=int)), 'expected PG(2, 5) incidence matrix'

# Exact 8-column common blue row distribution certified by verification/clean_verify.cpp
hist = [9300, 0, 372000, 1302000, 2938800, 2522625, 697500, 46500, 0]
assert sum(hist) == math.comb(31, 8) and len(hist) == 9

fig = plt.figure(figsize=(11.6, 5.7), facecolor='white')
fig.text(0.046, 0.92, 'The 31 by 31 coloring for BR(2, 8) = 32', fontsize=20, weight='bold')
fig.text(0.046, 0.86, 'Every column pair shares one red row. No eight columns share eight blue rows.', fontsize=12)

ax = fig.add_axes([0.048, 0.18, 0.313, 0.62])
ax.imshow(data, cmap=ListedColormap([soft, red]), interpolation='nearest')
ax.set_xticks([0, 10, 20, 30])
ax.set_yticks([0, 10, 20, 30])
ax.set_xlabel('Column index')
ax.set_ylabel('Row index')
ax.set_xticks(np.arange(0.5, 30, 1), minor=True)
ax.set_yticks(np.arange(0.5, 30, 1), minor=True)
ax.grid(which='minor', color='white', lw=0.45)
ax.tick_params(which='both', length=0)
for s in ax.spines.values():
    s.set_visible(False)

ax = fig.add_axes([0.46, 0.205, 0.51, 0.565])
ax.set_axisbelow(True)
ax.grid(axis='y', lw=0.75, color='#d8e2e6')
ax.bar(range(9), hist, width=0.72, color=blue)
ax.set_ylim(0, 3350000)
ax.set_xlim(-0.65, 8.65)
ax.set_yticks([0, 1e6, 2e6, 3e6])
ax.yaxis.set_major_formatter(FuncFormatter(lambda x, p: f'{int(x / 1e6)}M' if x else '0'))
ax.set_xticks(range(9))
ax.tick_params(length=0, pad=6)
ax.set_ylabel('Eight-column subsets')
ax.set_xlabel('Number of common blue rows', labelpad=8)
for idx, val in enumerate(hist):
    label = f'{val / 1e6:.2f}M' if val >= 1e6 else f'{val:,}'
    ax.text(
        idx,
        val + 58000,
        label,
        ha='center',
        va='bottom',
        fontsize=9,
        color=red if idx == 8 else ink,
        weight='bold' if idx == 8 else 'normal',
    )
ax.axvline(7.5, lw=1.25, ls='--', color=red)
ax.text(7.3, 3030000, 'Forbidden at 8', ha='right', va='center', color=red, fontsize=10)
for s in ax.spines.values():
    s.set_visible(False)

fig.text(0.046, 0.038, 'Red marks show the 186 incidences of PG(2, 5).', fontsize=10)
fig.text(0.46, 0.038, 'All 7,888,725 subsets checked. Exactly 46,500 share seven blue rows.', fontsize=10)

fig.savefig(OUT_PATH, dpi=180)
print(f'Wrote {OUT_PATH} ({OUT_PATH.stat().st_size} bytes)')
