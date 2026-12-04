"""Graphical abstract of the applied paper: water saved by efficient irrigation under a national programme and under
targeting by sub-basin (southern Europe), and what each achieves (EU, single-level planner, Reference policy, means over
12 scenarios). Reads results/frag_eval/ and results/table_targeting.csv. Writes figures_awm/graphical_abstract.{png,pdf,tiff}
(2,400 x 900 px, landscape, as Elsevier asks)."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm

HERE = Path(__file__).resolve().parent
RES, DATA, FIG = HERE/'results', HERE/'data', HERE/'figures_awm'
SURF, INK, INK2, GRID, NODATA = '#fcfcfb', '#0b0b0b', '#52514e', '#e4e3df', '#ebeae6'
SPREAD, TARGET, OVER = '#2a78d6', '#eb6834', '#9c3b14'
SEQB = LinearSegmentedColormap.from_list('b', ['#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#256abf', '#184f95', '#0d366b'])
plt.rcParams.update({'font.family': 'Helvetica', 'font.size': 9, 'axes.edgecolor': INK2, 'axes.linewidth': 0.6,
                     'figure.facecolor': SURF, 'axes.facecolor': SURF, 'savefig.facecolor': SURF,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
P = 'YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_PRDRY0_CO2CAP_POWER0'
EXT = (-10, 29, 35, 49.5)

def frag(tag):
    d = pd.read_csv(RES/'frag_eval'/f'frag_{P}_{tag}.csv'); return d[d.model == 'single']

def by_sb(d, col):
    return d.assign(SB=d.frag.str.split('|').str[0]).groupby('SB')[col].sum()

sb_rings = json.load(open(DATA/'wei_subbasin_rings.json'))
c_rings = json.load(open(DATA/'wei_country_rings.json'))
modelled = set(pd.read_csv(RES/'basins/fragment_quarter_coefficients.csv').SB)

def draw_map(ax, values, norm, outline):
    polys, face = [], []
    for sb, rings in sb_rings.items():
        v = values.get(sb, np.nan) if sb in modelled else np.nan
        for r in rings:
            polys.append(np.asarray(r)); face.append(SEQB(norm(v)) if np.isfinite(v) else NODATA)
    ax.add_collection(PolyCollection(polys, facecolors=face, edgecolors=SURF, linewidths=0.15))
    ax.add_collection(PolyCollection([np.asarray(r) for sb in outline for r in sb_rings.get(sb, [])],
                                     facecolors='none', edgecolors=OVER, linewidths=0.7))
    ax.add_collection(PolyCollection([np.asarray(r) for rings in c_rings.values() for r in rings],
                                     facecolors='none', edgecolors=INK2, linewidths=0.35))
    ax.set_xlim(EXT[0], EXT[1]); ax.set_ylim(EXT[2], EXT[3]); ax.set_aspect(1/np.cos(np.radians((EXT[2]+EXT[3])/2)))
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)

na, bu, bt = frag('BASIN0'), frag('BASIN1'), frag('BASIN1_TARGET2')
q1 = lambda d: d[d.quarter == 1]
na_q3 = by_sb(na[na.quarter == 3], 'exc'); over = set(na_q3[na_q3 > 1].index)
T = pd.read_csv(RES/'table_targeting.csv'); T = T[(T.solution == 'single') & (T.policy == 'Ref')].set_index('plan')
u, t = T.loc['BQ, fixed-share spread'], T.loc['BQ, targeted all']

fig = plt.figure(figsize=(8, 3))
gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 0.62], wspace=0.06, left=0.01, right=0.98, top=0.90, bottom=0.16)
norm = BoundaryNorm([0, 1, 5, 10, 25, 50, 100, 200, 300], SEQB.N)
for k, (d, name, col) in enumerate(((bu, 'National programme', SPREAD), (bt, 'Targeted by sub-basin', TARGET))):
    ax = fig.add_subplot(gs[0, k])
    draw_map(ax, by_sb(q1(d), 'irr').to_dict(), norm, over)
    ax.text(0.02, 1.02, name, transform=ax.transAxes, fontsize=10, fontweight='bold', color=col, va='bottom')
    if k == 0:
        cax = ax.inset_axes((0.05, -0.1, 0.6, 0.035))
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=SEQB), cax=cax, orientation='horizontal', ticks=[0, 10, 50, 300])
        cb.outline.set_visible(False); cb.ax.tick_params(length=0, labelsize=7, colors=INK2)
        cb.set_label('Water saved (Mm³)', fontsize=7.5, color=INK2, labelpad=2)
    else:
        ax.plot([0.08, 0.16], [-0.085, -0.085], transform=ax.transAxes, color=OVER, lw=1.2, clip_on=False)
        ax.text(0.18, -0.085, 'Over the summer limit', transform=ax.transAxes, fontsize=7.5, color=INK2, va='center')
ax = fig.add_subplot(gs[0, 2])
pos = ax.get_position(); ax.set_position([pos.x0+0.05, 0.22, pos.width-0.05, 0.62])
x = np.arange(2); w = 0.38
for k, (r, col) in enumerate(((u, SPREAD), (t, TARGET))):
    v = [r.irrigation, r.exceedance]
    ax.bar(x+(k-0.5)*w, v, w*0.92, color=col)
    for xi, vi in zip(x+(k-0.5)*w, v):
        ax.text(xi, vi+0.1, f'{vi:.1f}', ha='center', fontsize=8, color=INK)
ax.set_xticks(x); ax.set_xticklabels(['Water\nsaved', 'Over-\nabstraction'], fontsize=8)
ax.set_yticks([]); ax.spines['left'].set_visible(False)
ax.set_ylim(0, max(u.irrigation, u.exceedance)*1.25)
ax.text(0.0, 0.98, 'bn m³ yr⁻¹', transform=ax.transAxes, fontsize=7.5, color=INK2, va='bottom')
fig.savefig(FIG/'graphical_abstract.png', dpi=300, bbox_inches='tight', pad_inches=0.08)
fig.savefig(FIG/'graphical_abstract.pdf', bbox_inches='tight', pad_inches=0.08)
fig.savefig(FIG/'graphical_abstract.tiff', dpi=300, bbox_inches='tight', pad_inches=0.08, pil_kwargs={'compression': 'tiff_lzw'})
print('graphical abstract', round(u.irrigation, 2), round(t.irrigation, 2), round(u.exceedance, 2), round(t.exceedance, 2))
