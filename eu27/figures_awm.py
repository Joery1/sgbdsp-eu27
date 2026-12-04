"""Composite figures for the single-level (applied) manuscript. PNG (300 dpi) + PDF in figures_awm/.

Fig 1  What national accounts miss: map of over-abstraction with country insets, seasonal profile, thresholds,
       plan x rule matrix, seasonal/spatial split
Fig 2  Where modernisation goes: national programme vs targeted maps, stress-allocation scatter, countries
Fig 3  What it costs: design space, cost per m3 avoided, value added forgone under two anchors of the reliability rows
Fig 4  Carbon policy: shadow price and adoption along the cap, policy alternatives, investment lost under the cap
Fig 5  Robustness: targeting across sensitivity runs and scenarios, national water baseline
Palette: validated reference palette (categorical slots 1-2; blue sequential ramp for water saved, orange one-hue
ramp for over-abstraction; ordinal blue for account resolution)."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm
from matplotlib.patches import ConnectionPatch, Patch

HERE = Path(__file__).resolve().parent
RES, DATA, FIG = HERE/'results', HERE/'data', HERE/'figures_awm'
FE = RES/'frag_eval'
FIG.mkdir(exist_ok=True)
SURF, INK, INK2, GRID, NODATA = '#fcfcfb', '#0b0b0b', '#52514e', '#e4e3df', '#ebeae6'
S1, S2, S3, S4 = '#2a78d6', '#eb6834', '#1baf7a', '#eda100'
BLUES = ['#cde2fb', '#9ec5f4', '#6da7ec', '#3987e5', '#256abf', '#184f95', '#0d366b']
ORNG = ['#fde6da', '#f9c4a8', '#f49c74', '#eb6834', '#c9501f', '#9c3b14', '#6e290d']
SEQB = LinearSegmentedColormap.from_list('b', BLUES)
SEQO = LinearSegmentedColormap.from_list('o', ORNG)
RESO = {'NA': '#b7b6b0', 'NQ': '#86b6ef', 'BQ': '#1c5cab'}          # ordinal: coarse -> fine accounts
SPREAD, TARGET = S1, S2
plt.rcParams.update({
    'font.family': 'Helvetica', 'font.size': 7, 'axes.titlesize': 7.5, 'axes.labelsize': 7,
    'axes.edgecolor': INK2, 'axes.linewidth': 0.6, 'axes.labelcolor': INK, 'axes.titleweight': 'bold',
    'axes.facecolor': SURF, 'figure.facecolor': SURF, 'savefig.facecolor': SURF,
    'xtick.color': INK2, 'ytick.color': INK2, 'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
    'axes.spines.top': False, 'axes.spines.right': False, 'legend.frameon': False, 'legend.fontsize': 6.5,
    'axes.titlelocation': 'left', 'axes.titlepad': 4})
P = 'YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_PRDRY0'

def panel(ax, letter, x=-0.04, y=1.0):
    ax.text(x, y, letter, transform=ax.transAxes, fontsize=9, fontweight='bold', va='bottom', ha='right', color=INK)

def save(fig, name):
    fig.savefig(FIG/f'{name}.png', dpi=300, bbox_inches='tight')
    fig.savefig(FIG/f'{name}.pdf', bbox_inches='tight')
    plt.close(fig)

def grid(ax, axis='y'):
    getattr(ax, f'{axis}axis').grid(True, color=GRID, linewidth=0.5); ax.set_axisbelow(True)

def frag(pol, tgt):
    d = pd.read_csv(FE/f'frag_{P}_CO2CAP_POWER{pol}_BASIN{1 if tgt is not None else 0}{tgt or ""}.csv')
    return d[d.model == 'single']

def nat(pol, basin):
    d = pd.read_csv(FE/f'nat_{P}_CO2CAP_POWER{pol}_BASIN{basin}.csv')
    return d[d.model == 'single'].set_index('country').exc_national

# ---------- map helpers ----------
sb_rings = json.load(open(DATA/'wei_subbasin_rings.json'))
c_rings = json.load(open(DATA/'wei_country_rings.json'))
fq = pd.read_csv(RES/'basins/fragment_quarter_coefficients.csv')
modelled = set(fq.SB)
EXT_EU, EXT_S = (-25, 33, 29, 62), (-10, 29, 35, 49.5)

def draw_map(ax, values, cmap, norm, ext=EXT_EU, outline=None):
    polys, cols = [], []
    for sb, rings in sb_rings.items():
        v = values.get(sb, np.nan) if sb in modelled else np.nan
        for r in rings:
            polys.append(np.asarray(r)); cols.append(v)
    face = [cmap(norm(c)) if np.isfinite(c) else NODATA for c in np.asarray(cols, float)]
    ax.add_collection(PolyCollection(polys, facecolors=face, edgecolors=SURF, linewidths=0.12))
    if outline:
        op = [np.asarray(r) for sb in outline for r in sb_rings.get(sb, [])]
        ax.add_collection(PolyCollection(op, facecolors='none', edgecolors=INK, linewidths=0.45))
    ax.add_collection(PolyCollection([np.asarray(r) for rings in c_rings.values() for r in rings],
                                     facecolors='none', edgecolors=INK2, linewidths=0.3))
    ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3]); ax.set_aspect(1/np.cos(np.radians((ext[2]+ext[3])/2)))
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)

def colorbar(fig, ax, cmap, norm, label, ticks=None, frac=(0.1, -0.02, 0.8, 0.03)):
    cax = ax.inset_axes(frac)
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal', ticks=ticks)
    cb.outline.set_visible(False); cb.ax.tick_params(length=0, labelsize=6, colors=INK2)
    if ticks is not None:
        cb.set_ticklabels([f'{t:g}' for t in ticks])
    cb.set_label(label, color=INK, fontsize=6.5, labelpad=2)
    return cb

def by_sb(d, col):
    return d.assign(SB=d.frag.str.split('|').str[0]).groupby('SB')[col].sum()

# ======================= Fig 1 =======================
na0, bq0 = frag('0', None), frag('0', '')
natNA = nat('0', 0)
x = pd.read_csv(RES/'table_natq_crosseval.csv', keep_default_na=False)
x = x[(x.solution == 'single') & (x.policy == 'Ref')].set_index('plan')
F = pd.read_csv(RES/'facts_awm.csv', index_col=0).value
fig = plt.figure(figsize=(7.2, 7.4))
gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 0.9], width_ratios=[1, 1, 0.82], hspace=0.36, wspace=0.34)
ax = fig.add_subplot(gs[0:2, 0:2])
exc_sb = by_sb(bq0, 'exc')
bnd = [0, 0.5, 2, 5, 10, 25, 50, 100, 300]
draw_map(ax, exc_sb.to_dict(), SEQO, BoundaryNorm(bnd, SEQO.N))
colorbar(fig, ax, SEQO, BoundaryNorm(bnd, SEQO.N), 'Expected over-abstraction (Mm³ yr⁻¹)',
         ticks=bnd, frac=(0.25, -0.05, 0.6, 0.022))
ax.set_title('Over-abstraction that national accounts do not see')
panel(ax, 'a', x=-0.03)
bqc = bq0.groupby('country').exc.sum()
INS = {'PT': ((-8.0, 39.6), (0.03, 0.40)), 'ES': ((-3.7, 39.0), (0.03, 0.08)),
       'IT': ((15.5, 41.0), (0.47, 0.03)), 'GR': ((22.0, 39.5), (0.74, 0.03))}
for c, (xy, (x0, y0)) in INS.items():
    ia = ax.inset_axes((x0, y0, 0.12, 0.17))
    v = [natNA.get(c, 0.0), bqc[c]]
    ia.bar([0, 1], v, color=[RESO['NA'], RESO['BQ']], width=0.7)
    vmax = max(v); ia.set_ylim(0, vmax*1.3); ia.set_xticks([0, 1]); ia.set_xticklabels(['Nat.', 'Basin'], fontsize=6)
    ia.set_yticks([]); ia.spines['left'].set_visible(False); ia.set_title(c, fontsize=6.3, pad=1)
    ia.patch.set_facecolor('white'); ia.patch.set_alpha(1)
    for sp_ in ('top', 'right', 'left'): ia.spines[sp_].set_visible(True); ia.spines[sp_].set_color(GRID)
    for xx, vv in zip([0, 1], v):
        ia.text(xx, vv+vmax*0.04, f'{vv/1e3:.2f}', ha='center', fontsize=6, color=INK2)
    ax.add_artist(ConnectionPatch(xyA=(1.0, 0.6) if c in ('PT', 'ES') else (0.5, 1.0), coordsA=ia.transAxes, xyB=xy, coordsB=ax.transData,
                                  color=INK2, lw=0.5, ls=(0, (2, 1.5))))
ax.text(0.03, 0.70, 'Insets: bn m³ under the\nnational–annual (Nat.) and\nsub-basin–quarterly (Basin) rule',
        transform=ax.transAxes, fontsize=6, color=INK2, va='top')
# b: seasonal rose chart by country
ax = fig.add_subplot(gs[0, 2], projection='polar')
grp = {'ES': 'Spain', 'PT': 'Portugal', 'IT': 'Italy', 'GR': 'Greece'}
cols = ['#6e290d', '#c9501f', '#f49c74', '#f9c4a8', '#d9d8d3']
ang = np.deg2rad([45, 135, 225, 315]); bottom = np.zeros(4)
for (c, name), col in zip(list(grp.items())+[('other', 'Other')], cols):
    sel = bq0[bq0.country == c] if c != 'other' else bq0[~bq0.country.isin(grp)]
    v = sel.groupby('quarter').exc.sum().reindex(range(1, 5), fill_value=0).to_numpy()/1e3
    ax.bar(ang, v, width=np.deg2rad(84), bottom=bottom, color=col, edgecolor=SURF, linewidth=0.6, label=name); bottom += v
ax.set_theta_zero_location('N'); ax.set_theta_direction(-1)
ax.set_xticks(ang); ax.set_xticklabels(['Q1', 'Q2', 'Q3', 'Q4'], fontsize=6.5)
ax.set_yticks([0.5, 1.0, 1.5]); ax.set_yticklabels(['0.5', '1.0', '1.5 bn m³'], fontsize=5.8, color=INK2); ax.set_rlabel_position(90)
ax.grid(color=GRID, linewidth=0.5); ax.spines['polar'].set_visible(False)
ax.legend(fontsize=6, loc='upper left', bbox_to_anchor=(-0.55, 1.02), handlelength=1, labelspacing=0.2)
ax.set_title('Summer-concentrated', pad=10); ax.text(-0.12, 1.08, 'b', transform=ax.transAxes, fontsize=9, fontweight='bold')
# c: detection along the threshold (line chart)
ax = fig.add_subplot(gs[1, 2])
th = [0.2, 0.4, 0.6]
for k, lab, mk in (('NA', 'National–annual', 'o'), ('NQ', 'National–quarterly', 's')):
    v = [100-F[f'det_theta{t}_missed_{k}_pct'] for t in ('0.2', '0.4', '0.6')]
    ax.plot(th, v, marker=mk, ms=4.5, lw=1.6, color=RESO[k] if k == 'NQ' else '#8f8e88', label=lab)
    for xx, vv in zip(th, v):
        ax.text(xx+0.012, vv+3, f'{vv:.0f}%', fontsize=6, color=INK2)
ax.fill_between(th, [100-F[f'det_theta{t}_missed_NQ_pct'] for t in ('0.2', '0.4', '0.6')], 100, color=RESO['BQ'], alpha=0.08)
ax.axhline(100, color=RESO['BQ'], lw=1.2); ax.text(0.6, 103, 'Sub-basin–quarterly', ha='right', fontsize=6, color=RESO['BQ'])
ax.text(0.41, 55, 'missed', fontsize=6.5, color=RESO['BQ'], style='italic')
ax.set_xticks(th); ax.set_xticklabels(['0.2', '0.4', '0.6']); ax.set_xlabel('Water-stress threshold θ'); ax.set_xlim(0.17, 0.63)
ax.set_ylim(0, 112); ax.set_ylabel('Over-abstraction detected (%)'); ax.legend(loc='center right', bbox_to_anchor=(1, 0.72), fontsize=6, handlelength=1.5); grid(ax)
ax.set_title('Detected by coarser accounts'); panel(ax, 'c')
# d: plan x rule matrix
M_ = x.loc[['NA', 'NQ', 'BQ'], ['eval_NA', 'eval_NQ', 'eval_BQ']].to_numpy()
ax = fig.add_subplot(gs[2, 0])
nm = BoundaryNorm([0, 0.25, 0.5, 1, 2, 3, 4, 5, 5.5], SEQO.N)
ax.imshow(M_, cmap=SEQO, norm=nm, aspect='auto')
for i in range(3):
    for j in range(3):
        ax.text(j, i, f'{M_[i, j]:.2f}', ha='center', va='center', fontsize=6.5, color='white' if M_[i, j] > 2.5 else INK)
ax.set_xticks(range(3)); ax.set_xticklabels(['Nat.–\nannual', 'Nat.–\nquarterly', 'Sub-basin–\nquarterly'], fontsize=6)
ax.set_yticks(range(3)); ax.set_yticklabels(['NA plan', 'NQ plan', 'BQ plan'], fontsize=6.3)
ax.set_xlabel('Evaluated with', labelpad=2); ax.tick_params(length=0)
for s in ax.spines.values(): s.set_visible(False)
ax.set_title('Same rating, different plans (bn m³)'); panel(ax, 'd')
# e: seasonal vs spatial for fixed plans
ax = fig.add_subplot(gs[2, 1:3])
rows = [('NA plan', 'NA'), ('NQ plan', 'NQ'), ('BQ plan', 'BQ')]
for i, (lab, k) in enumerate(rows):
    r = x.loc[k]; tot = r.eval_BQ
    parts = [r.eval_NA/tot*100, (r.eval_NQ-r.eval_NA)/tot*100, (r.eval_BQ-r.eval_NQ)/tot*100]
    left = 0
    for p_, col, name in zip(parts, [RESO['NA'], RESO['NQ'], RESO['BQ']],
                             ['Seen by national–annual', '+ seasonal resolution', '+ spatial resolution']):
        ax.barh(i, p_, left=left, color=col, height=0.6, edgecolor=SURF, linewidth=0.6, label=name if i == 0 else None)
        if p_ > 6:
            ax.text(left+p_/2, i, f'{p_:.0f}%', ha='center', va='center', fontsize=6, color='white' if col == RESO['BQ'] else INK)
        left += p_
ax.set_yticks(range(3)); ax.set_yticklabels([r[0] for r in rows]); ax.invert_yaxis()
ax.set_xlim(0, 100); ax.set_xlabel('Share of the plan’s sub-basin–quarterly over-abstraction (%)')
ax.legend(ncol=3, loc='upper center', bbox_to_anchor=(0.5, -0.3), fontsize=6, handlelength=1, columnspacing=1)
ax.set_title('Mainly spatial'); panel(ax, 'e')
save(fig, 'fig1_accounts')

# ======================= Fig 2 =======================
t0 = frag('0', '_TARGET2')
q1 = lambda d: d[d.quarter == 1]
irr_u, irr_t = by_sb(q1(bq0), 'irr'), by_sb(q1(t0), 'irr')
na_q3 = by_sb(na0[na0.quarter == 3], 'exc')
over_sb = set(na_q3[na_q3 > 1].index)
fig = plt.figure(figsize=(7.2, 6.2))
gs = fig.add_gridspec(2, 2, height_ratios=[0.62, 1], hspace=0.62, wspace=0.18)
bnd = [0, 1, 5, 10, 25, 50, 100, 200, 300]
T2 = pd.read_csv(RES/'table_targeting.csv'); T2 = T2[(T2.solution == 'single') & (T2.policy == 'Ref')].set_index('plan').irrigation
for k, (vals, title, lab) in enumerate(((irr_u, f"National programme: {T2['BQ, fixed-share spread']:.2f} bn m³", 'a'),
                                        (irr_t, f"Targeted by sub-basin: {T2['BQ, targeted all']:.2f} bn m³", 'b'))):
    ax = fig.add_subplot(gs[0, k])
    draw_map(ax, vals.to_dict(), SEQB, BoundaryNorm(bnd, SEQB.N), ext=EXT_S, outline=over_sb)
    ax.set_title(title); panel(ax, lab, x=-0.03)
    if k == 0:
        colorbar(fig, ax, SEQB, BoundaryNorm(bnd, SEQB.N), 'Water saved by efficient irrigation (Mm³ yr⁻¹)',
                 ticks=bnd, frac=(0.05, -0.08, 0.9, 0.04))
ax.text(0.5, -0.12, 'Black outline: sub-basins with summer\nover-abstraction under the national–annual plan',
        transform=ax.transAxes, fontsize=6, color=INK2, ha='center', va='top')
# c: stress vs allocation, with a marginal distribution of water saved along summer WEI+
ax = fig.add_subplot(gs[1, 0])
wq3 = fq[fq.Quarter == 'Q3'].set_index('frag').WEI
agr = fq.groupby('frag').U_AgricForestFish.sum()
bins = np.logspace(-2, 0.2, 23)
top = ax.inset_axes((0, 1.02, 1, 0.22), sharex=ax)
for d_, col, name in ((bq0, SPREAD, 'National programme'), (t0, TARGET, 'Targeted')):
    s_ = q1(d_).set_index('frag').irr; s_ = s_[s_ > 0.5]
    xw = wq3.reindex(s_.index).clip(lower=0.01)
    ax.scatter(xw, s_, s=np.sqrt(agr.reindex(s_.index).fillna(0))*1.2+2, color=col, alpha=0.5 if col == SPREAD else 0.9,
               edgecolor=SURF, linewidth=0.4, label=name, zorder=2 if col == SPREAD else 3)
    top.hist(xw, bins=bins, weights=s_/s_.sum()*100, histtype='stepfilled', color=col, alpha=0.35, edgecolor=col, linewidth=1)
top.axvline(0.4, color=INK2, lw=0.6, ls='--'); top.set_yticks([]); top.tick_params(labelbottom=False, length=0)
for sp_ in ('left', 'top', 'right'): top.spines[sp_].set_visible(False)
top.text(0.012, top.get_ylim()[1]*0.75, 'share of water saved', fontsize=6, color=INK2)
ax.axvline(0.4, color=INK2, lw=0.6, ls='--'); ax.text(0.43, 285, 'θ = 0.4', fontsize=6, color=INK2)
ax.set_xscale('log'); ax.set_xlabel('Mean summer WEI+ of the basin fragment'); ax.set_ylabel('Water saved (Mm³ yr⁻¹)')
ax.legend(loc='upper left', fontsize=6.2, markerscale=0.8); grid(ax)
ax.text(0.98, 0.72, 'Marker size:\nagricultural water use', transform=ax.transAxes, fontsize=6, color=INK2, ha='right')
ax.text(-0.02, 1.27, 'c', transform=ax.transAxes, fontsize=9, fontweight='bold', ha='right')
ax.text(0.0, 1.27, 'Targeting concentrates on stressed basins', transform=ax.transAxes, fontsize=7.5, fontweight='bold')
# d: alluvial flows from countries to basins over / within the limit
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch
ax = fig.add_subplot(gs[1, 1])
na_sum = na0.groupby('frag').exc.sum(); over = set(na_sum[na_sum > 0.5].index)
CTRY = [('ES', 'Spain'), ('IT', 'Italy'), ('GR', 'Greece'), ('PT', 'Portugal'), ('FR', 'France'), ('other', 'Other')]
CC = {'ES': '#6e290d', 'IT': '#c9501f', 'GR': '#f49c74', 'PT': '#eda100', 'FR': '#9ec5f4', 'other': '#b7b6b0'}
def band(ax, x0, y0a, y0b, x1, y1a, y1b, col):
    xm = (x0+x1)/2
    verts = [(x0, y0a), (xm, y0a), (xm, y1a), (x1, y1a), (x1, y1b), (xm, y1b), (xm, y0b), (x0, y0b), (x0, y0a)]
    codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.LINETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MPath(verts, codes), facecolor=col, edgecolor='none', alpha=0.55))
GAP = 0.06
for k, (d_, title) in enumerate(((bq0, 'National programme'), (t0, 'Targeted'))):
    x0 = k*1.5; x1 = x0+0.8
    irr = q1(d_).set_index('frag').irr/1e3; ctry = irr.index.str.split('|').str[1]
    fl = {}
    for c, _ in CTRY:
        m = (ctry == c) if c != 'other' else ~ctry.isin([cc for cc, _ in CTRY[:-1]])
        sub = irr[m]; fl[c] = (sub[sub.index.isin(over)].sum(), sub[~sub.index.isin(over)].sum())
    tot_over = sum(v[0] for v in fl.values()); tot_other = sum(v[1] for v in fl.values())
    yl = 0.0; yo = 0.0; yw = tot_over+GAP*1.5
    for c, name in CTRY:
        a_, b_ = fl[c]; h = a_+b_
        if h < 0.005:
            continue
        ax.add_patch(plt.Rectangle((x0-0.06, yl), 0.06, h, color=CC[c], lw=0))
        if a_ > 0: band(ax, x0, yl, yl+a_, x1, yo, yo+a_, CC[c]); yo += a_
        if b_ > 0: band(ax, x0, yl+a_, yl+h, x1, yw, yw+b_, CC[c]); yw += b_
        if k == 0:
            ax.text(x0-0.09, yl+h/2, name, ha='right', va='center', fontsize=6)
        yl += h+GAP
    ax.add_patch(plt.Rectangle((x1, 0), 0.06, tot_over, color='#3a3a38', lw=0))
    ax.add_patch(plt.Rectangle((x1, tot_over+GAP*1.5), 0.06, tot_other, color='#c8c7c2', lw=0))
    ax.text(x1+0.09, tot_over/2, f'Over the\nlimit\n{tot_over:.2f}', va='center', fontsize=6, color=INK)
    ax.text(x1+0.09, tot_over+GAP*1.5+tot_other/2, f'Within\nthe limit\n{tot_other:.2f}', va='center', fontsize=6, color=INK2)
    ax.text((x0+x1)/2, -0.28, title, ha='center', fontsize=6.8, fontweight='bold', color=SPREAD if k == 0 else TARGET)
ax.set_xlim(-0.6, 2.85); ax.set_ylim(-0.38, 4.8); ax.axis('off')
ax.text(0.98, 0.99, 'bn m³ saved; basins over the limit\nunder the national–annual plan', transform=ax.transAxes, fontsize=6, color=INK2, ha='right', va='top')
ax.set_title('Where the saved water goes'); panel(ax, 'd', x=-0.04)
save(fig, 'fig2_targeting')

# ======================= Fig 3 =======================
CN = {'AT': 'Austria', 'BE': 'Belgium', 'BG': 'Bulgaria', 'CY': 'Cyprus', 'CZ': 'Czech Republic', 'DE': 'Germany',
      'DK': 'Denmark', 'EE': 'Estonia', 'ES': 'Spain', 'FI': 'Finland', 'FR': 'France', 'GR': 'Greece', 'HR': 'Croatia',
      'HU': 'Hungary', 'IE': 'Ireland', 'IT': 'Italy', 'LT': 'Lithuania', 'LU': 'Luxembourg', 'LV': 'Latvia', 'MT': 'Malta',
      'NL': 'Netherlands', 'PL': 'Poland', 'PT': 'Portugal', 'RO': 'Romania', 'SE': 'Sweden', 'SI': 'Slovenia', 'SK': 'Slovakia'}

def country_map(ax, values, cmap, norm, ext):
    polys, face = [], []
    for name, rings in c_rings.items():
        code = next((k for k, v in CN.items() if v == name), None)
        v = values.get(code, np.nan) if code else np.nan
        for r in rings:
            polys.append(np.asarray(r)); face.append(cmap(norm(v)) if np.isfinite(v) else NODATA)
    ax.add_collection(PolyCollection(polys, facecolors=face, edgecolors=SURF, linewidths=0.4))
    ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3]); ax.set_aspect(1/np.cos(np.radians((ext[2]+ext[3])/2)))
    ax.set_xticks([]); ax.set_yticks([])
    for sp_ in ax.spines.values(): sp_.set_visible(False)

T = pd.read_csv(RES/'table_targeting.csv'); T = T[(T.solution == 'single') & (T.policy == 'Ref')].set_index('plan')
C = pd.read_csv(RES/'table_cost_effectiveness.csv'); C = C[(C.solution == 'single') & (C.policy == 'Ref')].set_index('plan')
cmap_ = {'BQ-U': 'BQ, fixed-share spread', 'BQ-G': 'BQ, targeted river-basin groups', 'BQ-T': 'BQ, targeted all',
         'BQ-T50': 'BQ, targeted all, 50% fragment cap', 'BQ-U50': 'BQ, fixed-share spread, 50% cap'}
DCOL = {'NA': RESO['NA'], 'NQ': RESO['NQ'], 'BQ-U': SPREAD, 'BQ-G': '#f49c74', 'BQ-T': TARGET, 'BQ-T50': '#9c3b14', 'BQ-U50': '#184f95'}
fig = plt.figure(figsize=(7.2, 5.3))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 0.95], hspace=0.38, wspace=0.5)
exna = na0.groupby('frag').exc.sum()
stressed = set(exna[exna > 0.5].index)
# a: where the money goes (waffle charts, 1 square = 1% of the programme's cost)
ax = fig.add_subplot(gs[0, 0])
for k, (d_, name, col) in enumerate(((bq0, 'National programme', SPREAD), (t0, 'Targeted', TARGET))):
    irr = d_.groupby('frag').irr.sum()*0.4/1e3
    tot = irr.sum(); sh = int(round(100*irr[irr.index.isin(stressed)].sum()/tot))
    x0 = k*13
    for n in range(100):
        r, c = divmod(n, 10)
        ax.add_patch(plt.Rectangle((x0+c, 9-r), 0.86, 0.86, color=col if n < sh else '#e4e3df', lw=0))
    ax.text(x0+5, 10.6, name, ha='center', fontsize=6.6, fontweight='bold', color=col)
    ax.text(x0+5, -0.5, f'{sh}%', ha='center', va='top', fontsize=9, fontweight='bold', color=col)
ax.set_xlim(-0.5, 23.5); ax.set_ylim(-6.6, 12.6); ax.set_aspect('equal'); ax.axis('off')
ax.text(-0.5, 12.4, 'Where the money goes', fontsize=7.5, fontweight='bold', va='bottom'); ax.text(-1.6, 12.4, 'a', fontsize=9, fontweight='bold', va='bottom', ha='right')
ax.text(11.5, -3.6, 'Share of cost in over-limit basins\n(1 square = 1%)', ha='center', va='top', fontsize=6, color=INK2)
# b: design space
pts = {}
for k in ['NA', 'NQ', 'BQ-U', 'BQ-G', 'BQ-T', 'BQ-T50', 'BQ-U50']:
    if k in ('NA', 'NQ'):
        r = x.loc[k]; pts[k] = (r.eval_BQ, r.irrigation, (x.loc['NA'].VA-r.VA)*1e3)
    else:
        r = T.loc[cmap_[k]]; pts[k] = (r.exceedance, r.irrigation, r.VA_forgone_vs_NA)
ax = fig.add_subplot(gs[0, 1])
for k, (ex, ir, va) in pts.items():
    ax.scatter(ex, ir, s=24, color=DCOL[k], edgecolor=SURF, linewidth=0.8, zorder=3)
LBL = {'NA': (0, 0.55, 'center'), 'NQ': (0, 0.5, 'center'), 'BQ-U': (-0.09, 0, 'left'), 'BQ-G': (-0.09, 0, 'left'),
       'BQ-T': (-0.09, 0, 'left'), 'BQ-T50': (0, 0.5, 'center'), 'BQ-U50': (0, 0.55, 'center')}
for k, (ex, ir, va) in pts.items():
    dx_, dy_, ha_ = LBL[k]
    ax.text(ex+dx_, ir+dy_, k, fontsize=6, color=INK, ha=ha_, va='center')
ax.annotate('', xy=pts['BQ-T'][:2], xytext=pts['BQ-U'][:2], zorder=2,
            arrowprops=dict(arrowstyle='->', color=TARGET, lw=0.9, shrinkA=5, shrinkB=5))
ax.text(pts['BQ-U'][0]+0.07, (pts['BQ-T'][1]+pts['BQ-U'][1])/2, f"−{100*(1-pts['BQ-T'][1]/pts['BQ-U'][1]):.0f}%",
        fontsize=6.2, color=TARGET, ha='right', va='center', fontweight='bold')
ax.set_xlim(5.25, 3.0); ax.set_ylim(-0.5, max(p_[1] for p_ in pts.values())+1.0)
ax.set_xlabel('Over-abstraction (bn m³)'); ax.set_ylabel('Water saved (bn m³)'); grid(ax); grid(ax, 'x')
ax.set_title('Same outcome, less saving'); panel(ax, 'b')
# c: direct cost per m3 avoided, against Spain's shortage penalty (agricultural value added per m3 withdrawn)
ax = fig.add_subplot(gs[0, 2])
ks = ['NQ', 'BQ-U', 'BQ-G', 'BQ-T', 'BQ-T50', 'BQ-U50']
def per(k, col):
    return C.loc['NQ'][col] if k == 'NQ' else T.loc[cmap_[k]][col]
pen_es = pd.read_csv(RES/'penalties_country.csv').set_index('country').penalty_EUR_m3['ES']
yy = np.arange(len(ks))[::-1]
dc = [per(k, 'direct_EUR_per_m3') for k in ks]
ax.axvline(pen_es, color=INK2, lw=0.6, ls=(0, (3, 2)), zorder=1)
ax.text(pen_es-0.04, len(ks)-0.55, "Spain's penalty", fontsize=6, color=INK2, ha='right')
ax.hlines(yy, 0, dc, color=[DCOL[k] for k in ks], lw=2.2, zorder=2)
ax.scatter(dc, yy, s=26, color=[DCOL[k] for k in ks], zorder=3)
for y_, v_ in zip(yy, dc):
    ax.text(v_+0.07, y_, f'{v_:.2f}', va='center', fontsize=6, color=INK2, zorder=4,
            bbox=dict(boxstyle='square,pad=0.1', fc=SURF, ec='none'))
ax.set_yticks(yy); ax.set_yticklabels(ks); ax.set_xlim(0, max(pen_es, max(dc))+0.3); ax.set_ylim(-0.6, len(ks)-0.2)
ax.set_xlabel('Modernisation cost per m³ avoided (EUR)'); grid(ax, 'x')
ax.set_title('Cost per m³ avoided'); panel(ax, 'c')
# d, e: value added forgone by country under the national programme (BQ-U) when the summer reliability rows grandfather
# the 2017 abstraction (diagnostic run) or the 2030 reference abstraction (central); f: the same for three designs
ND = {'2030': {'NA': 'BASIN0_CO2CAP_POWER0_PRDRY0', 'BQ-U': 'BASIN1_CO2CAP_POWER0_PRDRY0',
               'BQ-T': 'BASIN1_CO2CAP_POWER0_PRDRY0_TARGET2', 'BQ-T50': 'PRDRY0_BASIN1_CO2CAP_POWER0_TARGET2_FRAGMULT1.6667'},
      '2017': {'NA': 'PRDRY0_BASIN0_CO2CAP_POWER0_CHANCE_ND1', 'BQ-U': 'PRDRY0_BASIN1_CO2CAP_POWER0_CHANCE_ND1',
               'BQ-T': 'PRDRY0_BASIN1_CO2CAP_POWER0_TARGET2_CHANCE_ND1',
               'BQ-T50': 'PRDRY0_BASIN1_CO2CAP_POWER0_TARGET2_FRAGMULT1.6667_CHANCE_ND1'}}
def ce(stem):
    d = pd.read_csv(RES/'crosseval'/f'costeff_YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_{stem}.csv')
    return d[d.model == 'single']
def forgone(anchor, key):
    """value added forgone against the NA plan of the same anchor: by country (12-scenario mean) and by scenario (EU)"""
    na, d = ce(ND[anchor]['NA']), ce(ND[anchor][key])
    return (na.groupby('country').VA.mean()-d.groupby('country').VA.mean(),
            na.groupby(['scenario', 'water']).VA.sum()-d.groupby(['scenario', 'water']).VA.sum())
bnd = [0, 0.05, 0.1, 0.25, 0.5, 1, 2, 4, 6]
EXT_C = (-10, 26, 35.5, 51.5)
MINO = 'WSB0000314'
for k, (anchor, title, lab) in enumerate((('2017', 'Reliability rows: 2017 anchor', 'd'),
                                          ('2030', 'Reliability rows: 2030 anchor', 'e'))):
    ax = fig.add_subplot(gs[1, k])
    dv_, tot_ = forgone(anchor, 'BQ-U')
    country_map(ax, dv_.clip(lower=0).to_dict(), SEQO, BoundaryNorm(bnd, SEQO.N), EXT_C)
    ax.set_title(title); panel(ax, lab, x=-0.03)
    ax.text(0.02, 0.97, f'EU total\n{tot_.mean():.1f} bn EUR' if tot_.mean() >= 1 else f'EU total\n{tot_.mean():.2f} bn EUR', transform=ax.transAxes, fontsize=6.3, color=INK, ha='left',
            va='top', fontweight='bold')
    ax.set_anchor('N')
    if k == 0:
        mr = [np.asarray(r) for r in sb_rings[MINO]]
        ax.add_collection(PolyCollection(mr, facecolors='none', edgecolors=INK, linewidths=0.9))
        cx, cy = np.vstack(mr).mean(axis=0)
        ax.annotate('Upper Miño', xy=(cx, cy), xytext=(-9.6, 45.8), fontsize=6, color=INK, ha='left', va='center',
                    arrowprops=dict(arrowstyle='-', color=INK, lw=0.5))
        colorbar(fig, ax, SEQO, BoundaryNorm(bnd, SEQO.N), 'Value added forgone vs NA plan, national programme (bn EUR)',
                 ticks=bnd, frac=(0.15, -0.12, 1.9, 0.045))
ax = fig.add_subplot(gs[1, 2])
ks2 = ['BQ-U', 'BQ-T', 'BQ-T50']
yy = np.arange(len(ks2))[::-1].astype(float)
ACOL = {'2017': ORNG[5], '2030': ORNG[2]}
for anchor, off in (('2017', 0.15), ('2030', -0.15)):
    for y_, k in zip(yy, ks2):
        _, tot_ = forgone(anchor, k)
        m_ = tot_.mean()
        ax.hlines(y_+off, tot_.min(), tot_.max(), color=ACOL[anchor], lw=1.0, zorder=2)
        ax.scatter(m_, y_+off, s=26, color=ACOL[anchor], edgecolor=SURF, linewidth=0.6, zorder=3,
                   label=anchor if y_ == yy[0] else None)
        ax.text(tot_.max()*1.2, y_+off, f'{m_:.1f}' if m_ >= 1 else f'{m_:.2f}', va='center', fontsize=6, color=INK2)
ax.set_xscale('log'); ax.set_xlim(0.1, 60); ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f'{v:g}')); ax.set_yticks(yy); ax.set_yticklabels(ks2); ax.set_ylim(-0.6, len(ks2)-0.3)
ax.set_xlabel('Value added forgone vs NA plan (bn EUR, log)')
ax.legend(title='Anchor', title_fontsize=6, loc='lower right', fontsize=6, handletextpad=0.2); grid(ax, 'x')
ax.set_title('The anchor sets the cost'); panel(ax, 'f')
save(fig, 'fig3_cost')

# ======================= Fig 4 =======================
K = pd.read_csv(RES/'table_carbon_controls.csv'); K = K[K.solution == 'single']
def kv(case, tg, col): return K[(K.case == case) & (K.targeting == tg)][col].iloc[0]
tc = frag('0.8138', '_TARGET2')
ref_u, cap_u = by_sb(q1(t0), 'irr'), by_sb(q1(tc), 'irr')
cap_u = cap_u.reindex(ref_u.index, fill_value=0)
status = {}
for sb_, v in ref_u.items():
    if v > 1:
        status[sb_] = 2.5 if cap_u[sb_] >= 0.5*v else 0.5
fig = plt.figure(figsize=(7.2, 5.8))
gs = fig.add_gridspec(2, 3, width_ratios=[1, 1, 0.9], height_ratios=[1.1, 0.8], hspace=0.32, wspace=0.36)
ax = fig.add_subplot(gs[0, 0:2])
cm2 = matplotlib.colors.ListedColormap([S2, S1]); nm2 = BoundaryNorm([0, 1, 3], 2)
draw_map(ax, status, cm2, nm2, ext=(-21, 29, 30.5, 47.5))
ax.set_title('Targeted modernisation under a stringent power-sector cap'); panel(ax, 'a', x=-0.03)
ax.legend(handles=[Patch(color=S1, label='Kept (≥50% of Reference)'), Patch(color=S2, label='Lost'),
                   Patch(color=NODATA, label='No targeted investment')], loc='upper center', bbox_to_anchor=(0.5, -0.1),
          ncol=3, fontsize=6, title='Map: sub-basins. Insets: targeted water saved by country (bn m³); Clean: cap with zero-carbon pumping inputs',
          title_fontsize=6)
# country insets: Reference, cap, cap + clean pumping (targeted)
def ctry(tag):
    d = pd.read_csv(RES/'crosseval'/f'costeff_{tag}.csv'); return d[d.model == 'single'].groupby('country').irrigation.mean()
cref = ctry('YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_BASIN1_CO2CAP_POWER0_PRDRY0_TARGET2')
ccap = ctry('YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_BASIN1_CO2CAP_POWER0.8138_PRDRY0_TARGET2')
cgrn = ctry('YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_BASIN1_PRDRY0_CO2CAP_POWER0.8138_TARGET2_IRRGREEN1')
INS4 = {'PT': ((-8.0, 38.6), (0.01, 0.62)), 'ES': ((-3.7, 39.0), (0.01, 0.08)), 'IT': ((15.8, 41.0), (0.5, 0.02)),
        'GR': ((22.0, 39.5), (0.76, 0.02))}
for c, (xy, (x0, y0)) in INS4.items():
    ia = ax.inset_axes((x0, y0, 0.18, 0.3))
    v = [cref.get(c, 0)/1e3, ccap.get(c, 0)/1e3, cgrn.get(c, 0)/1e3]
    ia.bar(range(3), v, color=[TARGET, '#f9c4a8', S3], width=0.72)
    ia.set_xticks(range(3)); ia.set_xticklabels(['Ref', 'Cap', 'Clean'], fontsize=5.8)
    ia.set_yticks([]); ia.spines['left'].set_visible(False); ia.set_ylim(0, max(v)*1.35 if max(v) > 0 else 1)
    ia.set_title(c, fontsize=6.3, pad=1); ia.patch.set_facecolor('white')
    for sp_ in ('top', 'right', 'left'): ia.spines[sp_].set_visible(True); ia.spines[sp_].set_color(GRID)
    for xx, vv in zip(range(3), v):
        ia.text(xx, vv+max(v)*0.04, f'{vv:.2f}', ha='center', fontsize=4.8, color=INK2)
    ax.add_artist(ConnectionPatch(xyA=(0.5, 1.0), coordsA=ia.transAxes, xyB=xy, coordsB=ax.transData,
                                  color=INK2, lw=0.5, ls=(0, (2, 1.5))))
# b: shadow price along the cap
caps = [('cap 0.90', 0.90), ('cap 0.85', 0.85), ('cap 0.8138 (Fit-for-55)', 0.8138)]
ax = fig.add_subplot(gs[0, 2])
sp = [kv(k, 'targeted', 'shadow_EUR_per_t') for k, _ in caps]
ax.plot([c for _, c in caps], sp, marker='o', ms=4, lw=1.4, color=INK)
for (k, c), v in zip(caps, sp):
    ax.text(c, v*2.2, f'{v:,.0f}', ha='center', fontsize=6, color=INK)
ax.set_yscale('log'); ax.axhspan(100, 300, color=GRID, zorder=0); ax.set_ylim(1, 3e5)
ax.text(0.845, 175, 'carbon price\n100–300', fontsize=6, color=INK2, va='center', ha='left')
ax.set_xlim(0.905, 0.805); ax.set_xticks([0.90, 0.85, 0.814]); ax.set_xticklabels(['0.90', '0.85', '0.814'])
ax.set_xlabel('Power-sector CO₂ cap'); ax.set_ylabel('Shadow price (EUR t⁻¹)'); grid(ax)
ax.set_title('Price implied by the cap'); panel(ax, 'b')
# c: waterfall of targeted saving from no cap to the cap
B4 = pd.read_csv(RES/'table_targeting_by_country.csv'); B4 = B4[(B4.solution == 'single') & (B4.plan == 'BQ, targeted all')]
r_ = B4[B4.policy == 'Ref'].set_index('country').irrigation/1e3; c_ = B4[B4.policy == 'Power CO2 cap'].set_index('country').irrigation/1e3
steps = [('IT', r_['IT']-c_['IT']), ('PT', r_['PT']-c_['PT']), ('GR', r_['GR']-c_['GR']), ('ES', r_['ES']-c_['ES'])]
other = (r_.sum()-c_.sum())-sum(v for _, v in steps); steps.append(('Other', other))
ax = fig.add_subplot(gs[1, 0])
lev = r_.sum(); ax.bar(0, lev, color=TARGET, width=0.65); ax.text(0, lev+0.04, f'{lev:.2f}', ha='center', fontsize=6)
for i, (c, dv) in enumerate(steps, start=1):
    ax.bar(i, -dv, bottom=lev, color=ORNG[2], width=0.65)
    ax.plot([i-1.33, i+0.33], [lev, lev], color=INK2, lw=0.4)
    ax.text(i, lev+0.04, f'−{dv:.2f}', ha='center', fontsize=6, color=INK2); lev -= dv
ax.bar(len(steps)+1, lev, color='#9c3b14', width=0.65); ax.text(len(steps)+1, lev+0.04, f'{lev:.2f}', ha='center', fontsize=6)
ax.set_xticks(range(len(steps)+2)); ax.set_xticklabels(['No\ncap']+[c for c, _ in steps]+['Cap'], fontsize=6)
ax.set_ylabel('Targeted water saved (bn m³)'); ax.set_ylim(0, r_.sum()*1.14); grid(ax)
ax.set_title('Where the cap bites'); panel(ax, 'c')
# d: policy ladder (dumbbell)
ax = fig.add_subplot(gs[1, 1:3])
cases = [('no cap', 'No cap'), ('carbon price 100 EUR/t', 'Carbon price\n100 EUR t⁻¹'), ('carbon price 300 EUR/t', 'Carbon price\n300 EUR t⁻¹'),
         ('cap 0.85', 'Cap 0.85'), ('cap 0.8138 (Fit-for-55)', 'Cap 0.814'), ('cap 0.8138 + zero-carbon pumping', 'Cap 0.814,\nzero-carbon inputs')]
xs = np.arange(len(cases))
su = [kv(c, 'spread', 'irrigation') for c, _ in cases]; st = [kv(c, 'targeted', 'irrigation') for c, _ in cases]
ax.vlines(xs, st, su, color=GRID, lw=2.5)
ax.scatter(xs, su, s=26, color=SPREAD, zorder=3, label='National programme', edgecolor=SURF, linewidth=0.6)
ax.scatter(xs, st, s=26, color=TARGET, zorder=3, label='Targeted', edgecolor=SURF, linewidth=0.6)
for xx, a, b in zip(xs, su, st):
    ax.text(xx+0.08, a, f'{a:.2f}', fontsize=6, color=SPREAD, va='center'); ax.text(xx+0.08, b, f'{b:.2f}', fontsize=6, color=TARGET, va='center')
top4 = max(su)+1.3
ax.axvspan(-0.4, 2.5, color='#eef4fc', zorder=0); ax.text(1.0, top4-0.4, 'Carbon prices', ha='center', fontsize=6, color=INK2)
ax.axvspan(2.5, 5.5, color='#fdf1ea', zorder=0); ax.text(4.0, top4-0.4, 'Binding sectoral caps', ha='center', fontsize=6, color=INK2)
ax.set_xticks(xs); ax.set_xticklabels([n for _, n in cases], fontsize=6); ax.set_xlim(-0.4, 5.5); ax.set_ylim(0, top4)
ax.set_ylabel('Water saved (bn m³)'); ax.legend(loc='upper right', bbox_to_anchor=(1.0, 0.9), fontsize=6, ncol=1); grid(ax)
ax.set_title('Robust to carbon prices'); panel(ax, 'd')
save(fig, 'fig4_carbon')

# ======================= Fig 5 =======================
Rb = pd.read_csv(RES/'table_targeting_robustness.csv'); Rb = Rb[Rb.solution == 'single']
S2 = pd.read_csv(RES/'table_review2_sensitivity.csv')
add = []
for sname, vname in (('uniform penalty', 'uniform penalty'), ('demand band 2%', 'demand band 2%'), ('no reliability rows', 'no reliability rows')):
    g = S2[S2.sensitivity == sname].set_index('design')
    add.append(dict(variant=vname, solution='single', irr_spread=g.loc['spread', 'irrigation'], irr_target=g.loc['targeted', 'irrigation'],
                    cost_saved_bnEUR=g.loc['spread', 'cost']-g.loc['targeted', 'cost'], exc_spread=g.loc['spread', 'exceedance'],
                    exc_target=g.loc['targeted', 'exceedance'], dVA_bnEUR=g.loc['spread', 'VA_forgone']-g.loc['targeted', 'VA_forgone']))
Rb = pd.concat([Rb, pd.DataFrame(add)], ignore_index=True)
names = {'uniform penalty': 'EU-wide penalty', 'demand band 2%': 'Demand band ±2%', 'no reliability rows': 'No reliability rows',
         'central': 'Central', 'return flow 0.5': 'Return-flow credit 0.5', 'return flow 0.25': 'Return-flow credit 0.25',
         'theta 0.2': 'θ = 0.2', 'theta 0.6': 'θ = 0.6', 'irrigation cost x2': 'Irrigation cost ×2',
         'penalty x0.1': 'Penalty ×0.1', 'penalty x10': 'Penalty ×10', 'drier regime': 'Drier regime'}
fig = plt.figure(figsize=(7.2, 6.0))
outer = fig.add_gridspec(2, 1, height_ratios=[1.1, 0.85], hspace=0.32)
top = outer[0].subgridspec(1, 2, width_ratios=[2.1, 0.9], wspace=0.3)
bot = outer[1].subgridspec(1, 2, width_ratios=[1.2, 1], wspace=0.35)
# a: heatmap
ax = fig.add_subplot(top[0])
Rb = Rb.reset_index(drop=True)
mets = [('Modernisation\navoided (%)', 100*(1-Rb.irr_target/Rb.irr_spread), SEQB, (0, 80), '{:.0f}'),
        ('Cost saved\n(bn EUR yr⁻¹)', Rb.cost_saved_bnEUR, SEQB, (0, 1.4), '{:.2f}'),
        ('Δ over-abstraction\n(bn m³)', Rb.exc_target-Rb.exc_spread, None, (-0.2, 0.2), '{:+.2f}'),
        ('Δ value added\n(bn EUR)', Rb.dVA_bnEUR, SEQB, (0, 0.2), '{:+.2f}')]
DIV = LinearSegmentedColormap.from_list('div', ['#1c5cab', '#86b6ef', '#f0efec', '#f49c74', '#c9501f'])
for j, (lab, vals, cm_, (lo_, hi_), fmt) in enumerate(mets):
    cm_ = cm_ or DIV
    for i, v in enumerate(vals):
        col = cm_(np.clip((v-lo_)/(hi_-lo_), 0, 1))
        ax.add_patch(plt.Rectangle((j, i), 0.96, 0.92, color=col))
        lum = np.dot(matplotlib.colors.to_rgb(col), [0.299, 0.587, 0.114])
        txt = fmt.format(v).replace('-', '−') if abs(v) >= 0.005 or j != 2 else '0.00'
        ax.text(j+0.48, i+0.46, txt, ha='center', va='center', fontsize=6.3, color='white' if lum < 0.5 else INK)
ax.set_xlim(0, 4); ax.set_ylim(len(Rb), 0)
ax.set_xticks(np.arange(4)+0.48); ax.set_xticklabels([m[0] for m in mets], fontsize=6.2); ax.xaxis.tick_top()
ax.set_yticks(np.arange(len(Rb))+0.46); ax.set_yticklabels([names[v] for v in Rb.variant], fontsize=6.3)
ax.tick_params(length=0)
for sp_ in ax.spines.values(): sp_.set_visible(False)
ax.set_title('Targeting against the national programme, by sensitivity run', pad=24); panel(ax, 'a', y=1.1)
# b: targeting saving by scenario (strip plot)
ax = fig.add_subplot(top[1])
def loadsc(stem):
    d = pd.read_csv(RES/'crosseval'/f'costeff_YEAR2030_EFLOW1_DELTA0.05_CAPBOUND1_DESIGN2_CO2CAP1_{stem}.csv')
    return d[d.model == 'single'].groupby(['scenario', 'water']).irrigation.sum()
su, st = loadsc('BASIN1_CO2CAP_POWER0_PRDRY0'), loadsc('BASIN1_CO2CAP_POWER0_PRDRY0_TARGET2')
cut = (100*(1-st/su)).reset_index(name='cut')
WO = ['none', 'desal', 'reuse', 'both']; WN = {'none': 'None', 'desal': 'Desal.', 'reuse': 'Reuse', 'both': 'Both'}
PC = {'P05': '#0d366b', 'P10': '#3987e5', 'P20': '#9ec5f4'}
rng = np.random.default_rng(1)
for i_, wname in enumerate(WO):
    sub = cut[cut.water == wname]
    for _, r in sub.iterrows():
        ax.scatter(i_+rng.uniform(-0.18, 0.18), r.cut, s=34, color=PC[r.scenario], edgecolor=SURF, linewidth=0.6, zorder=3)
    ax.hlines(sub.cut.mean(), i_-0.3, i_+0.3, color=INK2, lw=1)
for k_, lab_ in (('P05', 'p = 0.05'), ('P10', 'p = 0.10'), ('P20', 'p = 0.20')):
    ax.scatter([], [], s=26, color=PC[k_], label=lab_)
ax.axhline(cut.cut.mean(), color=TARGET, lw=0.8, ls='--')
ax.text(3.45, cut.cut.mean()+0.6, f'mean {cut.cut.mean():.0f}%', ha='right', fontsize=6, color=TARGET)
ax.set_xticks(range(4)); ax.set_xticklabels([WN[w_] for w_ in WO]); ax.set_xlabel('Alternative water')
ax.set_ylim(np.floor(cut.cut.min())-3, np.ceil(cut.cut.max())+7)
ax.set_ylabel('Saving from targeting (%)'); ax.legend(loc='upper right', fontsize=6, handletextpad=0.2); grid(ax)
ax.set_title('Targeting saving by scenario'); panel(ax, 'b')
# c: Spain map, fragments over the summer limit under two baselines
sp_f = pd.read_csv(RES/'natr_spain_fragments.csv')
o0 = set(sp_f[(sp_f.natr == 0) & sp_f.over_q3].frag.str.split('|').str[0]); o2 = set(sp_f[(sp_f.natr == 2) & sp_f.over_q3].frag.str.split('|').str[0])
st_ = {sb_: 2.5 for sb_ in o0} | {sb_: 1.5 for sb_ in o2-o0}
es_sb = set(sp_f.frag.str.split('|').str[0])
for sb_ in es_sb:
    st_.setdefault(sb_, 0.5)
ax = fig.add_subplot(bot[0])
cm3 = matplotlib.colors.ListedColormap(['#f0efec', ORNG[2], ORNG[5]]); nm3 = BoundaryNorm([0, 1, 2, 3], 3)
draw_map(ax, st_, cm3, nm3, ext=(-10, 4.5, 35.8, 44.0))
ax.legend(handles=[Patch(color=ORNG[5], label=f'Over the summer limit, central ({len(o0)})'),
                   Patch(color=ORNG[2], label=f'Added when basin WEI+ is scaled up (+{len(o2-o0)})')],
          loc='lower center', bbox_to_anchor=(0.5, -0.24), fontsize=6)
ax.set_title('Spanish basins over the summer limit'); panel(ax, 'c', x=-0.03)
# d: bridge test as a slope chart
Nb = pd.read_csv(RES/'table_natr_bridge.csv', keep_default_na=False); Nb = Nb[Nb.solution == 'single']
labs = ['Eurostat', 'Outlet\nsum', 'Basin\nscaled']
gap, rec = [], []
for b_ in Nb.baseline.unique():
    g = Nb[Nb.baseline == b_].set_index('plan'); na_, nq_, bq_ = g.loc['NA', 'eval_BQ'], g.loc['NQ', 'eval_BQ'], g.loc['BQ', 'eval_BQ']
    gap.append(na_-bq_); rec.append(100*(na_-nq_)/(na_-bq_))
ax = fig.add_subplot(bot[1])
xs = np.arange(3)
ax.plot(xs, rec, color=RESO['NQ'], lw=1.6, zorder=2)
ax.plot(xs, [100]*3, color=RESO['BQ'], lw=1.6, zorder=2)
ax.scatter(xs, [100]*3, s=[g_*90 for g_ in gap], color=RESO['BQ'], zorder=3, edgecolor=SURF)
ax.scatter(xs, rec, s=40, color=RESO['NQ'], zorder=3, edgecolor=SURF)
for xx, r_, g_ in zip(xs, rec, gap):
    lowest = r_ == min(rec)
    ax.text(xx, r_-10 if lowest else r_+6, f'{r_:.0f}%', ha='center', va='center', fontsize=6.3, color=INK2)
    ax.text(xx, 110, f'gap {g_:.2f}', ha='center', fontsize=6.3, color=RESO['BQ'])
ax.text(2.25, 100, 'Sub-basin\naccounts', va='center', fontsize=6, color=RESO['BQ'])
ax.text(2.25, rec[-1], 'Quarterly\nnational', va='center', fontsize=6, color=RESO['NQ'])
ax.set_xticks(xs); ax.set_xticklabels(labs, fontsize=6); ax.set_xlim(-0.35, 2.75); ax.set_ylim(-8, 122)
ax.set_ylabel('Share of the NA–BQ gap recovered (%)'); grid(ax)
ax.set_title('Water baselines (Spain)'); panel(ax, 'd')
save(fig, 'fig5_robustness')
print('figures written to', FIG)
