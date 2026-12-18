"""Analyses of the final report (reports/final/): 9p21.3 loss in breast, positive controls, arm scan, gene dosage, 1q gain, METABRIC.

Run from the project folder after the Snakemake pipeline (it needs data/processed/panc.pkl and results/x21_band_tests_x20.csv):
    pixi run final
Writes results/final/numbers.json, han_lf.csv, arm_scan.csv and fig/*.pdf. Plain OLS standard errors throughout.
METABRIC and the HNSC/LGG subtypes come from the cBioPortal API; the METABRIC download is cached in data/processed/.
"""
import os, re, sys, json, warnings, requests
warnings.filterwarnings('ignore')
sys.path.insert(0, 'scripts')
from common import *
import statsmodels.formula.api as smf
from statsmodels.othermod.betareg import BetaModel
from statsmodels.stats.multitest import multipletests
from scipy.stats import mannwhitneyu, norm, t as tdist
import matplotlib
matplotlib.use('pdf')
import matplotlib.pyplot as plt

OUT = 'results/final/'
os.makedirs(OUT + 'fig', exist_ok=True)
ACC, ORG, GREY, LIGHT = '#1F4E9A', '#C2671B', '#6b7280', '#d1d5db'
plt.rcParams.update({'font.size': 8.5, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42,
                     'axes.labelsize': 8.5, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 7.5})
rng = np.random.default_rng(2026)
N = {}
expit = lambda x: 1 / (1 + np.exp(-x))

def ols(df, f, term):
    """Plain OLS (t-based CI) for one term."""
    r = smf.ols(f, df).fit(); ci = r.conf_int().loc[term]; ci9 = r.conf_int(0.10).loc[term]
    return dict(b=r.params[term], se=r.bse[term], lo=ci[0], hi=ci[1], lo90=ci9[0], hi90=ci9[1], p=r.pvalues[term], n=int(r.nobs))

# ---------------- data
m = pd.read_pickle(P + 'panc.pkl')
X, g, keys = load_gistic(); kidx = {k: i for i, k in enumerate(keys)}
def arm_share(df, arm, gain):
    ix = np.where(g.arm.values == arm)[0]; Xa = X[ix][:, [kidx[k] for k in df.key]]
    return ((Xa >= 1) if gain else (Xa <= -1)).mean(0)
b = m[(m.ct == 'BRCA') & m['sub'].isin(['LumA', 'LumB', 'Basal', 'Her2'])]
b = b.dropna(subset=['purity', 'AS', 'ploidy', 'WGD', 'logitLF']).reset_index(drop=True)
b['loss'] = (b.g_CDKN2A <= -1).astype(int); b['hd'] = (b.g_CDKN2A <= -2).astype(int)
medLF = b.LF.median(); pp = lambda d: 100 * (expit(LOGIT(medLF) + d) - medLF)
N.update(n=len(b), n_loss=int(b.loss.sum()), n_hd=int(b.hd.sum()), medLF=medLF)

# ---------------- step 1: 9p21 status in breast
cat = pd.cut(b.g_CDKN2A, [-3, -1.5, -0.5, 0.5, 3], labels=['HD', 'LOH', 'WT', 'gain'])
tab = pd.crosstab(b['sub'], cat); N['status'] = tab.to_dict(); N['status_all'] = cat.value_counts().to_dict()
lossb = b[b.loss == 1]
N['co_mtap'] = float((lossb.g_MTAP <= -1).mean()); N['co_ifnb1'] = float((lossb.g_IFNB1 <= -1).mean())

# ---------------- step 2: ladder, plain errors, one-sided test
lad = {'M0': '', 'M1': ' + C(sub)', 'M2': ' + C(sub) + burden_ex9p', 'M3': ' + C(sub) + burden_ex9p + purity'}
L = {k: ols(b, 'logitLF ~ loss' + v, 'loss') for k, v in lad.items()}; N['ladder'] = L
M3 = L['M3']; N['ni_z'] = (M3['b'] + 0.10) / M3['se']; N['ni_p'] = 1 - norm.cdf(N['ni_z'])
N['mde'] = 2.8 * M3['se']; N['pp_b'] = pp(M3['b']); N['pp_lo'] = pp(M3['lo']); N['pp_hi'] = pp(M3['hi']); N['pp_margin'] = pp(-0.10)
hc3 = smf.ols('logitLF ~ loss' + lad['M3'], b).fit(cov_type='HC3'); N['hc3'] = [hc3.bse['loss'], *hc3.conf_int().loc['loss']]
N['burden_by_loss'] = b.groupby('loss').burden_ex9p.mean().to_dict(); N['burden_coef_M2'] = smf.ols('logitLF ~ loss' + lad['M2'], b).fit().params['burden_ex9p']
N['r2_purity'] = smf.ols('logitLF ~ purity', b).fit().rsquared; N['r2_M3'] = smf.ols('logitLF ~ loss' + lad['M3'], b).fit().rsquared

# ---------------- step 3: checks
f3 = 'logitLF ~ {x} + C(sub) + burden_ex9p + purity'
fit3 = smf.ols(f3.format(x='loss'), b).fit(); cook = fit3.get_influence().cooks_distance[0]
top10 = np.argsort(cook)[::-1][:10]; imp = (b.LF + b.purity > 1)
N['n_impossible'] = int(imp.sum()); N['top10_impossible'] = int(imp.iloc[top10].sum())
N['cook_max'] = float(cook.max()); N['cook_n4n'] = int((cook > 4 / len(b)).sum())
chk = {'Deep deletion vs all others': ols(b, f3.format(x='hd'), 'hd'),
       'Without LF + purity > 1': ols(b[~imp], f3.format(x='loss'), 'loss'),
       'Without 10 most influential': ols(b.drop(index=top10), f3.format(x='loss'), 'loss')}
bb = b.assign(LFc=b.LF.clip(1e-3, 1 - 1e-3))
br = BetaModel.from_formula('LFc ~ loss + C(sub) + burden_ex9p + purity', bb).fit(disp=0)
chk['Beta regression'] = dict(b=br.params['loss'], lo=br.conf_int().loc['loss'][0], hi=br.conf_int().loc['loss'][1], p=br.pvalues['loss'], n=len(bb))
N['checks'] = chk

# ---------------- step 4: per subtype
sub_rows = {s: ols(b[b['sub'] == s], 'logitLF ~ loss + burden_ex9p + purity', 'loss') for s in ['LumA', 'LumB', 'Her2', 'Basal']}
N['subtype'] = sub_rows; N['subtype_nloss'] = b.groupby('sub').loss.sum().to_dict()
full = smf.ols('logitLF ~ loss*C(sub) + burden_ex9p + purity', b).fit(); red = smf.ols('logitLF ~ loss + C(sub) + burden_ex9p + purity', b).fit()
N['inter_F'], N['inter_p'] = full.compare_f_test(red)[:2]

# ---------------- step 5: positive controls, same model, raw and adjusted
pc = {}
for ct in ['HNSC', 'LUSC', 'LUAD', 'SKCM']:
    z = m[m.ct == ct].dropna(subset=['purity', 'logitLF', 'burden_ex9p']).copy(); z['loss'] = (z.g_CDKN2A <= -1).astype(int)
    pc[ct] = dict(raw=ols(z, 'logitLF ~ loss', 'loss'), adj=ols(z, 'logitLF ~ loss + burden_ex9p + purity', 'loss'), n_loss=int(z.loss.sum()))
pc['BRCA'] = dict(raw=L['M0'], adj=L['M3'], n_loss=N['n_loss'])
N['pc'] = pc
N['class_M3'] = classify(dict(lo95=L['M1']['lo'], hi95=L['M1']['hi'], beta=L['M1']['b']), dict(lo95=M3['lo'], hi95=M3['hi'], lo90=M3['lo90'], hi90=M3['hi90'], beta=M3['b']))
split = {}  # deep deletion and one-copy loss as separate terms, same covariates as above
for ct in ['HNSC', 'SKCM', 'LUSC', 'LUAD', 'BRCA']:
    z = b.copy() if ct == 'BRCA' else m[m.ct == ct].dropna(subset=['purity', 'logitLF', 'burden_ex9p']).copy()
    z['hd'] = (z.g_CDKN2A <= -2).astype(int); z['one'] = (z.g_CDKN2A == -1).astype(int)
    f = 'logitLF ~ hd + one + burden_ex9p + purity' + (' + C(sub)' if ct == 'BRCA' else '')
    split[ct] = dict(hd=ols(z, f, 'hd'), one=ols(z, f, 'one'))
N['split'] = split

# ---------------- Han's comparison on LF: HD vs WT, Wilcoxon, BH (Han's cohorts, no adjustment)
def subtype(study):
    d = pd.DataFrame(requests.get(f'https://www.cbioportal.org/api/studies/{study}/clinical-data',
                     params=dict(clinicalDataType='PATIENT', projection='SUMMARY', pageSize=100000), timeout=120).json())
    return d[d.clinicalAttributeId == 'SUBTYPE'].set_index('patientId').value.to_dict()
st = {**subtype('hnsc_tcga_pan_can_atlas_2018'), **subtype('lgg_tcga_pan_can_atlas_2018')}
N['lgg_subtypes'] = sorted({v for k, v in st.items() if str(v).startswith('LGG')})
HAN = ['BLCA', 'ESCA', 'GBM', 'HNSC_HPV-', 'LGG_IDHwt', 'LUAD', 'LUSC', 'MESO', 'PAAD', 'SARC', 'SKCM', 'STAD']
han = []
for coh in HAN + ['BRCA']:
    ct = coh.split('_')[0]; z = m[m.ct == ct].dropna(subset=['LF']).copy()
    if coh == 'HNSC_HPV-': z = z[z.pat.map(st) == 'HNSC_HPV-']
    if coh == 'LGG_IDHwt': z = z[z.pat.map(st).isin([v for v in N['lgg_subtypes'] if 'IDHwt' in v])]
    hd, wt = z[z.g_CDKN2A <= -2].LF, z[z.g_CDKN2A == 0].LF
    if len(hd) < 3: han.append(dict(cohort=coh, n_hd=len(hd), n_wt=len(wt))); continue
    han.append(dict(cohort=coh, n_hd=len(hd), n_wt=len(wt), hd_freq=len(hd) / len(z), med_hd=hd.median(), med_wt=wt.median(),
                    diff_pp=100 * (hd.median() - wt.median()), p=mannwhitneyu(hd, wt, alternative='two-sided').pvalue))
han = pd.DataFrame(han); ok = han.cohort.isin(HAN) & han.p.notna()
han.loc[ok, 'q'] = multipletests(han.loc[ok, 'p'], method='fdr_bh')[1]; N['han'] = han.to_dict('records')

# ---------------- step 6: professor's arm scan (MSigDB C1 arms, arm share, BH over all tests)
gmt = [l.rstrip('\n').split('\t') for l in open(D + 'c1.all.v2024.1.Hs.symbols.gmt')]
cna = pd.read_csv(D + 'brca_cna_gistic.txt', sep='\t'); cna = cna.drop(columns=[c for c in ['Entrez_Gene_Id', 'Cytoband'] if c in cna]).groupby('Hugo_Symbol').first()
cna.columns = [c[:15] for c in cna.columns]; cna = cna.loc[:, ~cna.columns.duplicated()]
cmm = cna[[k for k in b.key if k in cna.columns]].apply(pd.to_numeric, errors='coerce')
arms = {}
for row in gmt:
    mt = re.match(r'^chr(\d+|X|Y)([pq])', row[0])
    if mt: arms.setdefault('chr' + mt.group(1) + mt.group(2), set()).update(row[2:])
arms = {a: sorted(s & set(cmm.index)) for a, s in arms.items()}; arms = {a: s for a, s in arms.items() if len(s) >= 30}
allg = sorted(set().union(*arms.values())); alt = (cmm.loc[allg].abs() >= 1)
bs = b[b.key.isin(cmm.columns)].copy().reset_index(drop=True)
scan = []
for a, gs in arms.items():
    out = alt.drop(index=gs); bs['bout'] = out[bs.key].mean(0).values
    for d, f in [('gain', lambda M: M >= 1), ('loss', lambda M: M <= -1)]:
        bs['x'] = 10 * f(cmm.loc[gs, bs.key]).mean(0).values
        r = ols(bs, 'logitLF ~ x + C(sub) + purity + bout', 'x'); scan.append(dict(arm=a[3:], dir=d, t=r['b'] / r['se'], **r))
scan = pd.DataFrame(scan); scan['q'] = multipletests(scan.p, method='fdr_bh')[1]; scan = scan.sort_values('p').reset_index(drop=True)
N['scan_n'], N['scan_tests'], N['scan_arms'] = len(bs), len(scan), len(arms); N['scan_top'] = scan.head(5).to_dict('records')
N['scan_9p'] = scan[(scan.arm == '9p') & (scan.dir == 'loss')].to_dict('records'); N['scan_q05'] = int((scan.q < 0.05).sum())

# ---------------- step 7: cis dosage
rna = pd.read_csv(D + 'brca_rna_rsem.txt', sep='\t').dropna(subset=['Hugo_Symbol']).groupby('Hugo_Symbol').first().drop(columns='Entrez_Gene_Id')
rna.columns = [c[:15] for c in rna.columns]
cis = {}
for gname in ['CDKN2A', 'MTAP']:
    e = np.log2(rna.loc[gname].reindex(b.key).astype(float) + 1); grp = b['g_' + gname].clip(-2, 1)
    cis[gname] = {int(k): float(v) for k, v in e.groupby(grp.values).median().items()}
    cis[gname + '_n'] = {int(k): int(v) for k, v in e.groupby(grp.values).count().items()}
N['cis'] = cis
bt = pd.read_csv('results/x21_band_tests_x20.csv'); N['band_rho_med'] = bt.rho_cn.median(); N['band_rho_n'] = len(bt)
N['band_rho_gt02'] = int((bt.rho_cn > 0.2).sum()); N['band_rho_9p21'] = float(bt[bt.band == 'chr9p21'].rho_cn.iloc[0])
N['band_rho_1q'] = bt[bt.band.str.startswith('chr1q')].set_index('band').rho_cn.round(2).to_dict()

# ---------------- step 8: 1q gain, two estimands
b['g1q'] = (arm_share(b, '1q', True) >= 0.8).astype(int); b['l16q'] = (arm_share(b, '16q', False) >= 0.8).astype(int)
b['bex1q'] = burden_ex(b, ['1q']).values
b['logitLFs'] = LOGIT((b.LF / (1 - b.purity)).clip(0.01, 0.99))
q = {'raw': 'logitLF ~ g1q', 'subtype': 'logitLF ~ g1q + C(sub)', 'no purity (total LF)': 'logitLF ~ g1q + C(sub) + bex1q + l16q',
     '+ purity': 'logitLF ~ g1q + C(sub) + bex1q + l16q + purity', 'non-cancer share': 'logitLFs ~ g1q + C(sub) + bex1q + l16q'}
N['q1'] = {k: ols(b, f, 'g1q') for k, f in q.items()}; N['n_g1q'] = int(b.g1q.sum()); N['n_l16q'] = int(b.l16q.sum())
N['p9_share'] = ols(b, 'logitLFs ~ loss + C(sub) + burden_ex9p', 'loss')
N['q1_share_noimp'] = ols(b[~imp], q['non-cancer share'], 'g1q')
N['pur_g1q'] = b.groupby('g1q').purity.mean().to_dict(); N['l16q_coef'] = ols(b, q['+ purity'], 'l16q')

# ---------------- step 9: METABRIC (cBioPortal API, sampled genes as in the midterm)
API = 'https://www.cbioportal.org/api'
def post(url, body): r = requests.post(API + url, json=body, timeout=600); r.raise_for_status(); return r.json()
ent = pd.read_csv(D + 'brca_rna_rsem.txt', sep='\t', usecols=['Hugo_Symbol', 'Entrez_Gene_Id']).dropna().drop_duplicates('Hugo_Symbol').set_index('Hugo_Symbol').Entrez_Gene_Id.astype(int)
armg = {a: [x for x in sorted(set().union(*[set(r[2:]) for r in gmt if re.match(rf'^{a}[0-9]', r[0])])) if x in ent.index] for a in ['chr1q', 'chr16q']}
other = sorted(set(ent.index) & set().union(*[set(r[2:]) for r in gmt if re.match(r'^chr', r[0]) and not re.match(r'^chr(1q|16q|9p)', r[0])]))
pick = {'1q': list(rng.choice(armg['chr1q'], 200, replace=False)), '16q': list(rng.choice(armg['chr16q'], 80, replace=False)),
        'other': list(rng.choice(other, 600, replace=False)), '9p21': ['CDKN2A', 'MTAP']}
genes = sorted(set(sum(pick.values(), [])))
inv = {int(v): k for k, v in ent.items()}; eg = ['PTPRC', 'GZMA', 'PRF1', 'CD8A']; cache = P + 'metabric_cache.pkl'
if os.path.exists(cache): CN, E, cl = pd.read_pickle(cache)
else:
    rows = []
    for i in range(0, len(genes), 100):
        rows += post('/molecular-profiles/brca_metabric_cna/molecular-data/fetch?projection=SUMMARY',
                     {'sampleListId': 'brca_metabric_cna', 'entrezGeneIds': [int(ent[x]) for x in genes[i:i + 100]]})
    CN = pd.DataFrame(rows).pivot_table(index='sampleId', columns='entrezGeneId', values='value', aggfunc='first')
    CN.columns = [inv[c] for c in CN.columns]
    E = pd.DataFrame(post('/molecular-profiles/brca_metabric_mrna/molecular-data/fetch?projection=SUMMARY',
                          {'sampleListId': 'brca_metabric_mrna', 'entrezGeneIds': [int(ent[x]) for x in eg]})).pivot_table(index='sampleId', columns='entrezGeneId', values='value', aggfunc='first')
    E.columns = [inv[c] for c in E.columns]
    cl = pd.DataFrame(requests.get(API + '/studies/brca_metabric/clinical-data', params=dict(clinicalDataType='PATIENT', projection='SUMMARY', pageSize=100000), timeout=120).json())
    cl = cl.pivot_table(index='patientId', columns='clinicalAttributeId', values='value', aggfunc='first')
    pd.to_pickle((CN, E, cl), cache)
pick = {k: [x for x in v if x in CN.columns] for k, v in pick.items()}; N['mb_genes'] = {k: len(v) for k, v in pick.items()}
mb = E.join(CN, how='inner'); mb['pat'] = mb.index; mb = mb.join(cl[['CLAUDIN_SUBTYPE', 'CELLULARITY']], on='pat')
mb = mb[mb.CLAUDIN_SUBTYPE.isin(['LumA', 'LumB', 'Her2', 'Basal'])].copy(); mb['sub'] = mb.CLAUDIN_SUBTYPE; mb['CELL'] = mb.CELLULARITY.fillna('NA')
mb['g1q'] = ((mb[pick['1q']] >= 1).mean(1) >= 0.8).astype(int); mb['l16q'] = ((mb[pick['16q']] <= -1).mean(1) >= 0.8).astype(int)
mb['bout'] = (mb[pick['other']].abs() >= 1).mean(1); mb['loss'] = (mb.CDKN2A <= -1).astype(int)
mb['CYT'] = (mb.GZMA + mb.PRF1) / 2
N['mb_n'], N['mb_g1q'], N['mb_loss'] = len(mb), int(mb.g1q.sum()), int(mb.loss.sum())
N['mb'] = {y: dict(g1q=ols(mb, f'{y} ~ g1q + C(sub) + bout + l16q + C(CELL)', 'g1q'), loss=ols(mb, f'{y} ~ loss + C(sub) + bout + C(CELL)', 'loss'))
           for y in ['PTPRC', 'CYT', 'CD8A']}

han.to_csv(OUT + 'han_lf.csv', index=False); scan.to_csv(OUT + 'arm_scan.csv', index=False)

# ---------------- figures
def fp(ax, ys, est, lo, hi, col, ms=4):
    for y, e, l, h, c in zip(ys, est, lo, hi, col):
        ax.plot([l, h], [y, y], color=c, lw=1.6); ax.plot(e, y, 'o', color=c, ms=ms)

# Fig 1: breast 9p21 (a) status, (b) ladder, (c) per subtype
fig, ax = plt.subplots(1, 3, figsize=(7.0, 2.7), gridspec_kw={'width_ratios': [1, 1.15, 1.1]})
order = ['LumA', 'LumB', 'Her2', 'Basal']; t = tab.loc[order]; frac = t.div(t.sum(1), axis=0); left = np.zeros(4)
for c, col in zip(['HD', 'LOH', 'WT', 'gain'], [ACC, '#7fa1d6', LIGHT, '#e8c39e']):
    ax[0].barh(order, frac[c], left=left, color=col, label=c); left += frac[c].values
ax[0].invert_yaxis(); ax[0].set_xlabel('share of tumours'); ax[0].legend(frameon=False, ncol=4, loc='upper center', bbox_to_anchor=(0.4, -0.28), handlelength=1, columnspacing=0.8)
ax[0].set_title('a', loc='left', fontweight='bold')
ax[1].axvline(0, color=GREY, lw=0.7, ls=':')
labs = ['M0 none', 'M1 + subtype', 'M2 + burden', 'M3 + purity']
for j, k in enumerate(L):
    y = 3 - j; r = L[k]; col = ACC if k == 'M3' else GREY
    ax[1].plot([r['lo'], r['hi']], [y, y], color=col, lw=1.6); ax[1].plot(r['b'], y, 'o', color=col, ms=4)
ax[1].set_yticks(range(4)); ax[1].set_yticklabels(labs[::-1]); ax[1].set_xlabel('effect of loss on logit(LF)'); ax[1].set_title('b', loc='left', fontweight='bold')
ax[2].axvline(0, color=GREY, lw=0.7, ls=':')
fp(ax[2], range(4)[::-1], [sub_rows[s]['b'] for s in order], [sub_rows[s]['lo'] for s in order], [sub_rows[s]['hi'] for s in order], [GREY] * 4)
ax[2].set_yticks(range(4)[::-1]); ax[2].set_yticklabels([f'{s} ({N["subtype_nloss"][s]})' for s in order]); ax[2].set_xlabel('effect of loss on logit(LF)')
ax[2].set_title('c', loc='left', fontweight='bold')
fig.tight_layout(); fig.savefig(OUT + 'fig/fig1_breast_9p21.pdf'); plt.close(fig)

# Fig 2: (a) positive controls raw vs adjusted, (b) Han's LF comparison
cts = ['HNSC', 'LUSC', 'LUAD', 'SKCM', 'BRCA']
def draw_pc(a):
    a.axvline(0, color=GREY, lw=0.7, ls=':')
    for j, ct in enumerate(cts):
        y = len(cts) - 1 - j
        for off, kind, col in [(0.15, 'raw', GREY), (-0.15, 'adj', ACC)]:
            r = pc[ct][kind]; a.plot([r['lo'], r['hi']], [y + off] * 2, color=col, lw=1.6); a.plot(r['b'], y + off, 'o', color=col, ms=4, label=('unadjusted' if kind == 'raw' else 'adjusted') if j == 0 else None)
    a.set_yticks(range(len(cts))[::-1]); a.set_yticklabels([f'{c} ({pc[c]["n_loss"]})' for c in cts]); a.set_xlabel('effect of loss on logit(LF)')
    a.legend(frameon=False, loc='lower left', fontsize=7)
fig, ax = plt.subplots(figsize=(4.0, 2.6)); draw_pc(ax); fig.tight_layout(); fig.savefig(OUT + 'fig/fig2_controls.pdf'); plt.close(fig)
fig, ax = plt.subplots(1, 2, figsize=(7.0, 3.0), gridspec_kw={'width_ratios': [1, 1.25]})
draw_pc(ax[0]); ax[0].set_title('a', loc='left', fontweight='bold')
h = han[han.p.notna()].reset_index(drop=True)
for j, r in h.iterrows():
    y = len(h) - 1 - j; ax[1].plot([100 * r.med_wt, 100 * r.med_hd], [y, y], color=LIGHT, lw=2, zorder=1)
    ax[1].plot(100 * r.med_wt, y, 'o', color=GREY, ms=4); ax[1].plot(100 * r.med_hd, y, 'o', color=ACC if (r.q < 0.05) else '#7fa1d6', ms=4)
    qs = 'not in BH family' if pd.isna(r.q) else ('q < 0.001' if r.q < 0.001 else 'q = %.3f' % r.q)
    ax[1].text(100 * max(r.med_wt, r.med_hd) + 1, y, qs, va='center', fontsize=6.5, color=GREY)
for lab, col in [('WT', GREY), ('HD, q < 0.05', ACC), ('HD, q ≥ 0.05', '#7fa1d6')]: ax[1].plot([], [], 'o', color=col, ms=4, label=lab)
ax[1].set_xlim(10, 56)
ax[1].set_yticks(range(len(h))[::-1]); ax[1].set_yticklabels([f'{c} ({n})' for c, n in zip(h.cohort, h.n_hd)])
ax[1].set_xlabel('median LF (%)'); ax[1].legend(frameon=False, loc='upper right', fontsize=7); ax[1].set_title('b', loc='left', fontweight='bold')
fig.tight_layout(); fig.savefig(OUT + 'fig/fig2_controls_han.pdf'); plt.close(fig)

# Fig 3: cis dosage (a) CDKN2A/MTAP RNA by call, (b) band score vs band copy number
def draw_dose(ax):
    for gname, off, col in [('CDKN2A', -0.12, ACC), ('MTAP', 0.12, ORG)]:
        e = np.log2(rna.loc[gname].reindex(b.key).astype(float) + 1); grp = b['g_' + gname].clip(-2, 1)
        for k in [-2, -1, 0, 1]:
            v = e[grp.values == k].dropna(); ax[0].boxplot(v, positions=[k + off], widths=0.2, showfliers=False, patch_artist=True,
                                                          boxprops=dict(facecolor=col, alpha=0.5, lw=0.6), medianprops=dict(color='k'), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6))
        ax[0].plot([], [], 's', color=col, alpha=0.5, label=gname)
    ax[0].set_xticks([-2, -1, 0, 1]); ax[0].set_xticklabels(['−2 (HD)', '−1', '0', '+1/+2']); ax[0].set_xlabel('GISTIC call of the gene'); ax[0].set_ylabel('log2(RSEM + 1)')
    ax[0].legend(frameon=False); ax[0].set_title('a', loc='left', fontweight='bold')
    ax[1].hist(bt.rho_cn, bins=30, color=LIGHT)
    for bd, col in [('chr9p21', ACC)] + [(x, ORG) for x in bt.band if x.startswith('chr1q')]:
        ax[1].axvline(bt[bt.band == bd].rho_cn.iloc[0], color=col, lw=0.8, label={'chr9p21': '9p21', 'chr1q21': '1q bands'}.get(bd))
    ax[1].legend(frameon=False, loc='upper left'); ax[1].set_xlabel('Spearman ρ, band score vs band copy number'); ax[1].set_ylabel('bands'); ax[1].set_title('b', loc='left', fontweight='bold')
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.4)); draw_dose(ax)
fig.tight_layout(); fig.savefig(OUT + 'fig/fig3_dosage.pdf'); plt.close(fig)

# Fig 4: arm scan, ranked t
s4 = scan.sort_values('t').reset_index(drop=True); fig, ax = plt.subplots(figsize=(7.0, 2.4))
cols = [ACC if (r.arm == '1q' and r.dir == 'gain') else (ORG if (r.arm == '9p' and r.dir == 'loss') else GREY) for r in s4.itertuples()]
ax.bar(range(len(s4)), s4.t, color=cols, width=0.8); ax.axhline(0, color='k', lw=0.5)
tcut = tdist.ppf(1 - 0.05 / len(scan) / 2, N['scan_n'] - 7); N['scan_tcut'] = tcut
[ax.axhline(s * tcut, color=GREY, lw=0.6, ls='--') for s in (-1, 1)]
for i, r in s4.iterrows():
    if (r.arm, r.dir) in [('1q', 'gain'), ('9p', 'loss')]: ax.text(i + 1.2, r.t if r.t < 0 else r.t + 0.15, f'{r.arm} {r.dir}', ha='left' if r.t < 0 else 'center', va='center' if r.t < 0 else 'bottom', fontsize=7)
ax.set_xticks([]); ax.set_xlabel(f'{len(s4)} tests ({len(arms)} arms × gain or loss), sorted by t'); ax.set_ylabel('t of arm share')
fig.tight_layout(); fig.savefig(OUT + 'fig/fig4_arm_scan.pdf'); plt.close(fig)

# Fig 5: 1q (a) estimands in TCGA, (b) METABRIC
fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.4), gridspec_kw={'width_ratios': [1.15, 1]})
ks = list(N['q1']); ax[0].axvline(0, color=GREY, lw=0.7, ls=':')
fp(ax[0], range(len(ks))[::-1], [N['q1'][k]['b'] for k in ks], [N['q1'][k]['lo'] for k in ks], [N['q1'][k]['hi'] for k in ks],
   [ACC if k == 'non-cancer share' else GREY for k in ks])
ax[0].set_yticks(range(len(ks))[::-1]); ax[0].set_yticklabels(['unadjusted', '+ subtype', '+ burden, 16q loss', '+ purity', 'non-cancer share']); ax[0].set_xlabel('effect of 1q gain (logit)'); ax[0].set_title('a', loc='left', fontweight='bold')
ys = ['PTPRC', 'CYT', 'CD8A']; ax[1].axvline(0, color=GREY, lw=0.7, ls=':')
for j, y in enumerate(ys):
    for off, kk, col in [(0.13, 'g1q', ACC), (-0.13, 'loss', ORG)]:
        r = N['mb'][y][kk]; ax[1].plot([r['lo'], r['hi']], [2 - j + off] * 2, color=col, lw=1.6)
        ax[1].plot(r['b'], 2 - j + off, 'o', color=col, ms=4, label=('1q gain' if kk == 'g1q' else '9p21 loss') if j == 0 else None)
ax[1].set_yticks([2, 1, 0]); ax[1].set_yticklabels(ys); ax[1].set_xlabel('effect (log2 expression)'); ax[1].legend(frameon=False, fontsize=7)
ax[1].set_title('b', loc='left', fontweight='bold')
fig.tight_layout(); fig.savefig(OUT + 'fig/fig5_1q.pdf'); plt.close(fig)

# Slide variants with larger text: dosage stacked vertically, and a forest plot of the checks
with plt.rc_context({'font.size': 11, 'axes.labelsize': 11, 'xtick.labelsize': 10, 'ytick.labelsize': 10, 'legend.fontsize': 10}):
    fig, ax = plt.subplots(2, 1, figsize=(5.6, 4.8)); draw_dose(ax); fig.tight_layout(); fig.savefig(OUT + 'fig/slide_dosage_tall.pdf'); plt.close(fig)
    rows = [(f'{lab}: {form}', split[ct][key]) for ct, lab in [('BRCA', 'Breast'), ('HNSC', 'Head and neck'), ('SKCM', 'Melanoma')]
            for key, form in [('hd', 'deep deletion'), ('one', 'one-copy loss')]]
    fig, ax = plt.subplots(figsize=(7.9, 4.1)); ax.axvline(0, color=GREY, lw=0.7, ls=':')
    fp(ax, range(len(rows))[::-1], [r['b'] for _, r in rows], [r['lo'] for _, r in rows], [r['hi'] for _, r in rows],
       [ACC if lab.startswith('Breast') else GREY for lab, _ in rows], ms=6)
    ax.set_yticks(range(len(rows))[::-1]); ax.set_yticklabels([lab for lab, _ in rows]); ax.set_xlabel('effect on logit(LF), 95% CI')
    fig.tight_layout(); fig.savefig(OUT + 'fig/slide_split.pdf'); plt.close(fig)
json.dump(N, open(OUT + 'numbers.json', 'w'), indent=1, default=float)
print(json.dumps({k: N[k] for k in ['n', 'n_loss', 'ni_z', 'ni_p', 'scan_top', 'q1', 'mb_n', 'han']}, indent=1, default=float)[:6000])
