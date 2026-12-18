"""Write results/final/numbers.tex (LaTeX macros) and table .tex files from numbers.json, so no number in the final report is typed by hand."""
import json
import math

OUT = 'results/final/'
N = json.load(open(OUT + 'numbers.json'))
M = {}


def f(x: float, d: int = 3) -> str:
    """Fixed decimals with a true minus sign."""
    s = f'{x:.{d}f}'
    return s.replace('-', '−') if not s.startswith('-0.' + '0' * d) else s[1:]


def pv(p: float) -> str:
    """p or q value as printed in text."""
    if p < 0.001:
        e = math.floor(math.log10(p)); m = p / 10 ** e
        return f'{m:.1f}\\times10^{{{e}}}'
    return f'{p:.3f}'


def ptxt(p: float) -> str:
    return f'$p < 0.001$' if p < 0.001 else f'$p = {p:.3f}$'


def qtxt(q: float) -> str:
    return f'$q < 0.001$' if q < 0.001 else f'$q = {q:.3f}$'


def est(name: str, r: dict, d: int = 3) -> None:
    """Macros \\<name>B, \\<name>CI (95%), \\<name>P."""
    M[name + 'B'] = f(r['b'], d)
    M[name + 'CI'] = f'{f(r["lo"], d)} to {f(r["hi"], d)}'
    M[name + 'P'] = ptxt(r['p'])
    if 'lo90' in r:
        M[name + 'CIninety'] = f'{f(r["lo90"], d)} to {f(r["hi90"], d)}'
    if 'se' in r:
        M[name + 'SE'] = f(r['se'], 4)


# cohort
M.update(nTot=str(N['n']), nLoss=str(N['n_loss']), nHD=str(N['n_hd']), medLF=f(100 * N['medLF'], 1))
st = N['status_all']
M.update(nLOH=str(st['LOH']), nWT=str(st['WT']), nGain=str(st['gain']), pctHD=f(100 * st['HD'] / N['n'], 1),
         pctLoss=f(100 * N['n_loss'] / N['n'], 0), coMTAP=f(100 * N['co_mtap'], 0), coIFNB=f(100 * N['co_ifnb1'], 0))
for s in ['LumA', 'LumB', 'Her2', 'Basal']:
    tot = sum(N['status'][c][s] for c in N['status'])
    M['pctLoss' + s] = f(100 * (N['status']['HD'][s] + N['status']['LOH'][s]) / tot, 0)
    M['pctHD' + s] = f(100 * N['status']['HD'][s] / tot, 1)
    M['n' + s] = str(tot)
# ladder and main test
for k, r in N['ladder'].items():
    est('lad' + k.replace('0', 'Zero').replace('1', 'One').replace('2', 'Two').replace('3', 'Three'), r)
M['nCtrl'] = f"{sum(N['pc'][c]['raw']['n'] for c in ['HNSC', 'LUSC', 'LUAD', 'SKCM']):,}"
M.update(burdenLossPct=f(100 * N['burden_by_loss']['1'], 0), burdenNoLossPct=f(100 * N['burden_by_loss']['0'], 0), burdenCoef=f(N['burden_coef_M2'], 2))
M.update(niZ=f(N['ni_z'], 2), niP=pv(N['ni_p']), mde=f(N['mde'], 2), ppB=f(N['pp_b'], 2),
         ppCI=f'{f(N["pp_lo"], 2)} to {f(N["pp_hi"], 2)}', ppMargin=f(N['pp_margin'], 2),
         hcSE=f(N['hc3'][0], 4), hcCI=f'{f(N["hc3"][1])} to {f(N["hc3"][2])}',
         rPurity=f(N['r2_purity'], 2), rMThree=f(N['r2_M3'], 2))
# checks
names = {'Deep deletion vs all others': 'chkHD', 'Without LF + purity > 1': 'chkImp', 'Without 10 most influential': 'chkCook', 'Beta regression': 'chkBeta'}
for k, v in N['checks'].items():
    est(names[k], v)
M.update(nImp=str(N['n_impossible']), topImp=str(N['top10_impossible']), cookMax=f(N['cook_max'], 3), cookNfour=str(N['cook_n4n']))
# subtypes
for s, r in N['subtype'].items():
    est('sub' + s, r); M['subN' + s] = str(N['subtype_nloss'][s])
M.update(interF=f(N['inter_F'], 2), interP=f(N['inter_p'], 2))
# positive controls
for ct, v in N['pc'].items():
    est('pc' + ct + 'Raw', v['raw']); est('pc' + ct + 'Adj', v['adj']); M['pc' + ct + 'N'] = str(v['raw']['n']); M['pc' + ct + 'NL'] = str(v['n_loss'])
# Han
han = {h['cohort']: h for h in N['han']}
inf = [h for h in N['han'] if h['cohort'] != 'BRCA']
M['hanSigLower'] = str(sum(1 for h in inf if h['q'] < 0.05 and h['diff_pp'] < 0))
M['hanSigHigher'] = str(sum(1 for h in inf if h['q'] < 0.05 and h['diff_pp'] > 0))
M['hanLower'] = str(sum(1 for h in inf if h['diff_pp'] < 0))
br = han['BRCA']
M.update(hanBRCAhd=str(br['n_hd']), hanBRCAwt=str(br['n_wt']), hanBRCAmedHD=f(100 * br['med_hd'], 1), hanBRCAmedWT=f(100 * br['med_wt'], 1),
         hanBRCAdiff=f(br['diff_pp'], 1), hanBRCAp=f(br['p'], 3), hanLGG=', '.join(N['lgg_subtypes']).replace('_', r'\_'))
# scan
sc = {(r['arm'], r['dir']): r for r in N['scan_top'] + N['scan_9p']}
g1 = sc[('1q', 'gain')]
M.update(scanN=str(N['scan_n']), scanTests=str(N['scan_tests']), scanArms=str(N['scan_arms']), scanSig=str(N['scan_q05']),
         scanTcut=f(N['scan_tcut'], 2), scanOneqB=f(g1['b'], 4), scanOneqCI=f'{f(g1["lo"], 4)} to {f(g1["hi"], 4)}',
         scanOneqT=f(g1['t'], 2), scanOneqQ=qtxt(g1['q']), scanSecondArm=N['scan_top'][1]['arm'] + ' ' + N['scan_top'][1]['dir'],
         scanSecondQ=f(N['scan_top'][1]['q'], 2), scanNinepB=f(sc[('9p', 'loss')]['b'], 4), scanNinepT=f(sc[('9p', 'loss')]['t'], 2),
         scanNinepQ=f(sc[('9p', 'loss')]['q'], 2), scanOneqWhole=f(10 * g1['b'], 3))
# dosage
c = N['cis']
for gname in ['CDKN2A', 'MTAP']:
    for k, lab in [('-2', 'HD'), ('-1', 'Loh'), ('0', 'WT'), ('1', 'Gain')]:
        M['cis' + gname.replace('2', 'Two') + lab] = f(c[gname][k], 1)
M['cisMTAPnHD'] = str(c['MTAP_n']['-2'])
M.update(bandMed=f(N['band_rho_med'], 2), bandN=str(N['band_rho_n']), bandGt=str(N['band_rho_gt02']), bandNinep=f(N['band_rho_9p21'], 2),
         bandOneqMin=f(min(N['band_rho_1q'].values()), 2), bandOneqMax=f(max(N['band_rho_1q'].values()), 2))
# 1q
qn = {'raw': 'qRaw', 'subtype': 'qSub', 'no purity (total LF)': 'qNoPur', '+ purity': 'qPur', 'non-cancer share': 'qShare'}
for k, v in N['q1'].items():
    est(qn[k], v)
est('pNineShare', N['p9_share']); est('qShareNoImp', N['q1_share_noimp']); M['oddsShare'] = f(math.exp(N['q1']['non-cancer share']['b']), 2); M['oddsShareNoImp'] = f(math.exp(N['q1_share_noimp']['b']), 2)
for ct, v in N['split'].items():
    est('spl' + ct + 'HD', v['hd']); est('spl' + ct + 'One', v['one'])
M['classMThree'] = N['class_M3'].replace('(', '').replace(')', '')
est('qSixteen', N['l16q_coef'])
M.update(nOneq=str(N['n_g1q']), pctOneq=f(100 * N['n_g1q'] / N['n'], 0), nSixteen=str(N['n_l16q']),
         purOneq=f(N['pur_g1q']['1'], 3), purNoOneq=f(N['pur_g1q']['0'], 3))
# METABRIC
M.update(mbN=f"{N['mb_n']:,}", mbOneq=str(N['mb_g1q']), mbLoss=str(N['mb_loss']), mbGenesOneq=str(N['mb_genes']['1q']),
         mbGenesSixteen=str(N['mb_genes']['16q']), mbGenesOther=str(N['mb_genes']['other']))
for y in ['PTPRC', 'CYT', 'CD8A']:
    est('mb' + y.replace('8', 'Eight') + 'Oneq', N['mb'][y]['g1q']); est('mb' + y.replace('8', 'Eight') + 'Loss', N['mb'][y]['loss'])

with open(OUT + 'numbers.tex', 'w') as fh:
    fh.write('% generated by make_numbers.py from numbers.json; do not edit\n')
    words = dict(zip('0123456789', ['Zero', 'One', 'Two', 'Three', 'Four', 'Five', 'Six', 'Seven', 'Eight', 'Nine']))
    clean = {''.join(words.get(ch, ch) for ch in k): v for k, v in M.items()}
    assert len(clean) == len(M)
    for k, v in clean.items():
        assert k.isalpha(), k
        fh.write(f'\\newcommand{{\\{k}}}{{{v}}}\n')

# Table: Han's comparison on LF
rows = []
for h in N['han']:
    q = '---' if h['cohort'] == 'BRCA' else ('$<0.001$' if h['q'] < 0.001 else f'{h["q"]:.3f}')
    p = '$<0.001$' if h['p'] < 0.001 else f'{h["p"]:.3f}'
    rows.append(f'{h["cohort"].replace("_", " ")} & {h["n_hd"]} & {h["n_wt"]} & {100 * h["hd_freq"]:.0f} & {100 * h["med_hd"]:.1f} & {100 * h["med_wt"]:.1f} & {f(h["diff_pp"], 1)} & {p} & {q} \\\\')
rows.insert(len(rows) - 1, '\\midrule')
open(OUT + 'han_table.tex', 'w').write('\n'.join(rows) + '\n\\bottomrule\n')

# Table: main estimate and checks
L = N['ladder']; C = N['checks']
tab = [('M0: loss only', L['M0']), ('M1: + subtype', L['M1']), ('M2: + burden outside 9p', L['M2']), ('M3: + purity (main model)', L['M3']),
       ('M3 with deep deletion only', C['Deep deletion vs all others'])]
rows = [f'{lab} & {r["n"]} & {f(r["b"])} & {f(r["lo"])} & {f(r["hi"])} & {r["p"]:.3f} \\\\' for lab, r in tab]
rows.insert(4, '\\midrule')
open(OUT + 'checks_table.tex', 'w').write('\n'.join(rows) + '\n\\bottomrule\n')
print(len(M), 'macros')

# Study guide extras: worked pp conversion and BH steps on Han's 12 p values
lg = math.log(N['medLF'] / (1 - N['medLF'])); b3 = N['ladder']['M3']['b']
extra = dict(logitMed=f(lg, 3), logitShift=f(lg + b3, 3), lfShift=f(100 / (1 + math.exp(-(lg + b3))), 2), medLFfull=f(100 * N['medLF'], 2),
             hcLadB=f(b3, 4), ciHalf=f(N['ladder']['M3']['hi'] - b3, 4))
with open(OUT + 'numbers.tex', 'a') as fh:
    for k, v in extra.items():
        fh.write(f'\\newcommand{{\\{k}}}{{{v}}}\n')
top = N['scan_top']; m_tests = N['scan_tests']; rows = []
for i, h in enumerate(top, 1):
    thr = i / m_tests * 0.05
    pp_ = f'${pv(h["p"])}$' if h['p'] < 0.001 else f'{h["p"]:.3f}'
    rows.append(f'{i} & {h["arm"]} {h["dir"]} & {f(h["t"], 2)} & {pp_} & {thr:.5f} & {"yes" if h["p"] <= thr else "no"} & {h["q"]:.3f} \\\\')
open(OUT + 'bh_table.tex', 'w').write('\n'.join(rows) + '\n\\bottomrule\n')
