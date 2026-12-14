"""Exploratory survival analysis of the fixed neuronal–glioma signature."""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from statsmodels.duration.survfunc import SurvfuncRight, survdiff
from scipy.stats import norm, chi2


def load_cohort(root):
    inputs = root / 'legacy_week5' / 'inputs'
    d = pd.read_csv(inputs / 'LGG_model_data.csv')
    m = pd.read_csv(inputs / 'tcga_molecular_matched_samples.csv')
    genes = json.loads((inputs / 'signature_definition.json').read_text())['signature']
    assert len(genes) == 14 and d.patient.is_unique
    d = d.merge(m[['sample', 'IDH_hotspot']], on='sample', how='left', validate='one_to_one')
    assert len(d) == 510 and d.event.sum() == 125
    assert d.IDH_hotspot.notna().sum() == 508
    assert d.time.gt(0).all() and d.event.isin([0, 1]).all()
    assert d[genes].notna().all().all() and d[genes].std(ddof=0).gt(0).all()
    d['score'] = ((d[genes] - d[genes].mean()) / d[genes].std(ddof=0)).mean(axis=1)
    cutoff = float(d.score.median())
    d['high'] = d.score > cutoff
    return d, cutoff


def estimate(g):
    t = g.time.to_numpy()
    e = g.event.to_numpy()
    km = SurvfuncRight(t, e)
    # Independent product-limit calculation at the distinct event times.
    event_times = np.unique(t[e == 1])
    r = np.array([(t >= x).sum() for x in event_times])
    deaths = np.array([((t == x) & (e == 1)).sum() for x in event_times])
    np.testing.assert_allclose(km.surv_times, event_times)
    np.testing.assert_allclose(km.surv_prob, np.cumprod(1 - deaths / r))
    s = km.surv_prob
    se = km.surv_prob_se
    lower = s.copy()
    upper = s.copy()
    valid = (s > 0) & (s < 1) & np.isfinite(se)
    z = norm.ppf(.975)
    loglog = np.log(-np.log(s[valid]))
    loglog_se = se[valid] / (s[valid] * np.abs(np.log(s[valid])))
    lower[valid] = np.exp(-np.exp(loglog + z * loglog_se))
    upper[valid] = np.exp(-np.exp(loglog - z * loglog_se))
    return km, lower, upper


def logrank_manual(d):
    t = d.time.to_numpy()
    e = d.event.to_numpy()
    high = d.high.to_numpy()
    u = v = 0.
    for x in np.unique(t[e == 1]):
        risk = t >= x
        fail = (t == x) & (e == 1)
        n, n1, deaths, d1 = risk.sum(), (risk & high).sum(), fail.sum(), (fail & high).sum()
        u += d1 - deaths * n1 / n
        if n > 1:
            v += deaths * (n - deaths) * n1 * (n - n1) / (n*n*(n-1))
    return u, v


def test(d, stratified=False):
    strata = d.IDH_hotspot.to_numpy() if stratified else None
    stat, p = survdiff(d.time, d.event, d.high.astype(int), strata=strata)
    terms = [logrank_manual(g) for _, g in d.groupby('IDH_hotspot')] if stratified else [logrank_manual(d)]
    u, v = np.sum(terms, axis=0)
    np.testing.assert_allclose([stat, p], [u*u/v, chi2.sf(u*u/v, 1)], rtol=1e-9, atol=1e-12)
    return stat, p


def main(root, out):
    out.mkdir(parents=True, exist_ok=True)
    d, cutoff = load_cohort(root)
    populations = [('All TCGA-LGG', d), ('IDH-mutant', d[d.IDH_hotspot == 1]), ('IDH-wildtype', d[d.IDH_hotspot == 0])]
    groups, tests, risks, curves = [], [], [], []
    fig = plt.figure(figsize=(13.8, 5.25), layout='constrained')
    gs = fig.add_gridspec(2, 3, height_ratios=[4, 1])
    years = np.arange(6)
    ticks = years * 365
    colors = {False: '#B35B39', True: '#236B91'}
    for i, (label, pop) in enumerate(populations):
        ax = fig.add_subplot(gs[0, i])
        risk_ax = fig.add_subplot(gs[1, i])
        stat, p = test(pop)
        tests.append(dict(population=label, n=len(pop), events=int(pop.event.sum()), logrank_chi2=stat, logrank_p=p))
        for high in [False, True]:
            g = pop[pop.high == high]
            name = 'High' if high else 'Low'
            km, lo, hi = estimate(g)
            def at(horizon):
                if horizon > g.time.max():
                    return [np.nan]*3
                j = np.searchsorted(km.surv_times, horizon, side='right')-1
                return [1., 1., 1.] if j < 0 else [km.surv_prob[j], lo[j], hi[j]]
            s3, l3, u3 = at(1095)
            known = g.IDH_hotspot.notna().sum()
            groups.append(dict(population=label, score_group=name, n=len(g), deaths=int(g.event.sum()), idh_known=int(known), idh_mutant=int(g.IDH_hotspot.eq(1).sum()), km_3year=s3, ci95_lower=l3, ci95_upper=u3, median_cutoff=cutoff))
            for y,t in zip(years,ticks):
                risks.append(dict(population=label,score_group=name,year=y,number_at_risk=int(g.time.ge(t).sum())))
            for t,s,l,u in zip(km.surv_times,km.surv_prob,lo,hi):
                curves.append(dict(population=label,score_group=name,time_days=t,survival=s,ci95_lower=l,ci95_upper=u))
            end = min(g.time.max(), ticks[-1])
            idx = km.surv_times <= end
            x = np.r_[0, km.surv_times[idx], end] / 365
            s_end, l_end, u_end = at(end)
            ax.step(x,np.r_[1,km.surv_prob[idx],s_end],where='post',color=colors[high],lw=2,label=f'{name} score (n={len(g)})')
            ax.fill_between(x,np.r_[1,lo[idx],l_end],np.r_[1,hi[idx],u_end],step='post',color=colors[high],alpha=.13)
            censor = g.loc[(g.event==0)&(g.time<=end),'time'].to_numpy()
            yy = np.array([at(t)[0] for t in censor])
            ax.plot(censor/365,yy,'|',color=colors[high],markersize=3.5,alpha=.65)
            y_pos = .65 if not high else .18
            risk_ax.text(-.27,y_pos,name,color=colors[high],ha='right',va='center',fontsize=9)
            for yr,tt in zip(years,ticks):
                risk_ax.text(yr,y_pos,str(int(g.time.ge(tt).sum())),ha='center',va='center',fontsize=9)
        ax.set(xlim=(0,5),ylim=(0,1.03),xticks=years,yticks=np.linspace(0,1,6),xlabel='Years since baseline',title=f'{label} (n={len(pop)})')
        if i==0: ax.set_ylabel('Overall survival probability')
        ax.grid(axis='y',alpha=.2)
        ax.spines[['top','right']].set_visible(False)
        ax.legend(loc='lower left',fontsize=8,frameon=False)
        ax.text(.98,.98,f'Log-rank p = {p:.3g}',transform=ax.transAxes,ha='right',va='top',fontsize=9)
        risk_ax.set(xlim=(0,5),ylim=(0,1))
        risk_ax.axis('off')
        risk_ax.set_title('Number at risk',loc='left',fontsize=9)
    matched = d[d.IDH_hotspot.notna()]
    stat,p = test(matched, stratified=True)
    tests.append(dict(population='IDH-matched, stratified log-rank',n=len(matched),events=int(matched.event.sum()),logrank_chi2=stat,logrank_p=p))
    fig.suptitle('Exploratory survival by 14-gene expression score',fontsize=15,fontweight='bold')
    fig.savefig(out/'kaplan_meier_signature.png',dpi=200,bbox_inches='tight')
    plt.close(fig)
    pd.DataFrame(groups).to_csv(out/'km_group_summary.csv',index=False)
    pd.DataFrame(tests).to_csv(out/'km_logrank.csv',index=False)
    pd.DataFrame(risks).to_csv(out/'km_number_at_risk.csv',index=False)
    pd.DataFrame(curves).to_csv(out/'km_curve_estimates.csv',index=False)
    print(pd.DataFrame(groups).to_string(index=False))
    print(pd.DataFrame(tests).to_string(index=False))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path(__file__).resolve().parents[1])
    parser.add_argument('--out',type=Path,required=True)
    args = parser.parse_args()
    main(args.root,args.out)
