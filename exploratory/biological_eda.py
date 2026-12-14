"""Exploratory molecular-subtype analysis of the neuronal-interaction signature."""
from pathlib import Path
import argparse, json
import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu, chi2
from statsmodels.duration.survfunc import SurvfuncRight, survdiff
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def run(root, out):
    out.mkdir(parents=True, exist_ok=True)
    inputs = root/'legacy_week5'/'inputs'
    d = pd.read_csv(inputs/'LGG_model_data.csv')
    m = pd.read_csv(inputs/'tcga_molecular_matched_samples.csv')
    genes = json.loads((inputs/'signature_definition.json').read_text())['signature']
    d = d.merge(m[['sample','IDH_hotspot','who']],on='sample',how='left',validate='one_to_one')
    assert len(d)==510 and d.patient.is_unique and d.event.sum()==125
    z = (d[genes]-d[genes].mean())/d[genes].std(ddof=0)
    d['score'] = z.mean(axis=1)
    groups=['glioblastoma_IDHwt','astrocytoma_IDHmut','oligodendroglioma_IDHmut_1p19qcodel']
    names=['IDH-wildtype GBM','IDH-mutant astrocytoma','IDH-mutant oligodendroglioma']
    short=['IDHwt GBM','IDHmut astro','IDHmut oligo']
    colors=['#B35B39','#367A9C','#348777']
    w=d[d.who.isin(groups)].copy()
    assert len(w)==478 and w.event.sum()==113
    p_kw=kruskal(*(w.loc[w.who==g,'score'] for g in groups)).pvalue
    p_idh=mannwhitneyu(d.loc[d.IDH_hotspot==0,'score'],d.loc[d.IDH_hotspot==1,'score'],alternative='two-sided').pvalue
    stat,p=survdiff(w.time,w.event,w.who)
    p=chi2.sf(stat, len(groups)-1)
    rows=[]
    fig,axs=plt.subplots(1,2,figsize=(12,4.8),layout='constrained')
    bp=axs[0].boxplot([w.loc[w.who==g,'score'] for g in groups],patch_artist=True,showfliers=False,tick_labels=short)
    rng=np.random.default_rng(4060)
    for i,(g,n,c) in enumerate(zip(groups,names,colors)):
        a=w[w.who==g]
        bp['boxes'][i].set_facecolor(c)
        bp['boxes'][i].set_alpha(.35)
        axs[0].scatter(i+1+rng.uniform(-.14,.14,len(a)),a.score,s=7,alpha=.28,color=c)
        km=SurvfuncRight(a.time,a.event)
        t=np.unique(a.time[a.event==1])
        product=np.cumprod([1-((a.time==v)&(a.event==1)).sum()/(a.time>=v).sum() for v in t])
        np.testing.assert_allclose(km.surv_prob,product)
        end=min(a.time.max(),365*5)
        idx=km.surv_times<=end
        x=np.r_[0,km.surv_times[idx],end]/365
        y=np.r_[1,km.surv_prob[idx],km.surv_prob[idx][-1] if idx.any() else 1]
        axs[1].step(x,y,where='post',label=f'{short[i]} (n={len(a)})',color=c,lw=2)
        j=np.searchsorted(km.surv_times,1095,side='right')-1
        s3=km.surv_prob[j] if j>=0 else 1.
        rows.append(dict(subtype=n,n=len(a),deaths=int(a.event.sum()),median_score=a.score.median(),q1=a.score.quantile(.25),q3=a.score.quantile(.75),km_3year=s3,at_risk_3year=int(a.time.ge(1095).sum())))
    axs[0].set(title=f'A  Signature by molecular subtype\nKruskal–Wallis p = {p_kw:.2g}',ylabel='Mean standardized expression',xlabel='Retrospective WHO 2021 class')
    axs[0].axhline(0,color='#777777',lw=.7,ls=':')
    axs[1].set(title=f'B  Survival by molecular subtype\nLog-rank p = {p:.2g}',xlabel='Years since baseline',ylabel='Overall survival probability',xlim=(0,5),ylim=(0,1.03))
    axs[1].legend(loc='lower left',fontsize=9,frameon=False)
    for ax in axs: ax.spines[['top','right']].set_visible(False); ax.grid(axis='y',alpha=.18)
    fig.savefig(out/'subtype_context.png',dpi=230);plt.close(fig)
    pd.DataFrame(rows).to_csv(out/'subtype_summary.csv',index=False)
    pd.DataFrame([{'test':'WHO score Kruskal-Wallis','p':p_kw},{'test':'IDH score Mann-Whitney','p':p_idh},{'test':'WHO survival log-rank','p':p}]).to_csv(out/'subtype_tests.csv',index=False)
    # Gene-level exploratory distributions, with BH adjustment across the fixed panel.
    tests=[]
    for gene in genes:
        vals=[z.loc[w.index[w.who==g],gene] for g in groups]
        tests.append({'gene':gene,**{short[i]:v.mean() for i,v in enumerate(vals)},'p':kruskal(*vals).pvalue})
    gt=pd.DataFrame(tests);gt['q']=multipletests(gt.p,method='fdr_bh')[1];gt.to_csv(out/'gene_subtype_tests.csv',index=False)
    fig,ax=plt.subplots(figsize=(6.6,5.3),layout='constrained')
    matrix=gt[short].to_numpy();v=max(abs(matrix.min()),abs(matrix.max()));im=ax.imshow(matrix,cmap='RdBu_r',vmin=-v,vmax=v,aspect='auto');ax.set_xticks(range(3),short);ax.set_yticks(range(len(genes)),genes);ax.set_title('Mean standardized gene expression by WHO class');fig.colorbar(im,ax=ax,label='Mean z-score',shrink=.85);fig.savefig(out/'gene_subtype_heatmap.png',dpi=220);plt.close(fig)
    sc=pd.read_csv(inputs/'neftel_signature_detection_by_gene.csv'); mal=sc[sc.cell_assignment=='Malignant'].set_index('gene').loc[genes];fig,ax=plt.subplots(figsize=(8.4,4.4),layout='constrained');ax.bar(genes,mal.detection_fraction*100,color='#367A9C');ax.set(ylabel='Malignant cells with detected expression (%)',title='Neftel GBM single-cell atlas: 6,863 malignant cells',ylim=(0,85));ax.tick_params(axis='x',rotation=45);ax.spines[['top','right']].set_visible(False);fig.savefig(out/'malignant_detection.png',dpi=220);plt.close(fig)
    print(pd.DataFrame(rows).to_string(index=False));print('p values',p_kw,p_idh,p,'BH q<.05',int((gt.q<.05).sum()))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    a=parser.parse_args();run(a.root,a.out)
