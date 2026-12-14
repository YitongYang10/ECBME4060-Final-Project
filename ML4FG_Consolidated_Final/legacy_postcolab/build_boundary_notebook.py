"""Build small self-contained 66-case Brier boundary recheck notebook (no patient identifiers)."""
import argparse,sys,json,zlib,base64
from pathlib import Path
import pandas as pd,numpy as np,nbformat as nb
p=argparse.ArgumentParser();p.add_argument('--bundle',type=Path,required=True);a=p.parse_args();sys.path.insert(0,str(a.bundle.resolve()));import extension as ex
O=Path(__file__).resolve().parent/'results';D,C=ex.load();W=D[D.who.isin(ex.WHO)].copy();I=D[D.IDH_hotspot.notna()].copy();U=W[W.purity.notna()].copy();runs={'WHO_matched':W,'IDH_matched':I,'WHO_purity_matched':U};q=pd.read_csv(O/'metric_reconciliation.csv').query("reconciliation_status=='library_unsupported'");pr=pd.read_csv(a.bundle/'results/outer_predictions.csv');ps=pd.read_csv(a.bundle/'results/calibration_oof_survival.csv');cases=[]
for r in q.itertuples(index=False):
 run,rep,fold,m=r.run,int(r.repeat),int(r.fold),r.model;tau=float(r.metric.split()[1].rstrip('d'));d=runs[run];p=pr[(pr.run==run)&(pr['repeat']==rep)&(pr.fold==fold)&(pr.model==m)];tr=d[~d.patient.isin(p.patient)];te=d[d.patient.isin(p.patient)];s=ps[(ps.run==run)&(ps['repeat']==rep)&(ps.fold==fold)&(ps.model==m)&(ps.tau==tau)].set_index('patient').survival.reindex(te.patient);assert np.isfinite(s).all();assert tr.time.max()>tau+1 and te.time.max()>tau+1
 cases.append(dict(run=run,repeat=rep,fold=fold,model=m,tau=tau,train_t=tr.time.tolist(),train_e=tr.event.astype(int).tolist(),test_t=te.time.tolist(),test_e=te.event.astype(int).tolist(),survival=s.tolist(),expected=float(r.corrected)))
assert len(cases)==66
payload=base64.b64encode(zlib.compress(json.dumps(cases,separators=(',',':')).encode(),9)).decode()
cells=[nb.v4.new_markdown_cell('# ML4FG — 66 remaining Brier checks\nRun all cells. This self-contained audit contains only anonymous fold-level time/event arrays and saved predicted probabilities (no patient identifiers). Both train and test are administratively censored at one day beyond the prediction horizon, preserving all information needed to calculate the horizon-specific Brier score while meeting the library support condition. No models are refit. Download the generated ZIP and return it.'),nb.v4.new_code_cell('import importlib.util\nif importlib.util.find_spec("sksurv") is None:\n    %pip install -q scikit-survival'),nb.v4.new_code_cell('''import json, zlib, base64, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import sksurv
from sksurv.util import Surv
from sksurv.metrics import brier_score
payload = '''+repr(payload)+'''
cases=json.loads(zlib.decompress(base64.b64decode(payload)))
assert len(cases)==66
rows=[]
def capped(t,e,cap):
    t=np.asarray(t,float);e=np.asarray(e,bool)
    return Surv.from_arrays(e & (t<=cap), np.minimum(t,cap))
for c in cases:
    tau=c['tau'];cap=tau+1.
    row={k:c[k] for k in ['run','repeat','fold','model','tau','expected']}
    try:
        tr=capped(c['train_t'],c['train_e'],cap)
        te=capped(c['test_t'],c['test_e'],cap)
        value=float(brier_score(tr,te,np.asarray(c['survival'])[:,None],[tau])[1][0])
        row.update(library=value,delta=value-c['expected'],status='agree' if abs(value-c['expected'])<=1e-7 else 'different')
    except Exception as e:
        row.update(status='error',detail=type(e).__name__+': '+str(e))
    rows.append(row)
result=pd.DataFrame(rows)
print(result.status.value_counts(dropna=False)); print('Maximum difference:',result.get('delta',pd.Series(dtype=float)).abs().max())
result.to_csv('Brier_boundary_recheck.csv',index=False)
Path('environment.json').write_text(json.dumps({'python':sys.version,'scikit-survival':sksurv.__version__},indent=2))
with zipfile.ZipFile('ML4FG_Brier_Boundary_Results.zip','w',zipfile.ZIP_DEFLATED) as z:
    z.write('Brier_boundary_recheck.csv');z.write('environment.json')
from google.colab import files
files.download('ML4FG_Brier_Boundary_Results.zip')''')]
n=nb.v4.new_notebook(cells=cells,metadata={'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'}});nb.validate(n);dest=Path('/mnt/data/ML4FG_Brier_Boundary_Recheck.ipynb');nb.write(n,dest);print(dest,dest.stat().st_size)
