"""Export the existing fixed-model calibration plot data; no model fitting."""
from pathlib import Path
import argparse, json
import numpy as np
import pandas as pd

COHORTS=('UKB_Scotland_Wales','ELSA_2008','HRS_2016','DFTJ_2013','CHNS_2009','CHARLS_2011')
MODELS=('DeepT2D','QDiabetes','QDiabetesC','ARIC','FOS','CDRS','NCDRS','TOPICS6')
def km_risk(t,e,t0):
    s=1.0
    for u in np.unique(t[(e==1)&(t<=t0)]):
        s*=1-np.sum((t==u)&(e==1))/np.sum(t>=u)
    return 1-s
def main():
    p=argparse.ArgumentParser();p.add_argument('--results',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    if a.output.exists():raise FileExistsError(a.output)
    rows=[]
    for c in COHORTS:
        frame=pd.read_csv(a.results/'41_revision'/c/'predictions.csv')
        for m in MODELS:
            d=frame[(frame.Method==m)&(frame.Strategy==('UK' if m=='DeepT2D' else 'published'))]
            if len(d)==0:raise ValueError((c,m))
            risk,t,e=d.risk.values,d.time.values,d.event.values
            group=pd.qcut(pd.Series(risk).rank(method='first'),10,labels=False).values
            for k in range(10):
                rows.append(dict(Cohort=c,Method=m,Decile=k+1,N=int((group==k).sum()),Predicted_percent=risk[group==k].mean()*100,Observed_percent=km_risk(t[group==k],e[group==k],4.0 if c=='HRS_2016' else 5.0)*100))
    pd.DataFrame(rows).to_csv(a.output,index=False,float_format='%.17g')
    print(json.dumps({'aggregate_rows':len(rows),'participant_records_exported':0}))
if __name__=='__main__':main()
