"""Reference-based grade calibration; no implicit negatives or orthology inference."""
import json
from pathlib import Path
import pandas as pd
import numpy as np


def calibrate(args):
    keys=['gene_a','gene_b']
    def read(path,cols):
        d=pd.read_csv(path,sep='\t',dtype=str,keep_default_na=False)[keys+cols]
        if d.duplicated(keys).any() or d.apply(lambda x:x.str.strip().eq('')).any().any():
            raise ValueError('Duplicate pairs or blank fields')
        return d
    e=read(args.evidence,['evidence_grade'])
    y=read(args.labels,['label','family','split'])
    if set(y.split)!={'train','test'} or not set(y.label)<={'0','1'}:
        raise ValueError('Require train/test and binary labels')
    for key in keys+['family']:
        if y.groupby(key).split.nunique().max()>1:
            raise ValueError('Reference leakage: '+key)
    d=e.merge(y,on=keys,validate='1:1')
    if set(d.split)!={'train','test'}:
        raise ValueError('No labelled overlap for one or both splits')
    d.label=d.label.astype(int)
    train=d[d.split=='train']
    test=d[d.split=='test'].copy()
    stats=train.groupby('evidence_grade').label.agg(['sum','size'])
    stats['estimate']=(stats['sum']+1)/(stats['size']+2)
    test['estimate']=test.evidence_grade.map(stats.estimate)
    covered=test.dropna(subset=['estimate'])
    if covered.empty:
        raise ValueError('No test grade represented in training data')
    stats=stats.join(test.groupby('evidence_grade').label.agg(['mean','count']),how='outer')
    rng=np.random.default_rng(42)
    for grade,g in train.groupby('evidence_grade'):
        a=g.groupby('family').label.agg(['sum','size']).to_numpy()
        if len(a)>1:
            ratios=[]
            for _ in range(1000):
                n,m=a[rng.integers(len(a),size=len(a))].sum(axis=0)
                ratios.append((n+1)/(m+2))
            stats.loc[grade,['lo','hi']]=np.quantile(ratios,[.025,.975])
    prior=(train.label.sum()+1)/(len(train)+2)
    report=dict(n=len(e),matched=len(d),tested=len(covered),unscored=len(test)-len(covered),
                brier=float(((covered.estimate-covered.label)**2).mean()),
                baseline=float(((prior-covered.label)**2).mean()),
                scope='Only for supplied label definition and population; no automatic orthology claim')
    dest=Path(args.outdir)
    dest.mkdir(parents=True,exist_ok=False)
    stats.to_csv(dest/'grades.tsv',sep='\t')
    test.to_csv(dest/'heldout.tsv',sep='\t',index=False)
    (dest/'scores.json').write_text(json.dumps(report,indent=2),encoding='utf8')
    print(report)
    return 0
