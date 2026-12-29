"""Estimate a transparent local merge rule from labelled neighbour pairs."""
import itertools,json
from pathlib import Path
import numpy as np
import pandas as pd

DEFAULT=(2,2/3,1.1)

def describe(x,y,distance):
    """Single-channel partner profiles: smallest strict prominence at distinct peaks."""
    def peak(z):
        top=sorted(z,key=lambda k:(-z[k],k))
        return top[0],z[top[0]]/z[top[1]] if len(top)>1 else 1e30
    a,p=peak(x)
    b,q=peak(y)
    return distance,len(x.keys()&y.keys())/len(x.keys()|y.keys()),min(p,q) if a!=b else 0.

def predict(t,params):
    gap,j,r=params
    return ((t.distance<=gap)&(t.overlap>=j)&(t.prominence<=r)).to_numpy()

def score(t,p):
    # Each family casts one vote per represented class.
    hits=[]
    for v in [0,1]:
        mask=t.label==v
        if not mask.any():raise ValueError('Both labelled classes required')
        hits.append(float(pd.Series((p[mask]==v).astype(float)).groupby(t.loc[mask,'family'].to_numpy()).mean().mean()))
    return sum(hits)/2

def fit(t):
    if t.empty or t.family.nunique()<2 or set(t.label)!={0,1}:
        raise ValueError('Need independent families and binary merge labels')
    cols=['distance','overlap','prominence']
    if (t.family.isna().any() or not np.isfinite(t[cols]).all().all() or
        not t.overlap.between(0,1).all() or (t.prominence<0).any() or
        (t.distance<1).any() or (t.distance%1!=0).any()):
        raise ValueError('Invalid neighbour features')
    grid=itertools.product([2,1,3],[2/3,.25,.5,.8,1.],[1.1,1.,1.03,1.2,1.5])
    return max(grid,key=lambda v:score(t,predict(t,v)))

def train(args):
    t=pd.read_csv(args.training,sep='\t')
    if 'split' in t and set(t.split)!={'train'}:
        raise ValueError('Supply only training families')
    g,j,r=fit(t)
    cmd=f'--adaptive-tandem --tandem-max-gap {g} --tandem-overlap {j} --tandem-peak {r}'
    model=dict(version=1,gap=g,overlap=j,peak=r,rows=len(t),families=t.family.nunique(),
               training_balanced_accuracy=score(t,predict(t,(g,j,r))),cli=cmd)
    with Path(args.model).open('x',encoding='utf8') as w:json.dump(model,w,indent=2)
    print(cmd)
    return 0


def read_profile(path):
    model=json.loads(Path(path).read_text(encoding='utf8'))
    if (model.get('version')!=1 or type(model.get('gap')) is not int or
        not 1<=model['gap']<=3 or type(model.get('overlap')) not in (int,float) or
        not 0<model['overlap']<=1 or type(model.get('peak')) not in (int,float) or
        not 1<=model['peak']<=10):
        raise ValueError('Invalid tandem model / 无效串联参数')
    return ['--tandem-max-gap',str(model['gap']),'--tandem-overlap',str(model['overlap']),
            '--tandem-peak',str(model['peak'])]
