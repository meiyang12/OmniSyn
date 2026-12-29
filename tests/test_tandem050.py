import pandas as pd
import pytest,json
from omnisyn.analysis.learn_tandem import describe,fit,read_profile,predict
from omnisyn.cli import main

def test_different_peaks_and_ambiguity():
    assert describe({'x':50},{'x':40},1)==(1,1,0)
    assert describe({'x':50,'y':20},{'x':20,'y':30},2)==(2,1,1.5)
    assert describe({'x':5,'y':5},{'x':2,'y':3},2)[2]<=1

def test_fit_and_load(tmp_path):
    d=pd.DataFrame([['a',1,.4,0,1],['b',1,1,1.04,0],['c',3,1,0,1]],
                   columns='family distance overlap prominence label'.split())
    rule=fit(d)
    assert predict(d,rule).tolist()==[True,False,True]
    assert fit(d.iloc[::-1])==rule
    m=tmp_path/'profile.json'
    t=tmp_path/'train.tsv'
    d.to_csv(t,sep='\t',index=False)
    args=['learn-tandem','--training',str(t),'--model',str(m)]
    assert main(args)==0 and read_profile(m)[1]=='3'
    with pytest.raises(FileExistsError):main(args)
    m.write_text(json.dumps({'version':1,'gap':0,'overlap':.5,'peak':1.1}))
    with pytest.raises(ValueError):read_profile(m)
    d['split']=['train','test','train']
    d.to_csv(t,sep='\t',index=False)
    with pytest.raises(ValueError,match='training'): main(args)
    with pytest.raises(ValueError):fit(d.assign(overlap=float('nan')))
