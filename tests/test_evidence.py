import pandas as pd
import pytest
from omnisyn.analysis.evidence import grade
from omnisyn.backends.seq_align import load_m8_hits

def hit(*pairs):
    return pd.DataFrame([(a,b,s,1e-15) for a,b,s in pairs],
                        columns=['qseqid','sseqid','bitscore','evalue'])

def anchors():
    return pd.DataFrame([['block','A','B','3di']],columns=['block_id','gene_a','gene_b','source'])

def label(f=None,r=None,structure=True):
    h=hit(('A','B',60)) if structure else None
    return grade(anchors(),f,h,r).iloc[0].evidence_grade

def test_explainable():
    f=hit(('A','B',90))
    r=hit(('B','A',90))
    assert label()=='Candidate'
    assert label(f)=='Supported'
    assert label(f,r)=='High'
    assert label(f,r,False)=='Supported'
    assert label(hit(('A','B',90),('A','C',90)),r)=='Supported'
    assert label(hit(('A','B',90),('A','C',100)),hit(('B','A',50),('B','Z',150)))=='Conflicting'

def test_unscored_and_no_anchors(tmp_path):
    path=tmp_path/'m8'
    path.write_text('A\tB\n')
    assert label(load_m8_hits(path),hit(('B','A',100)))=='Candidate'
    assert grade(anchors().iloc[:0]).empty

def test_diagnostics(tmp_path):
    path=tmp_path/'checks.tsv'
    diag=pd.DataFrame([['A','B','blast',1,1e-30,155,'X;Y'],['B','A','blast',1,1e-25,167,'Y']],
                      columns=['query','target','method','rank','evalue','alignment_length','query_pfam'])
    def result():
        diag.to_csv(path,sep='\t',index=False)
        return grade(anchors(),struct=hit(('A','B',80)),checks=path).iloc[0]
    assert result().shared_pfam=='Y' and result().evidence_grade=='High'
    diag['rank']=[3,1]
    assert result().evidence_grade=='Supported'
    diag['rank']=[3,12]
    assert result().evidence_grade=='Conflicting'
    diag['alignment_length']=[22,30]
    assert result().evidence_grade=='Candidate'
    diag['target']='Z'
    with pytest.raises(ValueError):
        result()



def test_scope_states(tmp_path):
    from types import SimpleNamespace
    from omnisyn.analysis.evidence import report
    cfg=SimpleNamespace(evalue=1e-5,evalue_3di=1e-3)
    for subset,label in [(None,'unknown_scope'),(({'A'},{'B'}),'no_qualifying_hit'),((set(),{'B'}),'excluded_by_selection')]:
        report(tmp_path,anchors(),None,hit(),cfg,selected=subset)
        assert pd.read_table(tmp_path/'anchor_evidence.tsv').structure_state[0]==label

def test_provenance_in_project(tmp_path):
    import runpy
    from pathlib import Path
    from omnisyn.cli import main
    from omnisyn.gui.projects import read_project
    p=tmp_path/'data'
    runpy.run_path(str(Path(__file__).parents[1]/'examples/replay.py'))['example'](p)
    out=p/'job'
    args=['run','--threads','2','--mode','hybrid','--outdir',str(out),
          '--hits',str(p/'pair.m8'),'--hits-3di',str(p/'pair.m8')]
    for x in 'AB':
        args.extend(['--gff-'+x.lower(),str(p/(x+'.gff3')),'--pep-'+x.lower(),str(p/(x+'.pep.fa'))])
    with pytest.raises(ValueError):
        main(args+['--verify-reverse','--reverse-hits',str(p/'pair.m8')])
    assert main(args)==0
    evidence=read_project(out)[0].evidence[0]
    assert len(evidence)==20 and set(evidence.evidence_grade)=={'Supported'}
    assert set(evidence.structure_state)=={'hit'}
