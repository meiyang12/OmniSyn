import pandas as pd
import pytest
from omnisyn.cli import main
from omnisyn.core.tandem import collapse_tandem_arrays
from omnisyn.core.dag_chain import ChainConfig,run_dag_chaining


def bed(prefix,n):
    return pd.DataFrame([[prefix,i*50,i*50+40,prefix+str(i),i,'+'] for i in range(n)],
                        columns='chr start end gene_id gene_idx_on_chr strand'.split())


def test_bridge():
    b=bed('a',3)
    hits=pd.DataFrame([('a'+str(i),p) for i,s in enumerate(['xy','xyz','yz']) for p in s],
                      columns=['qseqid','sseqid'])
    assert collapse_tandem_arrays(b,hits).n_collapsed_genes==1
    for t in (hits,hits.iloc[::-1]):
        audit=[]
        r=collapse_tandem_arrays(b,t,adaptive=True,audit=audit)
        assert r.rep_to_members=={'a0':['a0','a1'],'a2':['a2']}
        assert audit[-1][-1]=='bridge_veto'


def test_peaks():
    hits=pd.DataFrame([('a0','x',100),('a1','x',80),('a0','y',80),('a1','y',100)],
                      columns=['qseqid','sseqid','bitscore'])
    assert collapse_tandem_arrays(bed('a',2),hits,adaptive=True).n_collapsed_genes==2
    hits.bitscore=100
    assert collapse_tandem_arrays(bed('a',2),hits,adaptive=True).n_collapsed_genes==1


def test_stream():
    a,b=bed('a',40),bed('b',40)
    h=pd.DataFrame(dict(qseqid=a.gene_id,sseqid=b.gene_id))
    def run(auto,n,threads):
        return run_dag_chaining(a,b,h,config=ChainConfig(auto_permutations=auto,
                                n_permutations=n,threads=threads))
    auto=run(True,1500,2)
    assert len(auto.summary['permutation_history'])>=2
    fixed=run(False,auto.summary['permutations_used'],1)
    pd.testing.assert_frame_equal(auto.blocks,fixed.blocks)
    with pytest.raises(ValueError):
        run(True,0,1)


def test_external(tmp_path):
    e=tmp_path/'e'
    y=tmp_path/'y'
    out=tmp_path/'scores'
    e.write_text('gene_a\tgene_b\tevidence_grade\na\tb\tHigh\nc\td\tHigh\ne\tf\tHigh\n')
    y.write_text('gene_a\tgene_b\tfamily\tsplit\tlabel\na\tb\tx\ttrain\t1\nc\td\ty\ttrain\t0\ne\tf\tx\ttest\t1\n')
    args=['calibrate','--labels',str(y),'--evidence',str(e),'--outdir',str(out)]
    with pytest.raises(ValueError,match='leakage'):
        main(args)
    y.write_text(y.read_text().replace('x\ttest','z\ttest'))
    assert main(args)==0
    assert pd.read_csv(out/'heldout.tsv',sep='\t').estimate.tolist()==[.5]


def test_competition(tmp_path):
    a,b=bed('a',2),bed('b',2)
    h=pd.DataFrame([('a0','b0',100),('a1','b1',100),('a0','b1',70),('a1','b0',60)],
                   columns=['qseqid','sseqid','bitscore'])
    cfg=ChainConfig(adaptive_tandem=True,tandem_competition=True,n_permutations=0)
    r=run_dag_chaining(a,b,h,config=cfg,outdir=tmp_path)
    assert r.summary['locally_dominated']==2
    audit=pd.read_csv(tmp_path/'tandem_competition.tsv',sep='\t')
    assert set(zip(audit.gene_a,audit.gene_b))=={('a0','b1'),('a1','b0')}
    h.loc[1,'bitscore']=70
    assert run_dag_chaining(a,b,h,config=cfg).summary['locally_dominated']==0
