"""Exact six-gene null; no external data or GPU required."""
from itertools import permutations
import pandas as pd
import pytest
from omnisyn.core.dag_chain import ChainConfig, run_dag_chaining


def run(orders, n, cutoff=1, hybrid=False, seed=42):
    def bed(p):
        return pd.DataFrame([(f'{p}{j}', i*100+1, i*100+80, f'{p}{j}_{i}', i, '+')
                             for j in range(len(orders)) for i in range(6)],
                            columns=['chr','start','end','gene_id','gene_idx_on_chr','strand'])
    hits = pd.DataFrame([(f'A{j}_{i}', f'B{j}_{y}', 100, 1e-30,
                          '3di' if hybrid and j else 'seq')
                         for j, o in enumerate(orders) for i,y in enumerate(o)],
                        columns=['qseqid','sseqid','bitscore','evalue','source'])
    return run_dag_chaining(bed('A'), bed('B'), hits, config=ChainConfig(
        min_anchors=6, collapse_tandem=False, n_permutations=n, fdr_threshold=cutoff, seed=seed))


def test_exact_null_and_disabled():
    res = run(list(permutations(range(6))), 0)
    assert len(res.blocks) == 2
    assert set(res.blocks.orientation) == {'+', '-'}
    assert res.blocks[['p_value','e_value','fdr']].isna().all().all()
    assert res.summary['n_significant_blocks'] is None


@pytest.mark.parametrize('hybrid', [False, True])
def test_unselected_pairs_contribute(hybrid):
    orders = [range(6)] + [[0,2,1,4,3,5]]*19
    res = run(orders, 10000, hybrid=hybrid)
    assert res.summary['n_eligible_pairs'] == 20
    assert res.blocks.fdr.iloc[0] == pytest.approx(20*2/720, abs=.015)
    assert run(orders, 10000, .01, hybrid).blocks.empty
    assert len(run(orders[:1], 10000, .01).blocks) == 1
