import pandas as pd
from omnisyn.plotting import plot_dual_mode_gain, plot_dup_ks_panel
from omnisyn.analysis import compute_fractionation_bias

def test_missing_gene_counts_and_loss(tmp_path):
    a = pd.DataFrame(dict(block_id=['a'], n_anchors=[10]))
    b = pd.DataFrame(dict(block_id=['b'], n_anchors=[8]))
    plot_dual_mode_gain(a,b,tmp_path/'gain',formats=['svg'])
    svg = (tmp_path/'gain.svg').read_text(encoding='utf8')
    assert 'Unique genes' not in svg and 'FDR' not in svg
    assert '-20.0%' in svg and 'source unavailable' in svg

def test_fitted_population_and_age(tmp_path):
    plot_dup_ks_panel(tmp_path/'dup',
        blocks_ks=pd.DataFrame(dict(median_ks=[0,.8,.9],wgd_component=[-1,1,1])),
        wgd_peaks=pd.DataFrame(dict(component_id=[1],peak_ks=[.85],std_ks=[.1],weight=[1],estimated_age_mya=[25])),
        dup_genes=pd.DataFrame(dict(dup_class=['Singleton'],is_outgroup_ancestral=[False])),formats=['svg'])
    svg = (tmp_path/'dup.svg').read_text(encoding='utf8')
    assert '2/3 blocks shown' in svg and 'MYA' not in svg and 'No outgroup support' in svg

def test_retention_uses_only_displayed_blocks():
    bed = pd.DataFrame(dict(chr=['A','A'],gene_id=['x','y'],gene_idx_on_chr=[0,1]))
    a = pd.DataFrame(dict(chr_a=['A','A'],chr_b=['B','B'],gene_a=['x','y'],block_id=['u','v']))
    result = compute_fractionation_bias(bed,pd.DataFrame(dict(block_id=['u'])),a)
    assert result.windows.ret_B.tolist() == [50]

