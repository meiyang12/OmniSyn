"""Read a single project without borrowing state from the previous one."""
import json
from pathlib import Path
import pandas as pd
from omnisyn.project import digest
from omnisyn.io.gff_prep import load_bed
from .demo_data import StudioDataset


def read_project(root):
    root=Path(root).resolve()
    log=root/'project.json'
    meta=json.loads(log.read_text(encoding='utf8')) if log.exists() else {}
    if log.exists() and (meta.get('status')!='complete' or not meta.get('files')):
        raise ValueError('Incomplete run / 项目未完成')
    files=meta.get('files',{})
    def path(rel):
        p=(root/str(rel).replace('\\','/')).resolve()
        if not p.is_relative_to(root):
            raise ValueError('Outside project / 路径越界')
        if meta and p.is_file() and digest(p)!=files.get(p.relative_to(root).as_posix()):
            raise ValueError('File not registered or changed / 未登记或文件已变更: '+str(rel))
        return p
    def table(rel):
        return pd.read_csv(path(rel),sep='\t',keep_default_na=False,na_values=[''],
                           dtype={k:str for k in ['gene_a','gene_b','gene_id','chr_a','chr_b','block_id']})
    ds=StudioDataset(species_a='A',species_b='B',source_label=root.name)
    ds.evidence=[]
    if (root/'multi_index.json').is_file():
        idx=json.loads(path('multi_index.json').read_text(encoding='utf8'))
        from omnisyn.comparisons import indexed_pairs
        ds.pair_indices=indexed_pairs(idx)
        ds.pair_origins=[p.get("origin","") for p in idx["pairs"]]
        ds.multi_species=idx['species']
        ds.evidence=[table(p["evidence"]) if meta and p.get("evidence") else None for p in idx["pairs"]]
        ds.multi_beds=[load_bed(path(p)) for p in idx['beds']]
        ds.multi_blocks=[table(p['blocks']) for p in idx['pairs']]
        ds.multi_micro_anchors=[table(p['anchors']) for p in idx['pairs']]
        for i in range(len(ds.pair_indices)):
            a,b=ds.pair_labels(i)
            blocks,anchors=ds.multi_blocks[i],ds.multi_micro_anchors[i]
            if (not {"block_id","n_anchors","chr_a","chr_b"}<=set(blocks)
                    or not {"block_id","gene_a","gene_b","chr_a","chr_b"}<=set(anchors)
                    or not anchors.block_id.isin(blocks.block_id).all()):
                raise ValueError(f"Invalid pair tables / 物种对结果表不一致: {a} → {b}")
        ds.multi_micro_beds=ds.multi_beds
        ds.multi_micro_species=ds.multi_species
    else:
        ds.bed_a=load_bed(path('01_prep_a/genes.bed'))
        both=(root/'01_prep_b').exists()
        ds.bed_b=load_bed(path('01_prep_b/genes.bed')) if both else ds.bed_a
        for tag in ('a','b'):
            p=path('01_prep_'+tag+'/prep_summary.json')
            if p.exists():
                info=json.loads(p.read_text(encoding='utf8'))
                setattr(ds,'species_'+tag,info.get('species') or tag.upper())
        ds.blocks=table('03_chain/synteny_blocks.tsv')
        ds.anchors=table('03_chain/synteny_anchors.tsv')
        if not {'gene_a','gene_b','block_id'}<=set(ds.anchors) or not {'block_id','n_anchors'}<=set(ds.blocks):
            raise ValueError('Invalid result columns / 结果列缺失')
        if not ds.anchors.block_id.isin(ds.blocks.block_id).all():
            raise ValueError('Inconsistent block IDs / 区块编号不一致')
        if not both:
            ds.species_b=ds.species_a
            ds.circos_bed,ds.circos_blocks=ds.bed_a,ds.blocks
        if meta:
            if '03_chain/anchor_evidence.tsv' in files:
                ds.evidence=[table('03_chain/anchor_evidence.tsv')]
            for rel,attr in [('04_dup/dup_genes.tsv','dup_genes'),('05_ks/wgd_peaks.tsv','wgd_peaks'),
                             ('05_ks/synteny_blocks_ks.tsv','wgd_blocks')]:
                if rel in files:
                    try:
                        setattr(ds,attr,table(rel))
                    except pd.errors.EmptyDataError:
                        pass
            if ds.wgd_blocks is not None:
                ds.blocks=ds.wgd_blocks
            if '05_ks/kaks_pairs.tsv' in files:
                ks=table('05_ks/kaks_pairs.tsv')
                if {'block_id','gene_a','gene_b','source'}<=set(ks):
                    ds.anchors=ks
        ds.multi_micro_beds=[ds.bed_a,ds.bed_b]
        ds.multi_micro_species=[ds.species_a,ds.species_b]
        ds.multi_micro_anchors=[ds.anchors]
    for t in ([ds.anchors] if ds.anchors is not None else ds.multi_micro_anchors):
        if "source" in t:
            t["review_hint"]=t.source.map({"3di":"3Di candidate / 待核验","seq":"Sequence / 序列"}).fillna("Check / 核对")
    return ds,meta


def pair_view(project, index):
    """Use the indexed in-memory tables, never a reconstructed or reversed comparison."""
    if index < 0 or index >= len(project.multi_blocks):
        raise IndexError("Not a computed comparison")
    i,j=project.pair_order()[index]
    a,b=project.pair_labels(index)
    view = StudioDataset(species_a=a, species_b=b, source_label=project.source_label,
                         bed_a=project.multi_beds[i], bed_b=project.multi_beds[j],
                         blocks=project.multi_blocks[index], anchors=project.multi_micro_anchors[index],
                         adjacent_index=index)
    if index < len(project.evidence) and project.evidence[index] is not None:
        view.evidence=[project.evidence[index]]
    return view


adjacent_view = pair_view  # v1.0.6 API: adjacent comparisons always come first.


def ks_values(ds):
    """Mirror the native dotplot: per-anchor YN00, then block medians, else source."""
    import numpy as np
    for frame, key in [(ds.anchors,"ks_yn00"),(ds.blocks,"median_ks")]:
        if frame is not None and key in frame:
            values=frame[key].to_numpy(dtype=float)
            n=int((np.isfinite(values) & (values>=0)).sum())
            if n:
                return key,n
    return None,0


def available(ds):
    if ds.adjacent_index is not None:
        return {"macro","micro","dotplot"} if len(ds.anchors) and len(ds.blocks) else set()
    keys=set()
    if ds.multi_blocks and all(not t.empty for t in ds.multi_blocks[:len(ds.multi_species)-1]):
        keys.add('multi-macro')
    if ds.multi_micro_anchors and all(not t.empty for t in ds.multi_micro_anchors[:len(ds.multi_micro_species)-1]):
        keys.add('multi-micro')
    if ds.blocks is not None and not ds.blocks.empty:
        keys.update(['macro','micro','dotplot','depth','fractionation'])
        if ds.circos_blocks is not None:
            keys.add('circos')
    if ds.dup_genes is not None or ds.wgd_blocks is not None:
        keys.add('dup-ks')
    if ds.seq_blocks is not None and ds.hybrid_blocks is not None:
        keys.add('gain')
    return keys
