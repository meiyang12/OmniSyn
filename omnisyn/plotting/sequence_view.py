"""Select directly linked sequences, without altering the registered pair tables."""
from dataclasses import dataclass
import pandas as pd


@dataclass
class PairSlice:
    bed_a: pd.DataFrame
    bed_b: pd.DataFrame
    blocks: pd.DataFrame
    anchors: pd.DataFrame

    def center(self):
        largest = self.blocks.sort_values("n_anchors", ascending=False, kind="stable").iloc[0].block_id
        region = self.anchors[self.anchors.block_id==largest]
        return str(region.iloc[len(region)//2].gene_a)


def selected_pair(ds, blocks, selected=(None,None), min_anchors=1):
    take=blocks.n_anchors>=min_anchors
    for col, ids in zip(("chr_a","chr_b"),selected):
        if ids is not None:
            take &= blocks[col].astype(str).isin(ids)
    visible=blocks.loc[take]
    anchors=ds.anchors.loc[ds.anchors.block_id.isin(visible.block_id)]
    if visible.empty or anchors.empty:
        raise ValueError("No links. Reset the selection, minimum anchors or quota. / 没有对应关系，请重选序列或重置锚点阈值、配额。")
    def subset(bed,col):
        ids=set(visible[col].astype(str))
        result=bed.loc[bed.chr.astype(str).isin(ids)]
        if result.chr.nunique()!=len(ids):
            raise ValueError("Unknown sequence in result / 结果中有序列不在基因坐标表内")
        return result
    return PairSlice(subset(ds.bed_a,"chr_a"),subset(ds.bed_b,"chr_b"),visible,anchors)


def ordered_map(pair, layout, species):
    rows=[]
    for side,track,label in zip("ab",(layout.track_a,layout.track_b),species):
        col="chr_"+side
        nb=pair.blocks[col].astype(str).value_counts()
        na=pair.anchors[col].astype(str).value_counts()
        for i,c in enumerate(track.chrom_order,1):
            rows.append((side.upper(),label,i,c,"-" if track.chrom_flipped[c] else "+",
                         track.chrom_lengths[c],int(nb.get(c,0)),int(na.get(c,0))))
    return pd.DataFrame(rows,columns=["track","species","plot_index","sequence_id","display_strand",
                                      "last_gene_end_bp","blocks","anchors"])


def compact_ticks(track, gap=.055):
    """Label representative track indices without shifting data or losing accessions."""
    centers=[(track.chrom_offsets[c]+track.chrom_lengths[c]/2)/track.total_span for c in track.chrom_order]
    if not centers:
        return []
    indices=[0]
    for i,x in enumerate(centers[1:-1],1):
        if x-centers[indices[-1]]>=gap and centers[-1]-x>=gap:
            indices.append(i)
    if len(centers)>1 and centers[-1]-centers[0]>=gap:
        indices.append(len(centers)-1)
    return [(centers[i], i+1) for i in indices]

