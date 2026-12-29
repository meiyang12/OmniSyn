"""Inspectable support for a match, NOT a posterior probability or orthology call."""
from pathlib import Path
import json
import pandas as pd
from omnisyn.backends.seq_align import load_m8_hits


def _index(hits, cutoff, self_mode):
    if hits is None or hits.empty or hits.attrs.get('unscored'):
        return {}
    keep = (hits.evalue >= 0) & (hits.evalue <= cutoff) & (hits.bitscore > 0)
    if self_mode:
        keep &= hits.qseqid != hits.sseqid
    h = hits.loc[keep].sort_values(['bitscore','evalue'],ascending=[False,True])
    h = h.drop_duplicates(['qseqid','sseqid']).copy()
    ranks = h.groupby('qseqid').bitscore
    h['rank_min'] = ranks.rank(method='min',ascending=False)
    h['rank_max'] = ranks.rank(method='max',ascending=False)
    return {(r.qseqid,r.sseqid):(int(r.rank_min),int(r.rank_max),r.evalue)
            for r in h.itertuples(index=False)}


def _checks(path):
    if not path:
        return {}
    t = pd.read_csv(path,sep='\t',dtype=str,keep_default_na=False)
    wanted={'query','target','method','rank','evalue','alignment_length','query_pfam'}
    if not wanted.issubset(t) or t.duplicated(['query','target','method']).any():
        raise ValueError('Invalid diagnostic TSV / 外部证据列缺失或配对方法重复')
    for rank in t['rank']:
        if rank not in ('','NA','nan') and not (float(rank).is_integer() and float(rank)>=1):
            raise ValueError('Invalid rank / 证据排名必须为正整数')
    return {(r.query,r.target,r.method):r for r in t.itertuples(index=False)}


def grade(anchors,seq=None,struct=None,reverse=None,checks=None,seq_cut=1e-5,
          struct_cut=1e-3,self_mode=False):
    forward=_index(seq,seq_cut,self_mode)
    structural=_index(struct,struct_cut,self_mode)
    back=forward if self_mode else _index(reverse,seq_cut,False)
    diagnostic=_checks(checks)
    methods=sorted({k[2] for k in diagnostic})
    if diagnostic and len(anchors) and not any((x.gene_a,x.gene_b,k) in diagnostic for x in anchors.itertuples() for k in methods):
        raise ValueError('No diagnostic IDs match the anchors / 外部证据与锚点无匹配')
    rows=[]
    for r in anchors.itertuples(index=False):
        a,b=r.gene_a,r.gene_b
        f=forward.get((a,b))
        g=back.get((b,a))
        h=structural.get((a,b))
        reciprocal=bool(f and g and f[1]==g[1]==1)
        reasons=[]
        if f:
            reasons.append('seq')
        if h:
            reasons.append('3di')
        if reciprocal:
            reasons.append('unique_reciprocal_top_in_supplied_hits')
        if any(x and x[0]!=x[1] for x in (f,g,h)):
            reasons.append('tied_score')
        alternative=bool(f and g and f[0]>1 and g[0]>1)
        corroborated=False
        shared=set()
        for method in methods:
            x,y=diagnostic.get((a,b,method)),diagnostic.get((b,a,method))
            if x is None or y is None:
                continue
            common=set(x.query_pfam.split(';')) & set(y.query_pfam.split(';'))-{'','NA'}
            shared.update(common)
            if any(v in ('','NA','nan') for z in [x,y] for v in (z.rank,z.evalue,z.alignment_length)):
                reasons.append(method+':unreported')
                continue
            strong=all(0<=float(z.evalue)<=seq_cut and float(z.alignment_length)>=50 for z in [x,y])
            if not strong:
                reasons.append(method+':short_or_weak')
                continue
            ranks=(float(x.rank),float(y.rank))
            reasons.append(f'{method}:{ranks[0]:g}/{ranks[1]:g}')
            alternative |= min(ranks)>1
            corroborated |= max(ranks)==1 and bool(common)
            if not f:
                reasons.append('independent_sequence_match')
        if not f and not h:
            reasons.append('no_scored_forward_hit')
        if alternative:
            label='Conflicting'
            reasons.append('better_partners_both_directions')
        elif h and (reciprocal or corroborated):
            label='High'
        elif f or 'independent_sequence_match' in reasons:
            label='Supported'
        else:
            label='Candidate'
        rows.append([r.block_id,a,b,r.source,label,';'.join(reasons),f[0] if f else None,
                     g[0] if g else None,h[0] if h else None,';'.join(sorted(shared))])
    return pd.DataFrame(rows,columns=['block_id','gene_a','gene_b','source','evidence_grade',
        'evidence_reason','seq_rank','reverse_rank','structure_rank','shared_pfam'])


def report(folder,anchors,seq,struct,args,self_mode=False,reverse=None,selected=None):
    folder=Path(folder)
    external=getattr(args,'diagnostics',None)
    if getattr(args,'reverse_hits',None):
        if self_mode:
            raise ValueError('Self mode uses self hits, not --reverse-hits')
        reverse=load_m8_hits(args.reverse_hits)
        if len(anchors) and len(reverse) and not (reverse.qseqid.isin(anchors.gene_b) & reverse.sseqid.isin(anchors.gene_a)).any():
            raise ValueError('Reverse IDs do not overlap B to A / 反向表无 B 到 A 匹配')
    result=grade(anchors,seq,struct,reverse,external,args.evalue,args.evalue_3di,self_mode)
    def structure_state(row):
        if struct is None:
            return 'not_run'
        if pd.notna(row.structure_rank):
            return 'hit'
        if selected is None:
            return 'unknown_scope'
        return ('no_qualifying_hit' if row.gene_a in selected[0] and row.gene_b in selected[1]
                else 'excluded_by_selection')
    result['structure_state']=[structure_state(r) for r in result.itertuples()]
    result.to_csv(folder/'anchor_evidence.tsv',sep='\t',index=False)
    summary=dict(rule='support_v1',scope='match support, not orthology',n=len(result),
                 reverse_supplied=reverse is not None,diagnostics=bool(external),
                 counts=result.evidence_grade.value_counts().to_dict())
    (folder/'evidence_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
    print('[Evidence]',summary['counts'],flush=True)
