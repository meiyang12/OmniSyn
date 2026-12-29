"""Transactional run records for complete pipelines. Never resume implicitly."""
from pathlib import Path
from datetime import datetime, timezone
import hashlib, json, sys, os, time, platform
from omnisyn import __version__


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for buf in iter(lambda: handle.read(1024*1024), b''):
            h.update(buf)
    return h.hexdigest()


def validate(args):
    if args.command=='multi' and getattr(args,'reuse_from',None):
        root=Path(args.reuse_from).resolve()
        if not (root/'multi_index.json').is_file() or not (root/'project.json').is_file():
            raise ValueError('Select a completed multi project / 请选择含 multi_index.json 和 project.json 的多物种目录')
        if Path(args.outdir).resolve().is_relative_to(root):
            raise ValueError('Keep the old project intact / 新结果请保存到旧项目目录以外')
    if args.command == 'run':
        if getattr(args,'verify_reverse',False) and (args.is_self or args.reverse_hits or args.mode=='3di'):
            raise ValueError('Reverse verification requires paired seq or hybrid / 仅限双物种序列或混合模式')
        b = [args.gff_b, args.pep_b, args.genome_b, args.cds_b, args.struct_b]
        if args.is_self and any(b):
            raise ValueError('Self mode cannot include B files / 自比对不能填写物种 B')
        if not args.is_self and not (args.gff_b and any(b[1:4])):
            raise ValueError('Provide GFF and FASTA for B or explicitly use --self / 请补全 B 或明确选择自比对')
        if not any((args.pep_a,args.genome_a,args.cds_a)):
            raise ValueError('Missing FASTA A / 缺少物种 A 序列')
        if (args.mode=='seq' and args.hits_3di) or (args.mode=='3di' and args.hits):
            raise ValueError('Hit file does not match mode / 比对表与分析模式不符')
    if min(args.min_anchors,args.top_k,args.max_gap)<1 or min(args.permutations,args.seed,args.threads)<0:
        raise ValueError('Invalid counts / 参数数量越界')
    for k in ('fdr','cscore','cscore_3di'):
        if not 0 <= getattr(args,k) <= 1:
            raise ValueError(k+' must be in [0,1]')
    for key in ('gff_a','gff_b','pep_a','pep_b','genome_a','genome_b','cds_a','cds_b','hits','hits_3di','manifest','hits_list','hits_3di_list','diagnostics','reverse_hits'):
        val=getattr(args,key,None)
        for f in (val if isinstance(val,list) else [val]):
            if f and not Path(f).is_file():
                raise ValueError('Missing input / 缺少输入: '+str(f))


def audit_hits(a,b,*tables):
    for t in tables:
        if t is None or t.empty:
            continue
        good=t.qseqid.isin(a.gene_id) & t.sseqid.isin(b.gene_id)
        if not good.any():
            raise ValueError('No hit IDs match both BEDs / 比对 ID 与两侧注释不匹配')
        if not good.all():
            print(f'WARNING: {int((~good).sum())}/{len(t)} unmatched hits / 部分命中 ID 不匹配',flush=True)


def record(out,meta):
    tmp=out/'project.json.tmp'
    tmp.write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf8')
    tmp.replace(out/'project.json')


def execute(args,argv):
    validate(args)
    out=Path(args.outdir)
    out.mkdir(parents=True,exist_ok=True)
    if any(out.iterdir()):
        raise ValueError('Use an empty output directory / 请使用全新空目录: '+str(out))
    stamp=time.monotonic()
    meta=dict(status='running',version=__version__,started=datetime.now(timezone.utc).isoformat(),
              argv=list(argv),cwd=os.getcwd(),python=platform.python_version(),
              parameters={k:v for k,v in vars(args).items() if k!='func'})
    with (out/'project.json').open('x',encoding='utf8') as f:
        json.dump(meta,f,ensure_ascii=False)
    try:
        print('[OmniSyn] Starting / 开始分析',flush=True)
        meta['inputs']={}
        for key,val in meta['parameters'].items():
            if key in ('gff_a','gff_b','pep_a','pep_b','genome_a','genome_b','cds_a','cds_b','hits','hits_3di','manifest','hits_list','hits_3di_list','diagnostics','reverse_hits'):
                for f in (val if isinstance(val,list) else [val]):
                    if f:
                        meta['inputs'][str(Path(f).resolve())]=digest(Path(f))
        rc=int(args.func(args))
        if rc:
            raise RuntimeError(f'Exit {rc}')
        p=args
        kind=p.comparison+' multispecies' if p.command=='multi' else ('self' if p.is_self else 'pairwise')
        text=(f'We ran OmniSyn {__version__} ({kind}, {p.mode}) with up to {p.top_k} hits, '
              f'a minimum of {p.min_anchors} anchors, minimum score {p.min_score} and maximum rank step {p.max_gap}. ')
        if p.command=='multi':
            index=json.loads((out/'multi_index.json').read_text(encoding='utf8'))
            total=len(index['pairs'])
            reused=sum(x['origin']=='reused' for x in index['pairs'])
            meta['comparisons']=dict(total=total,reused=reused,computed=total-reused)
            text+=f"{total} direct comparisons ({reused} reused); stacked views and pan matrix use adjacent comparisons only. "
        if p.mode!='3di':
            text+=f'Sequence E-value cutoff: {p.evalue}; C-score: {p.cscore}. '
        if p.mode!='seq':
            text+=f'3Di E-value cutoff: {p.evalue_3di}; C-score: {p.cscore_3di}. '
        if p.tandem_competition:
            text+=f'Bilateral competition ratio {p.competition_ratio}. '
        if p.adaptive_tandem:
            text+=f'Adaptive tandem: gap {p.tandem_max_gap}, overlap {p.tandem_overlap}, peak ratio {p.tandem_peak}. '
        used=[json.loads(f.read_text(encoding='utf8'))['permutations_used'] for f in sorted(out.rglob('chain_summary.json'))]
        text+=(f'We used {used} (per comparison; cap {p.permutations}, adaptive stopping={p.auto_permutations}) conditional permutations (seed {p.seed}) and an empirical block-level threshold of {p.fdr}.'
               if p.permutations else 'No significance test was performed.')
        (out/'Methods.txt').write_text(text+'\n',encoding='utf8')
        meta['files']={f.relative_to(out).as_posix():digest(f) for f in out.rglob('*')
                       if f.is_file() and f.suffix in ('.bed','.tsv','.json','.txt') and f.name!='project.json'}
        meta['status']='complete'
        return rc
    except BaseException as exc:
        meta.update(status='failed',error=str(exc))
        raise
    finally:
        meta['seconds']=round(time.monotonic()-stamp,3)
        record(out,meta)
