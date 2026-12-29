"""Ordered comparison plans and verified reuse for multispecies projects."""
import json
from pathlib import Path
import shutil

from .project import digest
from .utils.runner import find_executable


def plan(n, mode="adjacent"):
    # The overview and pan matrix consume only this stable adjacent prefix.
    pairs = [(i, i+1) for i in range(n-1)]
    if mode == "all":
        pairs.extend((i, j) for i in range(n) for j in range(i+2, n))
    elif mode != "adjacent":
        raise ValueError("Unknown comparison mode")
    return pairs


def indexed_pairs(index):
    species = index["species"]
    if len(species)<2 or len(index["beds"])!=len(species) or len(set(species))!=len(species):
        raise ValueError("Inconsistent multi_index.json")
    pairs = plan(len(species), index.get("comparison","adjacent"))
    if len(pairs)!=len(index["pairs"]):
        raise ValueError("Incomplete comparison list / 比较清单不完整")
    for (i,j),entry in zip(pairs,index["pairs"]):
        if (entry.get("species_a",species[i]),entry.get("species_b",species[j]))!=(species[i],species[j]):
            raise ValueError("Unexpected species order / 物种对与清单顺序不一致")
    return pairs


def backend(args):
    tools = {}
    if args.mode!="3di" and not args.hits_list:
        names = ("diamond","mmseqs","blastp") if args.aligner=="auto" else (args.aligner,)
        for name in names:
            exe = find_executable([name])
            if exe:
                tools[name] = digest(Path(exe))
                break
    if args.mode!="seq" and not args.hits_3di_list:
        exe = find_executable(["foldseek"])
        if exe:
            tools["foldseek"] = digest(Path(exe))
    return tools


def prepared_hashes(d):
    return {name:digest(d/name) for name in ("genes.bed","representative.pep.fa","representative.cds.fa")
            if (d/name).is_file()}


def checked(root, rel, hashes):
    name = str(rel).replace("\\","/")
    src = (root/name).resolve()
    if not src.is_relative_to(root) or name not in hashes or not src.is_file() or digest(src)!=hashes[name]:
        raise ValueError("Missing or changed cached result / 旧结果缺失或已修改: "+name)
    return src


def reuse_plan(args, names, fingerprints, tools):
    """Reject mismatched requests before starting any new comparison."""
    if not args.reuse_from:
        return {}
    root=Path(args.reuse_from).resolve()
    meta=json.loads((root/"project.json").read_text(encoding="utf8"))
    params=meta["parameters"]
    if meta.get("status")!="complete" or params.get("command")!="multi" or meta.get("version") not in ("1.0.5","1.0.6","1.0.7","1.0.8","1.0.9"):
        raise ValueError("Expected a completed compatible multi project / 请选择已完成的兼容多物种项目")
    hashes=meta["files"]
    idx=json.loads(checked(root,"multi_index.json",hashes).read_text(encoding="utf8"))
    existing=indexed_pairs(idx)
    if idx["species"]!=names:
        raise ValueError("Species or order changed / 物种名称或顺序变化，不能直接复用")
    ignore={"func","manifest","outdir","comparison","reuse_from","threads","plot","theme","color_by",
            "around_gene","flank_genes","highlight_genes","hits_list","hits_3di_list"}
    changed=[key for key,v in vars(args).items() if key not in ignore and params.get(key)!=v]
    if changed:
        raise ValueError("Parameters changed / 与原项目分析参数不同: "+", ".join(changed))
    for k in ("hits_list","hits_3di_list"):
        old=params.get(k) or []
        new=getattr(args,k) or []
        if bool(old)!=bool(new):
            raise ValueError("Precomputed hits differ / 请保持预计算命中来源一致")
        for old_name,new_name in zip(old,new):
            source=(Path(meta["cwd"])/old_name).resolve()
            if meta["inputs"].get(str(source))!=digest(Path(new_name)):
                raise ValueError("Changed hits / 预计算表变化: "+new_name)
    if "backends" in idx:
        if tools!=idx["backends"]:
            raise ValueError("Backend changed / 比对软件与原项目不同")
        if idx.get("prepared")!=fingerprints:
            raise ValueError("Prepared inputs changed / 基因坐标或代表序列已变化")
    else:
        # 1.0.5/6 registered BED but not FASTA. Re-prepare using the same manifest
        # and check the actual files, rather than trusting names, lengths or mtimes.
        if digest(Path(args.manifest))!=meta["inputs"].get(str((Path(meta["cwd"])/params["manifest"]).resolve())):
            raise ValueError("Manifest changed / 旧版项目须提供原始清单")
        for rel,expected in zip(idx["beds"],fingerprints):
            d=checked(root,rel,hashes).parent
            if any(p.is_symlink() for p in d.glob("representative.*.fa")) or prepared_hashes(d)!=expected:
                raise ValueError("Prepared inputs changed / 旧项目代表序列缺失或与本次不符")
        if args.aligner=="auto" and not args.hits_list and args.mode!="3di":
            for i,j in existing:
                work=root/f"02_pair_{i:02d}_{j:02d}"/"_align_seq"
                if "diamond" not in tools or not (work/"diamond_blastp.log").is_file():
                    raise ValueError("Cannot confirm legacy auto aligner / 无法核对旧版自动比对工具")
    return {(i,j):(root,hashes,p) for (i,j),p in zip(existing,idx["pairs"])}


def copy_pair(cache, target):
    root, hashes, entry=cache
    folder=target.name
    expected={"blocks":"chain/synteny_blocks.tsv","anchors":"chain/synteny_anchors.tsv",
              "evidence":"chain/anchor_evidence.tsv"}
    files=[*expected.values(),"chain/chain_summary.json","chain/evidence_summary.json"]
    if str(entry["anchors"]).replace("\\","/").endswith("/ks/kaks_pairs.tsv"):
        expected.update(blocks="ks/synteny_blocks_ks.tsv",anchors="ks/kaks_pairs.tsv")
        files.extend([expected["blocks"],expected["anchors"],"ks/kaks_summary.json"])
    for key,rel in expected.items():
        if str(entry[key]).replace("\\","/")!=folder+"/"+rel:
            raise ValueError("Unexpected cached path / 旧项目物种对路径不匹配: "+folder)
    for rel in files:
        name=folder+"/"+rel
        src=checked(root,name,hashes)
        dst=target/rel
        dst.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(src,dst)
        if digest(dst)!=hashes[name]:
            raise ValueError("Copy verification failed / 复制校验失败: "+name)
    return {key:folder+"/"+rel for key,rel in expected.items()}

