"""Check adjacency, full pair sets, non-adjacent labels and fail-closed reuse."""
from pathlib import Path
import json
import runpy
import pytest
from omnisyn import cli
from omnisyn.comparisons import plan, indexed_pairs
from omnisyn.gui.projects import read_project, pair_view, available
from omnisyn.project import digest


def test_plan():
    for n in range(2,10):
        pairs=plan(n,"all")
        assert pairs[:n-1]==plan(n)==[(i,i+1) for i in range(n-1)]
        assert len(pairs)==len(set(pairs))==n*(n-1)//2
        assert all(a<b<n for a,b in pairs)
    with pytest.raises(ValueError,match="Incomplete"):
        indexed_pairs(dict(species=list("ABC"),beds=list("abc"),comparison="all",pairs=[{},{}]))


@pytest.fixture
def genomes(tmp_path):
    base=tmp_path/"species"
    runpy.run_path(str(Path(__file__).parents[1]/"examples/replay.py"))["example"](base)
    for suffix in (".pep.fa",".gff3"):
        (base/("C"+suffix)).write_text((base/("B"+suffix)).read_text().replace("B","C"))
    m=base/"species.tsv"
    m.write_text("species\tgff\tpep\n"+"".join(f"{s}\t{s}.gff3\t{s}.pep.fa\n" for s in "ABC"))
    hits=[]
    for a,b in ("AB","BC","AC"):
        f=base/(a+b+".m8")
        f.write_text((base/"pair.m8").read_text().replace("B",b).replace("A",a))
        hits.append(str(f))
    def run(tag, mode="adjacent", old=None, options=()):
        out=tmp_path/tag
        args=["multi","--manifest",str(m),"--threads","1","--permutations","0","--outdir",str(out)]
        if mode=="all":
            args+=["--comparison","all"]
        if old:
            args.extend(["--reuse-from",str(old)])
        assert cli.main(args+list(options)+["--hits-list"]+(hits if mode=="all" else hits[:2]))==0
        return out
    return base,run


def test_add_missing_only(genomes, monkeypatch):
    base,run=genomes
    old=run("old")
    standalone=run("direct","all")
    calls=[]
    chain=cli.run_dag_chaining
    def audited(a,b,*args,**kw):
        calls.append((a.gene_id.iloc[0][0],b.gene_id.iloc[0][0]))
        return chain(a,b,*args,**kw)
    monkeypatch.setattr(cli,"run_dag_chaining",audited)
    full=run("all","all",old)
    assert calls==[("A","C")]
    ds,meta=read_project(full)
    assert meta["comparisons"]==dict(total=3,reused=2,computed=1)
    assert ds.pair_origins==["reused","reused","computed"]
    assert available(ds)=={"multi-macro","multi-micro"}
    view=pair_view(ds,2)
    assert (view.species_a,view.species_b)==("A","C")
    assert view.bed_b is ds.multi_beds[2] and view.evidence[0] is ds.evidence[2]
    for f in full.rglob("*.tsv"):
        assert digest(f)==digest(standalone/f.relative_to(full))
    assert cli.main(["plot","--type","multi-macro","--multi-dir",str(full),"--outdir",str(base/"plot")])==0
    copied=run("again","all",full)
    assert read_project(copied)[1]["comparisons"]["reused"]==3
    assert calls==[("A","C")]


def test_reject_mismatches(genomes):
    base,run=genomes
    old=run("old")
    with pytest.raises(ValueError,match="Parameters changed"):
        run("seed","all",old,["--seed","35"])
    pep=base/"A.pep.fa"
    original=pep.read_text()
    pep.write_text(original.replace("MA","MT"))
    with pytest.raises(ValueError,match="inputs changed"):
        run("diff","all",old)
    pep.write_text(original)
    (old/"02_pair_00_01/chain/synteny_anchors.tsv").write_text("tampered")
    with pytest.raises(ValueError,match="changed cached"):
        run("bad","all",old)
    assert json.loads((old/"project.json").read_text(encoding="utf8"))["status"]=="complete"

