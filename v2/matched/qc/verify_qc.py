"""Independently recalculate both distances for all matched clinical QC draws."""
from collections import defaultdict,Counter
from pathlib import Path
from csv import DictReader
from statistics import median
from math import fsum,sqrt,dist
from hashlib import sha256
import json, argparse, platform

here=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--results",type=Path,default=here/"results")
out=p.parse_args().results

def read(f):
    with f.open(encoding="utf-8-sig",newline="") as handle:
        yield from DictReader(handle,delimiter="\t")

def calculate(effects,terms):
    m=[median(effects[name] for name in xx) for xx in terms]
    x=fsum(m)/8
    sd=sqrt(fsum((a-x)**2 for a in m)/8)
    z=[(a-x)/sd for a in m]
    return ((median(z[i] for i in [0,2,3]),median(z[i] for i in [1,4,5,6])),tuple(z))

orig=here.parent/"results"
prov=json.loads((out/"provenance.json").read_text(encoding="utf8"))
for k,v in prov["results_sha256"].items():
    assert sha256((out/k).read_bytes()).hexdigest()==v
assert sha256((orig/"draws.tsv").read_bytes()).hexdigest()==prov["original_draws_sha256"]
term=defaultdict(dict)
for r in read(orig/"term_keys.tsv"):
    term[int(r["class_id"])][r["term_index"]]=r["term"]
assert len(term)==8
effect=defaultdict(dict)
for r in read(here.parent/"inputs"/"MGD_PRIMARY_TERM_EFFECTS_V3_2026-09-01.tsv"):
    if r["profile_label"]!="clinical_MGD":
        effect[r["profile_label"]][r["term"]]=float(r["term_effect"])
models=list(effect)
for r in read(here/"inputs"/"full_terms.tsv"):
    effect["clinical_MGD"][r["term"]]=float(r["NES"])
assert all(len(v)==30 for v in effect.values())
qrows=iter(read(out/"draw_ranks.tsv"))
old=iter(read(orig/"draw_ranks.tsv"))
maxtol=0
joint,change=Counter(),Counter()
for i,draw in enumerate(read(orig/"draws.tsv"),1):
    selections=[[u[draw[f"c{k}_draw{j}"]] for j in range(1,len(u)+1)] for k,u in sorted(term.items())]
    data={f:calculate(effect[f],selections) for f in effect}
    clinical=data["clinical_MGD"]
    ranking={k:sorted(models,key=lambda f:dist(data[f][a],clinical[a])) for a,k in enumerate(["2axis","8class"])}
    for f in models:
        new,prior=next(qrows),next(old)
        assert new["family"]==prior["family"]==f and int(new["iteration"])==int(prior["iteration"])==i
        pair=[]
        for a,k in enumerate(["2axis","8class"]):
            maxtol=max(maxtol,abs(float(new["distance_"+k])-dist(data[f][a],clinical[a])))
            rank=ranking[k].index(f)+1
            assert int(new["rank_min_"+k])==rank==int(new["rank_max_"+k])
            pair.append(rank)
        joint[(f,*pair)]+=1
        a=prior["rank_min_2axis"]=="1" and prior["rank_min_8class"]=="4"
        b=pair==[1,4]
        change[f,a,b]+=1
assert maxtol<1e-10 and i==10000 and next(qrows,None)==next(old,None)==None
for r in read(out/"transitions.tsv"):
    assert int(r["count"])==joint[r["family"],int(r["rank_2axis"]),int(r["rank_8class"])]
for r in read(out/"same_draw_comparison.tsv"):
    for k,a,b in [("both",True,True),("original_only",True,False),("qc_only",False,True),("neither",False,False)]:
        assert int(r[k])==change[r["family"],a,b]
report={"python":platform.python_version(),"distance_checks":8*i,"max_absolute_error":maxtol,
        "all_rank_bounds_verified":True,"all_transitions_and_paired_counts_verified":True,
        "verifier_sha256":sha256(Path(__file__).read_bytes()).hexdigest()}
(out/"verification.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
print(report)

