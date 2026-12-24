"""Independent scalar verification of the archived paired resamples, using only Python's standard library."""
from collections import Counter, defaultdict
from hashlib import sha256
import argparse, csv, json, math, platform, statistics
from pathlib import Path
root=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--results",type=Path,default=root/"results")
out=parser.parse_args().results

def rows(file):
    with file.open(encoding="utf-8-sig",newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")

def profile(medians):
    center=math.fsum(medians.values())/8
    scale=math.sqrt(math.fsum((m-center)**2 for m in medians.values())/8)
    z={k:(v-center)/scale for k,v in medians.items()}
    immunity=statistics.median([z["innate_neuroimmune"],z["adaptive_immune"],z["interferon_positive_control"]])
    fate=statistics.median([z["lipid_metabolism"],z["mitochondrial_oxidative"],
                           z["epithelial_barrier_wound"],z["secretion_proteostasis_ER"]])
    return (immunity,fate),tuple(z[k] for k in sorted(z))

prov=json.loads((out/"provenance.json").read_text(encoding="utf8"))
for location,field in [(out,"results_sha256"),(root/"inputs","input_sha256")]:
    for name,digest in prov[field].items():
        assert sha256((location/name).read_bytes()).hexdigest()==digest, name
effects=defaultdict(dict)
for row in rows(root/"inputs"/"MGD_PRIMARY_TERM_EFFECTS_V3_2026-09-01.tsv"):
    effects[row["profile_label"]][row["module_class"],row["term"]]=float(row["term_effect"])
keys=defaultdict(dict)
for row in rows(out/"term_keys.tsv"):
    keys[row["class_id"]][row["term_index"]]=(row["module_class"],row["term"])
assert len(keys)==8
families=set(effects)-{"clinical_MGD"}
archive=iter(rows(out/"draw_ranks.tsv"))
status=iter(rows(out/"draw_status.tsv"))
joint=Counter()
marginal=Counter()
max_error=0
min_gap=math.inf
for i,draw in enumerate(rows(out/"draws.tsv"),1):
    assert int(draw["iteration"])==i
    st=next(status)
    assert st==dict(iteration=str(i),status="valid",any_tie_2axis="0",any_tie_8class="0")
    sampled={cls:[keys[cls][draw[f"c{cls}_draw{r}"]] for r in range(1,len(d)+1)]
             for cls,d in keys.items()}
    profiles={f:profile({terms[0][0]:statistics.median(effects[f][key] for key in terms)
                         for terms in sampled.values()}) for f in effects}
    dr={nextrow["family"]:nextrow for nextrow in (next(archive) for _ in range(4))}
    assert set(dr)==families
    ranking=defaultdict(list)
    for a,rep in enumerate(["2axis","8class"]):
        d={f:math.dist(profiles[f][a],profiles["clinical_MGD"][a]) for f in families}
        order=sorted(d,key=d.get)
        min_gap=min(min_gap,min(d[right]-d[left] for left,right in zip(order,order[1:])))
        for rank,f in enumerate(order,1):
            rec=dr[f]
            assert int(rec["iteration"])==i
            max_error=max(max_error,abs(float(rec["distance_"+rep])-d[f]))
            assert int(rec["rank_min_"+rep])==int(rec["rank_max_"+rep])==rank
            ranking[f].append(rank)
            marginal[f,rep,rank]+=1
    for f,ab in ranking.items():
        joint[(f,*ab)]+=1
assert i==10000 and next(archive,None) is None and next(status,None) is None
assert min_gap>1e-10 and max_error<1e-10
for row in rows(out/"transitions.tsv"):
    n=joint[row["family"],int(row["rank_2axis"]),int(row["rank_8class"])]
    assert n==int(row["count"]) and n/i==float(row["fraction_all"])
for row in rows(out/"marginals.tsv"):
    n=marginal[row["family"],row["representation"],int(row["rank"])]
    assert n==int(row["count"]) and n/i==float(row["fraction_all"])
for row in rows(out/"summary.tsv"):
    f=row["family"]
    a,b,n=marginal[f,"2axis",1],marginal[f,"8class",4],joint[f,1,4]
    assert int(row["iterations"])==i and int(row["invalid"])==int(row["tied_2axis"])==int(row["tied_8class"])==0
    assert int(row["nearest_2axis"])==a and int(row["farthest_8class"])==b and int(row["first_to_fourth"])==n
    assert float(row["fraction_all"])==n/i and float(row["fraction_if_first"])==n/a and float(row["fraction_if_fourth"])==n/b
result={"python":platform.python_version(),"draws_checked":i,"model_distances_checked":i*8,
        "minimum_adjacent_distance_gap":min_gap,"maximum_absolute_error":max_error,
        "all_ranks_match":True,"all_marginal_and_transition_counts_match":True,
        "verifier_sha256":sha256(Path(__file__).read_bytes()).hexdigest()}
(out/"verification.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
print(result)

