"""Reproduce original clinical-profile ranks, then resample the same pathways across contexts."""
from pathlib import Path
import argparse
import csv
import hashlib
import itertools
import json
import platform
import numpy as np

HERE=Path(__file__).resolve().parent
SRC=HERE/"inputs"
SEED=20260831
N=10000
ATOL=1e-10
FAMILIES=("aging","Awat2_loss","Hsd3b6_loss","UVB","clinical_MGD")
DEFENSE=("innate_neuroimmune","interferon_positive_control","adaptive_immune")
FATE=("lipid_metabolism","epithelial_barrier_wound","secretion_proteostasis_ER","mitochondrial_oxidative")
CLASSES=sorted((*DEFENSE,*FATE,"sensory_neuron_injury"))
HASHES={
"MGD_DUAL_AXIS_CLASS_PROFILES_V3_2026-09-01.tsv":"d2ab64bdb10945bcaa6709ae93766389b9c5fb763c507d327e51744594221702",
"MGD_DUAL_AXIS_COORDINATES_V3_2026-09-01.tsv":"2e3c37188ec0b59db4ed5f9a442477a0310aa390ac385c841e4fdfced89ca1f7",
"MGD_PRIMARY_PROFILE_PAIRWISE_V3_2026-09-01.tsv":"766098a3039b24f1f7a125375c71cef4448e27178f07153590921af54bd57b63",
"MGD_PRIMARY_TERM_EFFECTS_V3_2026-09-01.tsv":"a25a81e835a21b88aa1e0190563ad6dd488f2396c535c1e58ca1a50c00a6bd40",
"observed_distances.tsv":"1dfea33d7e1bd838ff8feb86c1382902dce77f53e3682f37abb62ab6529090a9"
}

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def load(prefix):
    path,=[SRC/k for k in HASHES if k.startswith(prefix)]
    with path.open(encoding="utf-8-sig",newline="") as src:
        return list(csv.DictReader(src,delimiter="\t"))

def emit(path,header,rows):
    with path.open("w",encoding="utf8",newline="") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)

def assemble():
    for filename,checksum in HASHES.items():
        if sha(SRC/filename)!=checksum:
            raise ValueError(f"Source checksum mismatch for {filename}")
    rows=load("MGD_PRIMARY_TERM_EFFECTS")
    terms={c:sorted({r["term"] for r in rows if r["module_class"]==c}) for c in CLASSES}
    keys={(r["profile_label"],r["module_class"],r["term"]):float(r["term_effect"]) for r in rows}
    assert len(rows)==len(keys)==150
    assert set(keys)=={(f,c,t) for f in FAMILIES for c in CLASSES for t in terms[c]}
    assert np.isfinite(list(keys.values())).all()
    assert len(set(t for tt in terms.values() for t in tt))==30
    return terms,{c:np.array([[keys[f,c,t] for f in FAMILIES] for t in terms[c]]) for c in CLASSES}

def project(medians):
    # Shape: draws x contexts x classes. Each context is standardized separately.
    sd=medians.std(axis=2,keepdims=True,ddof=0)
    ok=(np.isfinite(sd)&(sd>0))[:,:,0].all(axis=1)
    with np.errstate(invalid="ignore",divide="ignore"):
        z=(medians-medians.mean(axis=2,keepdims=True))/sd
    z[~ok,:,:]=np.nan
    coords=np.stack([np.median(z[:,:,[CLASSES.index(c) for c in group]],axis=2)
                     for group in (DEFENSE,FATE)],axis=2)
    return z,coords,ok

def distances(a):
    return np.linalg.norm(a[:,:4]-a[:,4:5],axis=2)

def rank_bounds(d,ok):
    # A tied model spans a set of rank positions. Only singletons enter strict cells.
    delta=d[:,:,None]-d[:,None,:]
    lo=1+(delta>ATOL).sum(axis=2)
    hi=4-(delta< -ATOL).sum(axis=2)
    lo[~ok]=0
    hi[~ok]=0
    return lo,hi,np.where(lo==hi,lo,0)

def baseline(values,out):
    m=np.stack([np.median(values[c],axis=0) for c in CLASSES],axis=1)[None,:,:]
    z,coords,ok=project(m)
    assert ok.all()
    checks=[]
    def compare(item,label,a,b):
        diff=abs(float(a)-float(b))
        checks.append((item,label,float(a),float(b),diff))
        if not diff<=ATOL:
            raise ArithmeticError(f"Observed profile mismatch: {item} {label} {diff}")
    classes={(r["profile_label"],r["module_class"]):r for r in load("MGD_DUAL_AXIS_CLASS_PROFILES") if r["profile_label"] in FAMILIES}
    axes={r["profile_label"]:r for r in load("MGD_DUAL_AXIS_COORDINATES") if r["profile_label"] in FAMILIES}
    for i,f in enumerate(FAMILIES):
        for j,c in enumerate(CLASSES):
            compare("class_median",f+" / "+c,m[0,i,j],classes[f,c]["class_effect"])
            compare("within_profile_z",f+" / "+c,z[0,i,j],classes[f,c]["within_profile_z"])
        for j,c in enumerate(["defense_axis","epithelial_fate_axis"]):
            compare(c,f,coords[0,i,j],axes[f][c])
    pairs=load("MGD_PRIMARY_PROFILE_PAIRWISE")
    assert len(pairs)==10
    for row in pairs:
        i,j=[FAMILIES.index(row[k]) for k in ("family_1","family_2")]
        pair=FAMILIES[i]+" / "+FAMILIES[j]
        for a,metric in [(coords,"euclidean_distance_2axis"),(z,"euclidean_distance_8class")]:
            compare(metric,pair,np.linalg.norm(a[0,i]-a[0,j]),row[metric])
        compare("cosine_similarity_8class",pair,np.dot(z[0,i],z[0,j])/8,row["cosine_similarity_8class"])
    old={r["family"]:r for r in load("observed_distances")}
    base=[]
    for label,a in [("2axis",coords),("8class",z)]:
        d=distances(a)
        _,_,rank=rank_bounds(d,ok)
        for j,f in enumerate(FAMILIES[:4]):
            for field,actual in [("rank",rank[0,j]),("distance",d[0,j])]:
                metric=field+"_"+label
                compare(metric,f,actual,old[f][metric])
            base.append((f,label,d[0,j],rank[0,j]))
    emit(out/"baseline_checks.tsv","quantity comparison recomputed archived abs_error",checks)
    emit(out/"observed_ranks.tsv","family representation distance rank",base)
    print(f"Baseline verified: {len(checks)} comparisons, max absolute error {max(x[-1] for x in checks):.4g}",flush=True)

def sample(terms,values,out):
    # Draw order: iteration, sorted class name, replicate within class.
    # One draw of term indices per class and iteration is shared across all 5 contexts.
    rng=np.random.default_rng(SEED)
    draws=np.empty((N,30),dtype=np.int64)
    n=[len(terms[c]) for c in CLASSES]
    cuts=np.cumsum([0]+n)
    for i in range(N):
        for j,width in enumerate(n):
            draws[i,cuts[j]:cuts[j+1]]=rng.choice(width,size=width,replace=True)
    keyrows=[(j+1,c,i,t) for j,c in enumerate(CLASSES) for i,t in enumerate(terms[c])]
    emit(out/"term_keys.tsv","class_id module_class term_index term",keyrows)
    names=[f"c{j+1}_draw{k+1}" for j,width in enumerate(n) for k in range(width)]
    emit(out/"draws.tsv","iteration "+" ".join(names),((i+1,*row) for i,row in enumerate(draws)))
    medians=np.stack([np.median(values[c][draws[:,cuts[j]:cuts[j+1]]],axis=1)
                      for j,c in enumerate(CLASSES)],axis=2)
    z,coords,ok=project(medians)
    d2,d8=distances(coords),distances(z)
    lo2,hi2,r2=rank_bounds(d2,ok)
    lo8,hi8,r8=rank_bounds(d8,ok)
    ties2,ties8=lo2!=hi2,lo8!=hi8
    both=(r2!=0)&(r8!=0)
    emit(out/"draw_status.tsv","iteration status any_tie_2axis any_tie_8class",
         ((i+1,"valid" if ok[i] else "invalid_context_scale",int(ties2[i].any()),int(ties8[i].any())) for i in range(N)))
    emit(out/"draw_ranks.tsv","iteration family distance_2axis rank_min_2axis rank_max_2axis distance_8class rank_min_8class rank_max_8class",
         ((i+1,f,d2[i,j],lo2[i,j],hi2[i,j],d8[i,j],lo8[i,j],hi8[i,j])
          for i in range(N) for j,f in enumerate(FAMILIES[:4])))
    marg,mat,summary=[],[],[]
    for j,f in enumerate(FAMILIES[:4]):
        first=int((r2[:,j]==1).sum())
        last=int((r8[:,j]==4).sum())
        joint=int(((r2[:,j]==1)&(r8[:,j]==4)).sum())
        summary.append((f,N,int((~ok).sum()),int(ties2[:,j].sum()),int(ties8[:,j].sum()),
                        first,last,joint,joint/N,joint/first if first else "",joint/last if last else ""))
        for kind,r in [("2axis",r2),("8class",r8)]:
            for k in range(1,5):
                count=int((r[:,j]==k).sum())
                marg.append((f,kind,k,count,count/N))
        for a,b in itertools.product(range(1,5),repeat=2):
            count=int(((r2[:,j]==a)&(r8[:,j]==b)).sum())
            mat.append((f,a,b,count,count/N))
        assert sum(row[3] for row in mat if row[0]==f)==int(both[:,j].sum())
    emit(out/"transitions.tsv","family rank_2axis rank_8class count fraction_all",mat)
    emit(out/"marginals.tsv","family representation rank count fraction_all",marg)
    hdr="family iterations invalid tied_2axis tied_8class nearest_2axis farthest_8class first_to_fourth fraction_all fraction_if_first fraction_if_fourth"
    emit(out/"summary.tsv",hdr,summary)
    print(hdr)
    for row in summary:print(*row)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,default=HERE/"results")
    out=parser.parse_args().output
    out.mkdir(parents=True,exist_ok=True)
    terms,values=assemble()
    baseline(values,out)
    sample(terms,values,out)
    meta=dict(seed=SEED,draws=N,rank_tolerance=ATOL,python=platform.python_version(),numpy=np.__version__,
              rng="numpy.random.default_rng/PCG64",scripts={Path(__file__).name:sha(Path(__file__))},
              input_sha256=HASHES,results_sha256={p.name:sha(p) for p in sorted(out.glob("*.tsv"))})
    (out/"provenance.json").write_text(json.dumps(meta,indent=2)+"\n",encoding="utf8")

