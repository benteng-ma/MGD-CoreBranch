"""Check constant-gene handling with the identical stored pathway indices across five contexts."""
from pathlib import Path
import argparse, csv, itertools, json, hashlib, sys, platform
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import matched_resampling as mr
from matched_resampling import CLASSES,FAMILIES,ATOL,N,sha,emit

ORIG=HERE.parent/"results"
MODELS=FAMILIES[:4]

def read(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))

def import_full(source):
    inputs=HERE/"inputs"
    inputs.mkdir(exist_ok=True)
    src={}
    for metric,n in (("terms",30),("ranks",4),("classes",8),("fits",1)):
        path=source/("loo_"+metric+".tsv")
        rows=[x for x in read(path) if x["run"]=="Full"]
        assert len(rows)==n
        src[path.name]=sha(path)
        with (inputs/("full_"+metric+".tsv")).open("w",encoding="utf8",newline="") as handle:
            wr=csv.DictWriter(handle,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
            wr.writeheader()
            wr.writerows(rows)
    hashes={p.name:sha(p) for p in sorted(inputs.glob("full_*.tsv"))}
    (inputs/"full_source.json").write_text(json.dumps({"clinical_qc_files_sha256":src,"full_rows_sha256":hashes},indent=2)+"\n",encoding="utf8")

def load_draws(terms):
    meta=json.loads((ORIG/"provenance.json").read_text(encoding="utf8"))
    for field,digest in meta["results_sha256"].items():
        assert sha(ORIG/field)==digest
    for field,digest in meta["scripts"].items():
        assert sha(HERE.parent/field)==digest
    ordering=[(int(r["class_id"]),int(r["term_index"]),r["module_class"],r["term"]) for r in read(ORIG/"term_keys.tsv")]
    assert ordering==[(k+1,j,c,t) for k,c in enumerate(CLASSES) for j,t in enumerate(terms[c])]
    draw=np.loadtxt(ORIG/"draws.tsv",delimiter="\t",skiprows=1,dtype=np.int64)
    assert draw.shape==(N,31) and np.array_equal(draw[:,0],np.arange(1,N+1))
    index={}
    left=1
    for c in CLASSES:
        n=len(terms[c])
        index[c]=draw[:,left:left+n]
        assert index[c].min()>=0 and index[c].max()<n
        left+=n
    return index

def summarize(values,idx):
    # The first row is the unresampled panel.
    blocks=[]
    for c in CLASSES:
        v=values[c]
        orig=np.median(v,axis=0)
        samples=np.median(v[idx[c]],axis=1)
        blocks.append(np.vstack([orig,samples]))
    block=np.stack(blocks,axis=2)
    z,coords,ok=mr.project(block)
    assert ok[0]
    d2=mr.distances(coords)
    d8=mr.distances(z)
    return block,z,coords,ok,d2,d8,mr.rank_bounds(d2,ok),mr.rank_bounds(d8,ok)

def compare(out):
    terms,values=mr.assemble()
    inputs=HERE/"inputs"
    manifest=json.loads((inputs/"full_source.json").read_text(encoding="utf8"))
    for k,v in manifest["full_rows_sha256"].items():assert sha(inputs/k)==v
    idx=load_draws(terms)
    old=summarize(values,idx)
    # Reproduce the unmodified run on the archived draws before replacing clinical effects.
    original=read(ORIG/"draw_ranks.tsv")
    assert len(original)==4*N
    for j,(rep,k) in enumerate([("2axis",4),("8class",5)]):
        expected=np.array([float(r["distance_"+rep]) for r in original]).reshape(N,4)
        assert np.allclose(expected,old[k][1:],atol=ATOL,rtol=0)
        for q,name in enumerate(["rank_min_","rank_max_"]):
            ranks=np.array([int(r[name+rep]) for r in original]).reshape(N,4)
            assert np.array_equal(ranks,old[k+2][q][1:])
    qc={(r["module_class"],r["term"]):float(r["NES"]) for r in read(inputs/"full_terms.tsv")}
    assert set(qc)=={(c,t) for c in CLASSES for t in terms[c]} and len(qc)==30
    for c in CLASSES:
        values[c][:,-1]=[qc[c,t] for t in terms[c]]
    block,z,coords,ok,d2,d8,b2,b8=summarize(values,idx)
    assert np.array_equal(block[:,:4],old[0][:,:4])
    assert np.array_equal(z[:,:4],old[1][:,:4])
    assert np.array_equal(coords[:,:4],old[2][:,:4])
    lo2,hi2,r2=b2
    lo8,hi8,r8=b8
    checks=[]
    def match(q,x,y):
        diff=abs(float(x)-float(y))
        assert diff<=ATOL,(q,x,y)
        checks.append((q,x,y,diff))
    cr={r["module_class"]:r for r in read(inputs/"full_classes.tsv")}
    for j,c in enumerate(CLASSES):
        match(c+" median",block[0,4,j],cr[c]["median_NES"])
        match(c+" z",z[0,4,j],cr[c]["within_profile_z"])
    fit,=read(inputs/"full_fits.tsv")
    for j,k in enumerate(["defense_axis","epithelial_fate_axis"]):match(k,coords[0,4,j],fit[k])
    ref={r["family"]:r for r in read(inputs/"full_ranks.tsv")}
    observed=[]
    for j,f in enumerate(MODELS):
        for k,value in [("distance_2axis",d2[0,j]),("distance_8class",d8[0,j]),("rank_2axis",r2[0,j]),("rank_8class",r8[0,j])]:
            match(f+" "+k,value,ref[f][k])
        observed.append((f,d2[0,j],r2[0,j],d8[0,j],r8[0,j],np.dot(z[0,4],z[0,j])/8))
    emit(out/"baseline_checks.tsv","quantity recomputed source abs_error",checks)
    emit(out/"observed_ranks.tsv","family distance_2axis rank_2axis distance_8class rank_8class cosine_8class",observed)
    emit(out/"draw_ranks.tsv","iteration family distance_2axis rank_min_2axis rank_max_2axis distance_8class rank_min_8class rank_max_8class",
         ((i,f,d2[i,j],lo2[i,j],hi2[i,j],d8[i,j],lo8[i,j],hi8[i,j]) for i in range(1,N+1) for j,f in enumerate(MODELS)))
    emit(out/"draw_status.tsv","iteration status any_tie_2axis any_tie_8class",
         ((i,"valid" if ok[i] else "invalid_context_scale",int(np.any(lo2[i]!=hi2[i])),int(np.any(lo8[i]!=hi8[i]))) for i in range(1,N+1)))
    mat,marg,comp,summary=[],[],[],[]
    for j,f in enumerate(MODELS):
        a,b=r2[1:,j],r8[1:,j]
        prior_a,prior_b=old[6][2][1:,j],old[7][2][1:,j]
        first=int((a==1).sum())
        last=int((b==4).sum())
        joint=(a==1)&(b==4)
        n=int(joint.sum())
        prior=(prior_a==1)&(prior_b==4)
        summary.append((f,N,int((~ok[1:]).sum()),int((lo2[1:,j]!=hi2[1:,j]).sum()),int((lo8[1:,j]!=hi8[1:,j]).sum()),
                        first,last,n,n/N,n/first if first else "",n/last if last else ""))
        comp.append((f,int(prior.sum()),n,int((prior&joint).sum()),int((prior&~joint).sum()),int((~prior&joint).sum()),int((~prior&~joint).sum())))
        for label,v in [("2axis",a),("8class",b)]:
            for rank in range(1,5):
                count=int((v==rank).sum())
                marg.append((f,label,rank,count,count/N))
        for i,k in itertools.product(range(1,5),repeat=2):
            count=int(((a==i)&(b==k)).sum())
            mat.append((f,i,k,count,count/N))
        assert sum(row[3] for row in mat if row[0]==f)==int(((a!=0)&(b!=0)).sum())
    emit(out/"transitions.tsv","family rank_2axis rank_8class count fraction_all",mat)
    emit(out/"marginals.tsv","family representation rank count fraction_all",marg)
    emit(out/"summary.tsv","family iterations invalid tied_2axis tied_8class nearest_2axis farthest_8class first_to_fourth fraction_all fraction_if_first fraction_if_fourth",summary)
    emit(out/"same_draw_comparison.tsv","family original_joint qc_joint both original_only qc_only neither",comp)
    print("Full panel:",observed)
    print("Resamples:",summary)
    meta={"comparison":"Original draws and experimental estimates held fixed. Full clinical NES after exact-constant filtering.",
          "python":platform.python_version(),"numpy":np.__version__,"rank_tolerance":ATOL,
          "script_sha256":sha(Path(__file__)),"original_provenance_sha256":sha(ORIG/"provenance.json"),
          "original_draws_sha256":sha(ORIG/"draws.tsv"),"qc_input_hashes":manifest,
          "source_checks":len(checks),"max_baseline_error":max(r[-1] for r in checks),
          "all_original_rank_bounds_reproduced":True,"all_experimental_profiles_identical":True,
          "results_sha256":{f.name:sha(f) for f in sorted(out.glob("*.tsv"))}}
    (out/"provenance.json").write_text(json.dumps(meta,indent=2)+"\n",encoding="utf8")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--import-full",type=Path,help="Recreate the bundled aggregate input from the clinical QC output directory.")
    p.add_argument("--output",type=Path,default=HERE/"results")
    cfg=p.parse_args()
    if cfg.import_full:import_full(cfg.import_full)
    cfg.output.mkdir(exist_ok=True,parents=True)
    compare(cfg.output)

