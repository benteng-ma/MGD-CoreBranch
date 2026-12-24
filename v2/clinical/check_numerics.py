"""Check design rank and diagnose differences in unfiltered clinical t statistics."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import argparse
ROOT=Path(__file__).resolve().parent
def audit(src):
    with np.load(src/'expression.npz') as dat:x=dict(dat)
    with np.load(src/'reference.npz') as dat:r=dict(dat)
    ref=pd.DataFrame(r['measures'],columns=r['columns'],index=r['genes']).loc[x['symbols']]
    out={'numpy':np.__version__,'fit_checks':[]}
    for lab in ['Full',*x['labels']]:
        keep=x['labels']!=lab
        y=np.asfortranarray(x['signal'][:,keep].T)
        age=x['age'][keep]
        design=np.column_stack([np.ones(len(age)),x['mgd'][keep],x['male'][keep],age-age.mean()])
        inv=np.linalg.pinv(design.T@design)
        beta=inv@design.T@y
        residual=y-design@beta
        rank=int(np.linalg.matrix_rank(design));assert rank==4
        se=np.sqrt(np.maximum(np.sum(residual**2,axis=0)/(len(age)-rank)*inv[1,1],0))
        t=np.divide(beta[1],se,out=np.zeros_like(beta[1]),where=se>0)
        span=np.ptp(y,axis=0)
        const=span==0
        out['fit_checks'].append(dict(run=str(lab),design_rank=rank,constant_count=int(const.sum()),min_se_variable=float(min(se[~const]))))
        if lab=='Full':
            err=np.abs(t-ref.statistic.to_numpy())
            i=int(np.argmax(np.where(const,-1,err)))
            out['full_cohort']=dict(max_abs_error_constant_t=float(max(err[const])),min_t_constant=float(min(t[const])),
                    max_t_constant=float(max(t[const])),max_abs_error_nonconstant_t=float(err[i]),
                    nonconstant_t_error_gt_1e_minus_10=int(sum((err>1.e-10)&~const)))
            if err[i]>0:out['full_cohort']['largest_difference_variable']=dict(gene=str(x['symbols'][i]),t=float(t[i]),
                    t_archived=float(ref.statistic.iloc[i]),signal_range=float(span[i]),se=float(se[i]))
    return out
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,default=ROOT/'input')
    p.add_argument('--output',type=Path)
    args=p.parse_args()
    checks=audit(args.input)
    file=args.output or ROOT/('numeric_check_numpy_'+np.__version__+'.json')
    file.write_text(json.dumps(checks,indent=2),encoding='utf8')
    print(checks['full_cohort'])

