"""Summarize all leave-one-out fits in both analyses and check internal consistency."""
from pathlib import Path
import argparse
import pandas as pd
import numpy as np
HERE=Path(__file__).resolve().parent

def summarise(folder):
    def read(stem):return pd.read_csv(folder/('loo_'+stem+'.tsv'),sep='\t',keep_default_na=False)
    fits=read('fits'); t=read('terms'); c=read('classes'); r=read('ranks')
    assert (len(fits),len(t),len(c),len(r))==(13,390,104,52)
    assert list(fits.run)==['Full']+['C'+str(i) for i in range(1,7)]+['M'+str(i) for i in range(1,7)]
    assert all(fits.genes.eq(19593)) and all(fits.terms.eq(30))
    assert (r.groupby('run').size()==4).all()
    assert (r.groupby('run').rank_2axis.sum()==10).all() and (r.groupby('run').rank_8class.sum()==10).all()
    assert np.max(abs((16-16*r.cosine_8class)-r.distance_8class**2))<1e-10
    assert np.max(np.abs(t.groupby(['run','module_class']).NES.median()-c.set_index(['run','module_class']).median_NES))<1e-12
    summary=[]
    for model,d in r.groupby('family',sort=False):
        baseline=d[d.run.eq('Full')].iloc[0]
        for group,h in [('All',d[d.run.ne('Full')]),('Control',d[d.omitted_group.eq('Control')]),('MGD',d[d.omitted_group.eq('MGD')])]:
            a=h.rank_2axis; b=h.rank_8class
            summary.append(dict(family=model,omissions=group,n=len(h),first_two=int(sum(a==1)),last_eight=int(sum(b==4)),first_two_last_eight=int(sum((a==1)&(b==4))),same_pair_as_full=int(sum((a==baseline.rank_2axis)&(b==baseline.rank_8class))),first_eight=int(sum(b==1)),min_two=a.min(),max_two=a.max(),min_eight=b.min(),max_eight=b.max()))
    scores=[]
    for k,d in c.groupby('module_class'):
        baseline=d[d.run.eq('Full')].median_NES.iloc[0]
        h=d[d.run.ne('Full')].median_NES
        scores.append(dict(module_class=k,full_median_NES=baseline,n=len(h),positive=int(sum(h>0)),negative=int(sum(h<0)),same_sign_as_full=int(sum(np.sign(h)==np.sign(baseline))),min_median_NES=min(h),max_median_NES=max(h)))
    for name,rows in [('rank_summary',summary),('class_summary',scores)]:
        pd.DataFrame(rows).to_csv(folder/('loo_'+name+'.tsv'),sep='\t',index=False,lineterminator='\n')
    print(folder.name, '\n',r[r.family.eq('UVB')][['run','rank_2axis','rank_8class']].to_string(index=False))
    print(pd.DataFrame(summary).query("omissions=='All'").to_string(index=False))
    print(pd.DataFrame(scores).round(4).to_string(index=False))
    print(fits[['run','genes_q_lt_0_05','min_gene_q','constant_genes','min_constant_t','max_constant_t']].round(6).to_string(index=False))
    print('Full cohort terms with FDR q < 0.05',t.loc[t.run.eq('Full')&t.fdr_qvalue.lt(.05),['term','NES','fdr_qvalue']].to_string(index=False))
if __name__=='__main__':
    pars=argparse.ArgumentParser()
    pars.add_argument('folders',nargs='*',type=Path,default=[HERE/'results',HERE/'qc'])
    for directory in pars.parse_args().folders:summarise(directory)

