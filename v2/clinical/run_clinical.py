"""Full-sample replay and 12 participant omissions in GSE17822."""
from pathlib import Path
import argparse, hashlib, json, platform, sys
import numpy as np
import pandas as pd
import scipy
from scipy import stats
import statsmodels
from statsmodels.stats.multitest import multipletests
import gseapy as gp

HERE=Path(__file__).resolve().parent
DEFENSE=['innate_neuroimmune','interferon_positive_control','adaptive_immune']
FATE=['lipid_metabolism','epithelial_barrier_wound','secretion_proteostasis_ER','mitochondrial_oxidative']
FAMILIES=['aging','Awat2_loss','Hsd3b6_loss','UVB']
CLIN='clinical_MGD'
SEED=20260831
def axes(z):
    return pd.DataFrame({'defense_axis':z[DEFENSE].median(axis=1),'epithelial_fate_axis':z[FATE].median(axis=1)})
def fit(x,keep,genesets,classes,constant_qc=False):
    age=x['age'][keep]; a=age-age.mean()
    X=np.column_stack([np.ones(len(age)),x['mgd'][keep],x['male'][keep],a])
    assert np.linalg.matrix_rank(X)==4
    Y=np.asfortranarray(x['signal'][:,keep].T)
    const=np.ptp(Y,axis=0)==0
    inv=np.linalg.pinv(X.T @ X)
    b=inv @ X.T @ Y
    resid=Y-X@b
    df=len(age)-4
    sigma2=np.sum(resid**2,axis=0)/df
    se=np.sqrt(np.maximum(sigma2*inv[1,1],0))
    t=np.divide(b[1],se,out=np.zeros_like(b[1]),where=se>0)
    if constant_qc:t[const]=0.
    p=2*stats.t.sf(np.abs(t),df)
    q=multipletests(p,method='fdr_bh')[1]
    effects=pd.DataFrame(dict(gene=x['symbols'],effect=b[1],se=se,statistic=t,pvalue=p,padj=q))
    effects=effects.sort_values(['statistic','gene'],ascending=[False,True],kind='mergesort')
    assert np.isfinite(effects.drop(columns='gene').to_numpy()).all() and effects.gene.is_unique
    ranks=effects[['gene','statistic']].dropna().copy()
    if constant_qc:
        ranks=ranks.loc[~ranks.gene.isin(x['symbols'][const])].copy()
        assert np.all(p[const]==1.)
    result=gp.prerank(rnk=ranks,gene_sets=genesets,permutation_num=1000,weight=1,min_size=5,max_size=500,
        ascending=False,threads=1,seed=SEED,outdir=None,no_plot=True,verbose=False).res2d.copy()
    result=result.rename(columns={'Term':'term','NOM p-val':'nominal_pvalue','FDR q-val':'fdr_qvalue','Tag %':'tag_fraction'})
    result['module_class']=result['term'].map(classes)
    for col in ['NES','ES','nominal_pvalue','fdr_qvalue']:result[col]=pd.to_numeric(result[col])
    assert len(result)==30 and set(result.term)==set(genesets) and result.module_class.nunique()==8
    assert np.isfinite(result.NES).all()
    return effects,result[['term','module_class','NES','ES','nominal_pvalue','fdr_qvalue','tag_fraction']]
def compare(fixed,gsea):
    v=gsea.groupby('module_class')['NES'].median().reindex(fixed.columns)
    z=(v-v.mean())/v.std(ddof=0)
    profile=fixed.copy()
    profile.loc[CLIN]=z
    coords=axes(profile)
    ranked=pd.DataFrame(index=pd.Index(FAMILIES,name='family'))
    for name,val in [('2axis',coords),('8class',profile)]:
        dist=np.linalg.norm(val.loc[FAMILIES].to_numpy()-val.loc[CLIN].to_numpy(),axis=1)
        ranked['distance_'+name]=dist
        ranked['rank_'+name]=stats.rankdata(dist,method='average')
    ranked['cosine_8class']=fixed.to_numpy()@z.to_numpy()/(np.linalg.norm(fixed.to_numpy(),axis=1)*np.linalg.norm(z.to_numpy()))
    return pd.DataFrame(dict(median_NES=v,within_profile_z=z)).reset_index(),coords.loc[CLIN],ranked.reset_index()
def run(inp,dest,constant_qc=False):
    dest.mkdir(parents=True,exist_ok=True)
    qa=dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,scipy=scipy.__version__,
            statsmodels=statsmodels.__version__,gseapy=gp.__version__,permutations=1000,seed=SEED,constant_qc=constant_qc,maximum_absolute_errors={})
    def saveqa():(dest/'replay_checks.json').write_text(json.dumps(qa,indent=2),encoding='utf8')
    def exact(name,a,b,tolerance=1.e-10):
        diff=float(np.max(np.abs(np.asarray(a,dtype=float)-np.asarray(b,dtype=float))))
        qa['maximum_absolute_errors'][name]=diff
        print(name,diff,flush=True)
        if not (diff<=tolerance):
            saveqa();raise ValueError('Full-sample replay mismatch for '+name)
    meta=json.loads((inp/'source_hashes.json').read_text(encoding='utf8'))
    for k,v in meta['compact_input_sha256'].items():
        assert hashlib.sha256((inp/k).read_bytes()).hexdigest()==v,k
    read=lambda s:pd.read_csv(inp/s,sep='\t',float_precision='round_trip')
    with np.load(inp/'expression.npz',allow_pickle=False) as data:x={k:data[k] for k in data.files}
    assert x['signal'].shape==(19593,12)
    sets={}
    for line in (inp/'frozen.gmt').read_text(encoding='utf8').splitlines():
        fields=line.split('\t'); sets[fields[0]]=[g.strip().upper() for g in fields[2:] if g.strip()]
    classes=read('term_classes.tsv').set_index('term')['module_class'].to_dict()
    reference=read('ref_profiles.tsv')
    ref=reference.pivot(index='profile_label',columns='module_class',values='within_profile_z')
    fixed=ref.loc[FAMILIES]
    reference_axis=read('ref_axes.tsv').set_index('profile_label')
    exact('fixed model axes',axes(fixed),reference_axis.loc[FAMILIES])
    allterms=[];allclass=[];allranks=[];allsummary=[]
    for name in ['Full']+list(x['labels']):
        keep=x['labels']!=name
        grp='None' if name=='Full' else 'Control' if name.startswith('C') else 'MGD'
        print('Computing',name,flush=True)
        effects,gsea=fit(x,keep,sets,classes,constant_qc)
        clinical,coords,ranks=compare(fixed,gsea)
        if name=='Full' and not constant_qc:
            with np.load(inp/'reference.npz',allow_pickle=False) as r:
                table=effects.set_index('gene').loc[r['genes'],r['columns']]
                assert len(table)==len(effects)==19593
                qa['identical_ranked_gene_order']=bool((effects.gene.to_numpy()==r['genes']).all())
                for j,col in enumerate(r['columns']):exact(str(col),table[col],r['measures'][:,j])
            rg=read('ref_gsea.tsv').set_index('term')
            t=gsea.set_index('term').loc[rg.index]
            assert t.module_class.equals(rg.module_class)
            for field in ['ES','NES','nominal_pvalue','fdr_qvalue']:exact(field,t[field],rg[field])
            raw=reference[reference.profile_label.eq(CLIN)].set_index('module_class')
            exact('class medians',clinical.median_NES,raw.loc[clinical.module_class,'class_effect'])
            exact('class Z',clinical.within_profile_z,ref.loc[CLIN])
            exact('clinical axes',coords,reference_axis.loc[CLIN])
            comp=read('ref_ranks.tsv').set_index('family').loc[FAMILIES]
            exact('model distances, ranks and cosine',ranks.set_index('family')[comp.columns],comp)
            qa['baseline_passed']=True;saveqa()
        constant=np.ptp(x['signal'][:,keep],axis=1)==0
        const_stats=effects.loc[effects.gene.isin(x['symbols'][constant]),'statistic']
        ranked_stats=effects.loc[~effects.gene.isin(x['symbols'][constant]),'statistic'] if constant_qc else effects.statistic
        row=dict(run=name,omitted_group=grp,n_control=int((x['mgd'][keep]==0).sum()),n_mgd=int(x['mgd'][keep].sum()),
                 genes=len(effects),genes_q_lt_0_05=int((effects.padj<.05).sum()),min_gene_q=float(effects.padj.min()),
                 constant_genes=int(constant.sum()),min_constant_t=const_stats.min(),max_constant_t=const_stats.max(),
                 ranked_genes=len(ranked_stats),tied_fraction=float(1-ranked_stats.nunique()/len(ranked_stats)),terms=len(gsea),**coords.to_dict())
        allsummary.append(row)
        for coll,df in [(allterms,gsea),(allclass,clinical),(allranks,ranks)]:
            df.insert(0,'omitted_group',grp);df.insert(0,'run',name);coll.append(df)
        print('UVB',ranks.iloc[-1][['rank_2axis','rank_8class']].tolist(),flush=True)
    for fname,arr in [('terms',allterms),('classes',allclass),('ranks',allranks),('fits',allsummary)]:
        df=pd.DataFrame(arr) if fname=='fits' else pd.concat(arr,ignore_index=True)
        df.to_csv(dest/('loo_'+fname+'.tsv'),sep='\t',index=False,lineterminator='\n')
    qa['omissions_complete']=len(allsummary)-1
    saveqa()
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--input',type=Path,default=HERE/'input')
    p.add_argument('--output',type=Path)
    p.add_argument('--constant-qc',action='store_true',help='Set t=0 and P=1 for exact constants, retain all genes in BH, remove constants only from enrichment ranks.')
    opts=p.parse_args()
    run(opts.input,opts.output or HERE/('qc' if opts.constant_qc else 'results'),opts.constant_qc)
