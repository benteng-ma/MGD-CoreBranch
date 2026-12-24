"""Optional rebuild of compact inputs from archived GEO, pathway and profile sources."""
from pathlib import Path
import argparse, csv, gzip, hashlib, json, shutil
import numpy as np
import pandas as pd
from collections import Counter

def prep(phase, tables, comparisons, dest):
    dest.mkdir(parents=True, exist_ok=True)
    raw,meta=phase/'data/raw',phase/'metadata'
    series=raw/'GSE17822/GSE17822_series_matrix.txt.gz'
    annotation=raw/'platform_annotations/GPL6947.annot.gz'
    metadata=meta/'SERIES_MATRIX_SAMPLE_METADATA_LONG_2026-08-25.tsv'
    gmt=meta/'FROZEN_GENE_SETS_V1_2026-08-25.gmt'
    index=meta/'FROZEN_GENE_SET_INDEX_V1_2026-08-25.tsv'
    old_genes=tables/'GSE17822_AGE_SEX_CORRECTED_GENE_EFFECTS_V3_2026-09-01.tsv'
    old_gsea=tables/'GSE17822_AGE_SEX_CORRECTED_FROZEN_GSEA_V3_2026-09-01.tsv'
    old_design=tables/'GSE17822_SAMPLE_AXES_V3_2026-09-01.tsv'
    old_classes=tables/'MGD_DUAL_AXIS_CLASS_PROFILES_V3_2026-09-01.tsv'
    old_axes=tables/'MGD_DUAL_AXIS_COORDINATES_V3_2026-09-01.tsv'
    sources=[series,annotation,metadata,gmt,index,old_design,old_genes,old_gsea,old_classes,old_axes,comparisons]
    hashes=lambda ff:{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in ff}
    with gzip.open(series, 'rt',encoding='utf8',errors='replace') as stream:
        check={}
        for line in stream:
            if line.rstrip()=='!series_matrix_table_begin':break
            if line.startswith('!Sample_'):
                key,*values=next(csv.reader([line],delimiter='\t'))
                if key=='!Sample_characteristics_ch1':
                    key=values[0].split(': ',1)[0]
                    values=[v.split(': ',1)[1] for v in values]
                check[key]=values
        expr=pd.read_csv(stream,sep='\t',comment='!',index_col=0)
    with gzip.open(annotation, 'rt',encoding='utf8',errors='replace') as stream:
        for n,line in enumerate(stream):
            if line.startswith("ID\t"): break
    anno=pd.read_csv(annotation,sep='\t',compression='gzip',skiprows=n,dtype=str)
    symbols=expr.index.to_series().map(anno.drop_duplicates("ID").set_index("ID")["Gene symbol"])
    work=np.log2(expr.astype(float)+1).copy()
    work.index=symbols.fillna("").astype(str).str.strip().str.upper()
    work=work.loc[(work.index!="") & ~work.index.str.contains(r"///|;",regex=True)]
    exp=work.groupby(level=0,sort=True).mean()
    assert exp.shape==(19593,12) and np.isfinite(exp.to_numpy()).all()
    md=pd.read_csv(metadata,sep='\t',dtype=str)
    md=md[md.dataset.eq('GSE17822')]
    def aligned(z):
        return z.drop_duplicates("sample_geo_accession").set_index("sample_geo_accession")["value"].reindex(exp.columns)
    titles=aligned(md[md.field.eq("Sample_title")])
    ages=aligned(md[md.field.eq("Sample_characteristics_ch1") & md.field_occurrence.eq("2")]).str.extract(r"(\d+)")[0].astype(float)
    mgd=titles.str.contains('Diseased',case=False).astype(int)
    male=titles.str.contains(r'\bMale\b',case=False,regex=True).astype(int)
    assert exp.columns.is_unique and check['!Sample_geo_accession']==list(exp.columns)
    assert titles.tolist()==check['!Sample_title'] and ages.tolist()==list(map(float,check['age']))
    assert male.tolist()==[int(x=='Male') for x in check['gender']]
    assert mgd.tolist()==[int(x!='None') for x in check['meibomian gland disease state']]
    old=pd.read_csv(old_design,sep='\t').set_index('sample').loc[exp.columns]
    assert old.MGD.tolist()==mgd.tolist() and old.male.tolist()==male.tolist() and old.age.tolist()==ages.tolist()
    assert sum(mgd)==6 and sum(male)==5
    labels=[];counts=Counter()
    for x in mgd:
        txt='M' if x else 'C'; counts[txt]+=1;labels.append(txt+str(counts[txt]))
    # For redistribution include coded study labels and design variables only.
    np.savez_compressed(dest/'expression.npz',signal=exp.to_numpy(),symbols=np.asarray(exp.index,dtype=str),
                        labels=np.asarray(labels),mgd=mgd.to_numpy(),male=male.to_numpy(),age=ages.to_numpy())
    refs=pd.read_csv(old_genes,sep='\t',keep_default_na=False,float_precision='round_trip')
    cols=['effect','se','statistic','pvalue','padj']
    np.savez_compressed(dest/'reference.npz',genes=np.asarray(refs.gene,dtype=str),measures=refs[cols].to_numpy(),columns=np.asarray(cols))
    def subset(src,filename,cols,eligible=False):
        df=pd.read_csv(src,sep='\t',dtype=str,keep_default_na=False)
        if eligible:df=df.loc[df.profile_label.isin(['aging','Awat2_loss','Hsd3b6_loss','UVB','clinical_MGD'])]
        df[cols].to_csv(dest/filename,sep='\t',index=False,lineterminator='\n')
    subset(old_gsea,'ref_gsea.tsv',['term','module_class','NES','ES','nominal_pvalue','fdr_qvalue'])
    subset(old_classes,'ref_profiles.tsv',['profile_label','module_class','class_effect','within_profile_z'],True)
    subset(old_axes,'ref_axes.tsv',['profile_label','defense_axis','epithelial_fate_axis'],True)
    subset(comparisons,'ref_ranks.tsv',['family','distance_2axis','rank_2axis','distance_8class','rank_8class','cosine_8class'])
    subset(index,'term_classes.tsv',['term','module_class'])
    shutil.copyfile(gmt,dest/'frozen.gmt')
    (dest/'source_hashes.json').write_text(json.dumps({'source_sha256':hashes(sources),'compact_input_sha256':hashes(sorted(f for f in dest.iterdir() if f.name!='source_hashes.json')),'platform_probes':len(expr),'genes':len(exp),'matched_unique_samples':len(exp.columns)},indent=2),encoding='utf8')
    print('Coded sample labels:',labels, 'shape',exp.shape,flush=True)
if __name__=='__main__':
    pars=argparse.ArgumentParser()
    for name in ('phase','tables','comparisons','dest'):pars.add_argument('--'+name,type=Path,required=True)
    prep(**vars(pars.parse_args()))
