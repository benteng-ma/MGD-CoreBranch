"""Regenerate Figure S7 from archived GSE288952 null and summary tables.
Pass the source Supplementary_Results_04.zip once, or use the included inputs.
"""
import sys, platform, json, csv, zipfile, hashlib
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import findfont
import numpy as np
from matplotlib.ticker import MaxNLocator
base=Path(__file__).resolve().parent
inputs=base/'S7_inputs'
inputs.mkdir(exist_ok=True)
def read(tag):
    name='GSE288952_KROX20_AXIS_PERMUTATION_'+tag+'_V3_2026-09-01.tsv'
    if len(sys.argv)>1:
        with zipfile.ZipFile(sys.argv[1]) as z:
            (inputs/name).write_bytes(z.read('derived_tables/tables_v3/'+name))
    with (inputs/name).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))
data=read('NULL')
summ={x['metric']:x for x in read('SUMMARY')}
assert len(data)==8000
font='Arial'
findfont(font,fallback_to_default=False)
mpl.rcParams.update({'font.family':font,'font.size':8,'pdf.fonttype':42,'svg.fonttype':'path','axes.linewidth':0.7,'xtick.labelsize':7.45,'ytick.labelsize':7.45,'axes.spines.right':False,'axes.spines.top':False,'axes.labelcolor':'#222222','text.color':'#222222'})
fig,axs=plt.subplots(1,3,figsize=(7.2,2.7))
fig.subplots_adjust(left=.082,right=.977,top=.754,bottom=.19,wspace=.415)
for j,(ax,title,k) in enumerate(zip(axs,['Both axes','Defense','Epithelial fate'],['joint_energy','defense_energy','fate_energy'])):
    vals=[float(x[k]) for x in data]
    stat=float(summ[k]['observed_statistic'])
    p=float(summ[k]['exact_pvalue'])
    assert abs(sum(v >= stat-1e-12 for v in vals)/8000-p)<1e-12
    ax.hist(vals,bins=35,color='#98b8d1',edgecolor='white',lw=.25)
    ax.axvline(stat,color='#bc412f',lw=1.4)
    ax.set_title(f'{title}\nExact P = {p:.3f}',fontsize=8.6,pad=7)
    ax.text(-.265,1.176,'ABC'[j],transform=ax.transAxes,fontweight='bold',fontsize=11,va='center')
    ax.set_xlabel('Sum of squared differences',labelpad=4)
    ax.tick_params(length=3,pad=2.2)
    if not j: ax.set_ylabel('Number of allocations',labelpad=5)
    ax.xaxis.set_major_locator(MaxNLocator(4))
    ax.yaxis.set_major_locator(MaxNLocator(4,integer=True))
for ext in ['pdf','png','svg','tiff']:
    opts={'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}
    fig.savefig(base/('Figure_S7.'+ext),dpi=600,facecolor='white',**opts)
plt.close(fig)
meta={'figure':'Figure S7','data_driven':True,'inputs':'Archived GSE288952 permutations and observed summaries. All 8,000 assignments, 35 bins per panel. No new random draws.','font':font,'output_dpi':600,'python':platform.python_version(),'matplotlib':mpl.__version__,'numpy':np.__version__,'sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted([*inputs.glob('*.tsv'),*base.glob('Figure_S7.*')])}}
(base/'S7_environment.json').write_text(json.dumps(meta,indent=2),encoding='utf-8')

