"""Reproduce main figures 4 and 9 from the bundled aggregate tables.

Invoke python render.py from any directory. See README.md for inputs.
"""
from pathlib import Path
import platform
import hashlib
import json
import sys
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, colors, patches
from matplotlib.lines import Line2D
import PIL
from PIL import Image

ROOT = Path(__file__).resolve().parent
SRC = ROOT / 'inputs'
OUT = ROOT / 'output'
OUT.mkdir(exist_ok=True)
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def table(key):
    return pd.read_csv(SRC / ('MGD_' + key + '_V3_2026-09-01.tsv'), sep='\t')

def check_sources():
    for f in json.loads((ROOT/'sources.json').read_text(encoding='utf-8'))['files']:
        p = SRC / Path(f['archive_entry']).name
        if sha(p) != f['sha256']:
            raise ValueError('Source hash mismatch: ' + p.name)

font_path = font_manager.findfont('Arial', fallback_to_default=False)
ink = '#172D3B'
grey = '#536976'
grid = '#D9E1E5'
blue, gold, purple, teal = '#306B99', '#C36327', '#7650A1', '#007A70'
families = ['aging', 'Awat2_loss', 'Hsd3b6_loss', 'UVB', 'clinical_MGD']
names = ['Aging', 'Awat2 loss', 'Hsd3b6 loss', 'WT UVB', 'Clinical MGD']
pal = ['#596D7B', '#BE454D', gold, purple, teal]
cls = ['innate_neuroimmune', 'interferon_positive_control', 'adaptive_immune',
       'lipid_metabolism', 'secretion_proteostasis_ER', 'epithelial_barrier_wound',
       'mitochondrial_oxidative', 'sensory_neuron_injury']
mpl.rcParams.update({'font.family':'Arial', 'font.size':8.6, 'text.color':ink,
    'axes.labelcolor':ink,'axes.labelsize':9,'xtick.color':ink,'ytick.color':ink,
    'xtick.labelsize':8,'ytick.labelsize':8,'axes.linewidth':.7,
    'axes.edgecolor':grey,'axes.spines.top':False,'axes.spines.right':False,
    'xtick.major.size':2.7,'ytick.major.size':2.7,'pdf.fonttype':42,'ps.fonttype':42,
    'svg.fonttype':'none','svg.hashsalt':'MGD-v3','savefig.facecolor':'white'})

def head(fig,x,y,letter,topic):
    fig.text(x,y,letter,weight='bold',fontsize=13.5,va='center')
    fig.text(x+.037,y,topic,weight='bold',fontsize=9.5,va='center')

def done(fig,k):
    base = OUT / f'Figure_{k}'
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for a in fig.findobj(mpl.text.Text):
        if a.get_visible() and a.get_text():
            b=a.get_window_extent(renderer)
            if b.x0<-.5 or b.y0<-.5 or b.x1>fig.bbox.x1+.5 or b.y1>fig.bbox.y1+.5:
                raise ValueError(f'Off canvas: {a.get_text()} at {b}')
    fig.savefig(base.with_suffix('.pdf'),metadata={'CreationDate':None,'ModDate':None})
    fig.savefig(base.with_suffix('.svg'),metadata={'Date':None})
    fig.savefig(base.with_suffix('.png'),dpi=600)
    plt.close(fig)
    with Image.open(base.with_suffix('.png')) as img:
        rgb=img.convert('RGB')
    rgb.save(base.with_suffix('.png'),dpi=(600,600))
    rgb.save(base.with_suffix('.tiff'),compression='tiff_lzw',dpi=(600,600))
    rgb.thumbnail((1350,1350),Image.Resampling.LANCZOS)
    rgb.save(ROOT/f'preview_{k}.png')

def figure4():
    fig=plt.figure(figsize=(7.36,6.72),dpi=140)
    head(fig,.012,.967,'A','Response coordinates')
    head(fig,.513,.967,'B','Eight-class cosine similarity')
    head(fig,.012,.440,'C','Pathway resampling')
    head(fig,.513,.440,'D','Influence of each context')
    xy=table('DUAL_AXIS_COORDINATES').set_index('profile_label')
    draws=table('PRIMARY_AXIS_BOOTSTRAP_COORDINATES')
    pair=table('PRIMARY_PROFILE_PAIRWISE')
    gates=table('PRIMARY_BOOTSTRAP_GATE_SUMMARY').iloc[0]
    loo=table('PRIMARY_LOO_INFLUENCE').set_index('omitted_family').loc[families]
    a=fig.add_axes([.100,.575,.384,.342])
    a.set(xlim=(-1.40,2.03),ylim=(-1.04,1.05),xticks=np.arange(-1,2.1,.5),
          yticks=np.arange(-1,1.1,.5),xlabel='Defense prominence',ylabel='Epithelial fate prominence')
    a.axhline(0,color=grid,lw=.8,zorder=-1)
    a.axvline(0,color=grid,lw=.8,zorder=-1)
    offsets=[(-7,-12),(0,-19),(-16,17),(14,19),(41,-5)]
    aligns=['right','center','right','left','left']
    for i,f in enumerate(families):
        g=draws.loc[draws.profile_label==f,['defense_axis','epithelial_fate_axis']].values
        assert g.shape==(10000,2)
        x,y=xy.loc[f,['defense_axis','epithelial_fate_axis']].astype(float)
        eig,vec=np.linalg.eigh(np.cov(g.T))
        ang=np.degrees(np.arctan2(vec[1,1],vec[0,1]))
        w,h=2*np.sqrt(eig[::-1]*2.279)
        a.add_patch(patches.Ellipse(np.median(g,axis=0),w,h,angle=ang,
            edgecolor=colors.to_rgba(pal[i],.48),facecolor=colors.to_rgba(pal[i],.07),lw=.65,zorder=0))
        low,high=np.quantile(g,[.025,.975],axis=0)
        a.errorbar(x,y,xerr=[[x-low[0]],[high[0]-x]],yerr=[[y-low[1]],[high[1]-y]],
                   color=pal[i],fmt='none',capsize=1.9,lw=.85,capthick=.85,zorder=1)
        a.scatter(x,y,s=34,c=pal[i],marker=['o','s','^','D','o'][i],ec='white',lw=.65,zorder=3)
        a.annotate(names[i],xy=(x,y),xytext=offsets[i],textcoords='offset points',ha=aligns[i],
                   va='center',color=pal[i],fontsize=8,weight='bold',zorder=4,
                   bbox=dict(fc='white',ec='none',alpha=.92,pad=.75),
                   arrowprops=dict(arrowstyle='-',lw=.7,color=pal[i],shrinkA=1,shrinkB=4))
    b=fig.add_axes([.634,.583,.348,.334])
    cosine=np.eye(5)
    for r in pair.itertuples(index=False):
        i,j=families.index(r.family_1),families.index(r.family_2)
        cosine[i,j]=cosine[j,i]=r.cosine_similarity_8class
    cmap=colors.LinearSegmentedColormap.from_list('corr',['#225C99','#FAFAF9','#BB4C22'])
    b.pcolormesh(np.arange(6)-.5,np.arange(6)-.5,cosine,cmap=cmap,vmin=-1,vmax=1,
                 edgecolors='white',lw=1)
    for (i,j),x in np.ndenumerate(cosine):
        b.text(j,i,f'{x:.2f}'.replace('-','−'),ha='center',va='center',fontsize=8.35,
               color='white' if abs(x)>.68 else ink)
    b.set(ylim=(4.5,-.5),yticks=np.arange(5),yticklabels=names,xticks=np.arange(5))
    b.set_xticklabels(['Aging','Awat2\nloss','Hsd3b6\nloss','WT\nUVB','Clinical\nMGD'],fontsize=7.7)
    b.spines[:].set_visible(False)
    b.tick_params(length=0,pad=3)
    c=fig.add_axes([.100,.101,.384,.280])
    v=gates[['recurrence_pass_fraction','branch_pass_fraction','occupancy_pass_fraction',
             'all_three_pass_fraction']].to_numpy(dtype=float)*100
    c.set_axisbelow(True)
    c.set(ylim=(0,115),xlim=(-.55,3.55),ylabel='Resamples meeting criterion (%)',
          yticks=np.arange(0,101,20),xticks=range(4))
    c.set_xticklabels(['Innate\nrecurrence','Mixed\ndirections','Fate axis\nspan','All three\ncriteria'],fontsize=7.9)
    c.tick_params(axis='x',length=0,pad=5)
    c.grid(axis='y',color=grid,lw=.45)
    c.bar(np.arange(4),v,width=.68,color=[blue,gold,teal,grey],zorder=2)
    c.axhline(80,color=ink,linewidth=.95,ls=(0,(4,2.5)),zorder=3)
    for j,y in enumerate(v):
        c.text(j,y-8.2 if j!=2 else 69,f'{y:.2f}%',ha='center',va='center',
               color='white',weight='bold',fontsize=7.55)
    c.legend(handles=[Line2D([0],[0],lw=.95,color=ink,ls=(0,(4,2.5)),label='80% reference')],
             loc='lower left',bbox_to_anchor=(-.005,1.00),frameon=False,fontsize=8.2,borderaxespad=0)
    d=fig.add_axes([.634,.101,.348,.280])
    d.set_axisbelow(True)
    d.set(xlim=(0,105),ylim=(4.60,-.60),yticks=np.arange(5),yticklabels=names,xticks=np.arange(0,101,20),
          xlabel='Retained after omission (%)')
    d.tick_params(axis='y',length=0,pad=5)
    d.grid(axis='x',color=grid,lw=.45)
    for k,(field,color,lab) in enumerate([('convex_hull_area_retained_fraction',blue,'Hull area'),
                                        ('fate_span_retained_fraction',gold,'Fate span')]):
        vals=loo[field].to_numpy()*100
        yy=np.arange(5)+(k-.5)*.36
        d.barh(yy,vals,height=.32,color=color,label=lab,zorder=2)
        for y,x in zip(yy,vals):
            d.text(x-1.9,y,f'{x:.1f}',ha='right',va='center',fontsize=7,weight='bold',color='white')
    d.legend(ncol=2,loc='lower left',bbox_to_anchor=(0,1),frameon=False,fontsize=8.2,
             handlelength=1.4,handletextpad=.5,columnspacing=1.3,borderaxespad=0)
    done(fig,4)

def figure9():
    fig=plt.figure(figsize=(7.36,6.60),dpi=140)
    head(fig,.012,.967,'A','Distance to clinical MGD')
    head(fig,.474,.967,'B','Median enrichment score')
    head(fig,.012,.452,'C','Nearest model on two axes')
    head(fig,.474,.452,'D','Rank after omitting one class')
    pair=table('PRIMARY_PROFILE_PAIRWISE')
    p=pair.loc[pair.family_2=='clinical_MGD'].set_index('family_1')
    r=p[['euclidean_distance_2axis','euclidean_distance_8class']].rank().astype(int)
    assert (r.loc['UVB'].to_list()==[1,4])
    a=fig.add_axes([.017,.578,.434,.275])
    a.set(xlim=(0,1),ylim=(4.45,.55))
    a.axis('off')
    a.text(.04,.19,'Two axes',ha='left',va='center',weight='bold',fontsize=8.8)
    a.text(.96,.19,'Eight classes',ha='right',va='center',weight='bold',fontsize=8.8)
    axl,axr=.375,.625
    shades=pal[:4]
    for j,f in enumerate(families[:4]):
        left,right=r.loc[f]
        col=shades[j]
        emphasis='bold' if f=='UVB' else 'normal'
        a.plot([axl,axr],[left,right],color=col,lw=2.0 if j==3 else 1.1,zorder=2,
            solid_capstyle='round')
        for k,(x,y) in enumerate([(axl,left),(axr,right)]):
            a.scatter(x,y,s=150,c=col,zorder=3,lw=0)
            a.text(x,y,str(y),color='white',ha='center',va='center',weight='bold',fontsize=8,zorder=5)
            tx=.326 if k==0 else .674
            ha='right' if k==0 else 'left'
            a.text(tx,y-.10,names[j],ha=ha,va='bottom',fontsize=8.3,color=col,weight=emphasis)
            a.text(tx,y+.02,f'{p.loc[f,r.columns[k]]:.3f}',ha=ha,va='top',fontsize=8.15,weight=emphasis,color=col)
    a.text(.50,5.02,'Rank 1 indicates the shortest distance.',ha='center',va='center',fontsize=8.1,color=grey)
    labels=['Innate immunity','Interferon','Adaptive immunity','Lipid metabolism',
            'Secretion / ER','Barrier / wound','Mitochondrial','Sensory / injury']
    profiles=table('DUAL_AXIS_CLASS_PROFILES')
    mat=profiles.pivot(index='module_class',columns='profile_label',values='class_effect').loc[cls,['UVB','clinical_MGD']]
    b=fig.add_axes([.626,.548,.235,.345])
    b.set(ylim=(7.55,-.55),xlim=(-1.2,2.05),xticks=[-1,0,1,2],yticks=range(8),
          yticklabels=labels,xlabel='Median NES')
    b.tick_params(axis='y',length=0,pad=5,labelsize=7.9)
    b.spines['left'].set_visible(False)
    b.axvline(0,lw=.85,color=grey,zorder=1)
    yy=np.arange(8)
    for i in range(8):
        b.plot([-1.2,2.05],[i,i],color=grid,lw=.5,zorder=0)
        b.plot(mat.iloc[i,:],[i-.16,i+.16],lw=1.1,zorder=2,c='#97A9B4')
    for j,(context,mark,color,lab) in enumerate([('UVB','D',purple,'UVB'),('clinical_MGD','o',teal,'MGD')]):
        b.scatter(mat[context],yy+(j-.5)*.32,s=26,marker=mark,c=color,zorder=3,ec='white',lw=.5)
        xp=1.15+j*.285
        b.text(xp,-.99,lab,ha='center',va='center',weight='bold',color=color,
               fontsize=7.7,transform=b.get_yaxis_transform())
        for i,v in enumerate(mat[context]):
            b.text(xp,i,f'{v:+.2f}'.replace('-','−'),ha='center',va='center',color=color,
                fontsize=7.6,transform=b.get_yaxis_transform())
    b.legend(handles=[Line2D([0],[0],marker=m,ms=5.2,mfc=c,mec='none',lw=0,label=s) for m,c,s in
             [('D',purple,'WT UVB'),('o',teal,'Clinical MGD')]],loc='center',
             bbox_to_anchor=(.35,1.055),ncol=2,borderaxespad=0,frameon=False,columnspacing=1,
             handlelength=.9,handletextpad=.3,fontsize=7.8)
    order=r.iloc[:,0].sort_values().index
    counts=pd.read_csv(SRC/'two_axis_resample_ranks.tsv',sep='\t').set_index('family').loc[order]
    assert (counts.resamples==10000).all() and counts.rank_1_count.sum()==10000
    c=fig.add_axes([.134,.105,.299,.275])
    c.set(xlim=(0,40),ylim=(3.57,-.57),xticks=[0,10,20,30,40],yticks=range(4),
          yticklabels=[names[families.index(f)] for f in order],xlabel='Share of term resamples (%)')
    c.set_axisbelow(True)
    c.grid(axis='x',color=grid,lw=.55)
    c.tick_params(axis='y',length=0,pad=5)
    vals=counts.nearest_2axis_fraction*100
    c.barh(range(4),vals,color=[shades[families.index(f)] for f in order],height=.57)
    for y,val in enumerate(vals):
        c.text(val-.80,y,f'{val:.2f}%',color='white',fontsize=7.7,weight='bold',ha='right',va='center')
    d=fig.add_axes([.626,.094,.36,.301])
    ranks=pd.read_csv(SRC/'class_omission_ranks.tsv',sep='\t').pivot(
        index='omitted_class',columns='family',values='rank_7class').loc[cls,order]
    assert (ranks.UVB==4).sum()==5
    cm=colors.ListedColormap(['#EDF3F6','#B9D1E0','#6C99B6','#285774'])
    d.pcolormesh(np.arange(5)-.5,np.arange(9)-.5,ranks,cmap=cm,vmin=.5,vmax=4.5,
                 edgecolors='white',lw=.95)
    for (i,j),val in np.ndenumerate(ranks.to_numpy()):
        d.text(j,i,f'{val:d}',ha='center',va='center',weight='bold',fontsize=8.6,
               color='white' if val==4 else ink)
    d.set(ylim=(7.5,-.5),yticks=range(8),yticklabels=labels,xticks=range(4))
    d.set_xticklabels([names[families.index(f)].replace(' loss','\nloss') for f in order],fontsize=7.9)
    d.spines[:].set_visible(False)
    d.tick_params(length=0,pad=4)
    d.tick_params(axis='y',labelsize=7.9)
    done(fig,9)

if __name__=='__main__':
    check_sources()
    figure4()
    figure9()
    info={'python':sys.version.split()[0],'platform':platform.system(),
          'font':Path(font_path).name,'font_sha256':sha(Path(font_path)),
          'versions':{m.__name__:m.__version__ for m in (mpl,PIL,np,pd)},
          'script_sha256':sha(Path(__file__)),
          'outputs':{p.name:sha(p) for p in sorted(OUT.glob('Figure_*'))}}
    (ROOT/'export.json').write_text(json.dumps(info,indent=2),encoding='utf-8')
