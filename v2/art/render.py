"""Reproduce Figures 9 and S8 from the packaged TSVs. No model is fit here."""
from pathlib import Path
import hashlib, json, platform, sys, argparse
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, font_manager, colors, patches
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
import PIL
from PIL import Image

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'output'
SRC = ROOT / 'inputs'
OUT.mkdir(exist_ok=True)
font_path = font_manager.findfont('Arial', fallback_to_default=False)
ink = '#172D3B'
grey = '#536976'
grid = '#D9E1E5'
blue, gold, purple, teal = '#306B99', '#C36327', '#7650A1', '#007A70'
families = ['UVB', 'Hsd3b6_loss', 'aging', 'Awat2_loss']
names = {'aging':'Aging','Awat2_loss':'Awat2 loss','Hsd3b6_loss':'Hsd3b6 loss','UVB':'WT UVB'}
pal = dict(zip(families,[purple,gold,'#596D7B','#BE454D']))
cls = ['innate_neuroimmune', 'interferon_positive_control', 'adaptive_immune',
       'lipid_metabolism', 'secretion_proteostasis_ER', 'epithelial_barrier_wound',
       'mitochondrial_oxidative', 'sensory_neuron_injury']
labels=['Innate immunity','Interferon','Adaptive immunity','Lipid metabolism',
        'Secretion / ER','Barrier / wound','Mitochondrial','Sensory / injury']
runs=['Full']+[k+str(i) for k in 'CM' for i in range(1,7)]
c_rank=colors.ListedColormap(['#EDF3F6','#B9D1E0','#6C99B6','#285774'])
c_freq=colors.LinearSegmentedColormap.from_list('draws',['#F0F5F7','#B5D0DF','#568AA9','#174864'])
c_nes=colors.LinearSegmentedColormap.from_list('directions',['#20588C','#80AED2','#F8F7F5','#F1A367','#AB451E'])
mpl.rcParams.update({'font.family':'Arial', 'font.size':8.6,'font.weight':'normal','text.color':ink,
    'axes.labelcolor':ink,'axes.labelsize':8.7,'xtick.color':ink,'ytick.color':ink,
    'xtick.labelsize':8,'ytick.labelsize':8,'axes.linewidth':.7,
    'axes.edgecolor':grey,'axes.spines.top':False,'axes.spines.right':False,
    'xtick.major.size':2.7,'ytick.major.size':2.7,'pdf.fonttype':42,'ps.fonttype':42,
    'svg.fonttype':'none','svg.hashsalt':'MGD-2026-sensitivity','savefig.facecolor':'white'})

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def read(fn):
    return pd.read_csv(SRC/(fn+'.tsv'),sep='\t',keep_default_na=False)
def load_inputs():
    global dist,ranks,mat,loo,clinical,transition,totals,independent,omissions,freqmax
    records=json.loads((ROOT/'sources.json').read_text(encoding='utf-8'))
    for row in records:
        f=SRC/row['filename']
        if sha(f)!=row['sha256']:
            raise ValueError('Source hash mismatch: '+str(f))
    pairs=read('MGD_PRIMARY_PROFILE_PAIRWISE_V3_2026-09-01')
    dist=pairs.loc[pairs.family_2=='clinical_MGD'].set_index('family_1').loc[families,['euclidean_distance_2axis','euclidean_distance_8class']]
    ranks=dist.rank().astype(int)
    assert ranks.loc['UVB'].to_list()==[1,4]
    profiles=read('MGD_DUAL_AXIS_CLASS_PROFILES_V3_2026-09-01')
    mat=profiles.pivot(index='module_class',columns='profile_label',values='class_effect').loc[cls,['UVB','clinical_MGD']]
    independent=read('two_axis_resample_ranks').set_index('family').loc[families]
    assert (independent.resamples==10000).all() and independent.rank_1_count.sum()==10000
    omissions=read('class_omission_ranks').pivot(index='omitted_class',columns='family',values='rank_7class').loc[cls,families]
    assert (omissions.UVB==4).sum()==5
    rr=read('loo_ranks')
    assert set(rr.run)==set(runs)
    loo=np.column_stack([rr.loc[rr.family==model].set_index('run').loc[runs,['rank_2axis','rank_8class']].to_numpy(dtype=float) for model in families])
    assert np.array_equal(loo[0],ranks.to_numpy().ravel()) and np.array_equal(np.sort(loo[:,::2],axis=1),np.tile([1,2,3,4],(len(runs),1)))
    assert np.array_equal(np.sort(loo[:,1::2],axis=1),np.tile([1,2,3,4],(len(runs),1)))
    clinical=read('loo_classes').pivot(index='module_class',columns='run',values='median_NES').loc[cls,runs]
    assert np.allclose(clinical.Full,mat['clinical_MGD'],atol=1e-8,rtol=1e-8)
    tt=read('transitions')
    totals=read('summary').set_index('family')
    transition={}
    for model in families:
        t=tt.loc[tt.family==model].pivot(index='rank_2axis',columns='rank_8class',values='count').loc[[1,2,3,4],[1,2,3,4]]
        n=int(totals.loc[model,'iterations'])
        assert n==10000 and np.isfinite(t).all().all() and t.to_numpy().sum()<=n
        assert t.iloc[0,3]==totals.loc[model,'first_to_fourth']
        if int(totals.loc[model,'invalid'])+int(totals.loc[model,'tied_2axis'])+int(totals.loc[model,'tied_8class'])==0:
            assert t.to_numpy().sum()==n
        transition[model]=t.to_numpy()
    freqmax=5*np.ceil(max(transition[m].max() for m in families)/100/5)
    print('Verified all inputs and observed ranks. Heatmap limits, in percent:',0,freqmax)
def head(fig,x,y,letter,topic,fs=9.5):
    fig.text(x,y,letter,weight='bold',fontsize=13.5,va='center')
    fig.text(x+.037,y,topic,weight='bold',fontsize=fs,va='center')
def unframe(a):
    a.spines[:].set_visible(False)
    a.tick_params(length=0,pad=4)
def textcol(cm, norm, value):
    rgb=np.array(cm(norm(float(value)))[:3])
    luminance=(np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4)*np.array([.2126,.7152,.0722])).sum()
    return 'white' if luminance<.18 else '#050E17' if luminance<.286 else ink
def draw_grid(a,data,cm,norm,lw=.78):
    nr,nc=data.shape
    a.pcolormesh(np.arange(nc+1)-.5,np.arange(nr+1)-.5,data,cmap=cm,norm=norm,edgecolors='white',lw=lw)
    a.set(xlim=(-.5,nc-.5),ylim=(nr-.5,-.5))
    unframe(a)
def finish(fig,tag,preview=False):
    base=OUT/f'Figure_{tag}'
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    for a in fig.findobj(mpl.text.Text):
        if a.get_visible() and a.get_text():
            b=a.get_window_extent(renderer)
            if b.x0<-.5 or b.y0<-.5 or b.x1>fig.bbox.x1+.5 or b.y1>fig.bbox.y1+.5:
                raise ValueError(f'Off canvas: {a.get_text()} at {b}')
    if preview:
        fig.savefig(ROOT/f'preview_{tag}.png',dpi=178)
        plt.close(fig)
        return
    fig.savefig(base.with_suffix('.pdf'),metadata={'CreationDate':None,'ModDate':None})
    fig.savefig(base.with_suffix('.svg'),metadata={'Date':None})
    fig.savefig(base.with_suffix('.png'),dpi=600)
    plt.close(fig)
    with Image.open(base.with_suffix('.png')) as img:
        rgb=img.convert('RGB')
    rgb.save(base.with_suffix('.png'),dpi=(600,600))
    rgb.save(base.with_suffix('.tiff'),compression='tiff_lzw',dpi=(600,600))
    rgb.thumbnail((1450,1520),Image.Resampling.LANCZOS)
    rgb.save(ROOT/f'preview_{tag}.png')
def transition_panel(fig,pos,model,main=False):
    a=fig.add_axes(pos)
    n=totals.loc[model,'iterations']
    raw=transition[model]
    rates=100*raw/n
    norm=colors.Normalize(0,freqmax)
    draw_grid(a,rates,c_freq,norm,lw=1.15 if main else .9)
    a.set(xticks=range(4),yticks=range(4),xticklabels=[1,2,3,4],yticklabels=[1,2,3,4])
    a.tick_params(pad=3,labelsize=8.2 if main else 7.9)
    a.xaxis.tick_top()
    a.xaxis.set_label_position('top')
    a.set_xlabel('Rank across eight classes',fontsize=8.5 if main else 8.1,labelpad=4)
    a.set_ylabel('Rank on two axes',fontsize=8.5 if main else 8.1,labelpad=5 if main else 3)
    for (i,j),count in np.ndenumerate(raw):
        col=textcol(c_freq,norm,rates[i,j])
        a.text(j,i-.15,f'{count:,}',ha='center',va='center',fontsize=9.1 if main else 7.8,color=col,weight='bold')
        a.text(j,i+.16,f'{rates[i,j]:.2f}%',ha='center',va='center',fontsize=8.0 if main else 7.2,color=col)
    if main:
        a.add_patch(patches.Rectangle((2.526,-.475),.948,.950,fill=False,ec='#B74D17',lw=1.6,zorder=6))
        a.text(1.5,3.88,f'First to fourth in {raw[0,3]:,} of {n:,} draws ({rates[0,3]:.2f}%)',
               ha='center',va='center',fontsize=8.4,weight='bold',color='#9F4518')
    return a

def figure9(preview):
    fig=plt.figure(figsize=(7.36,7.10),dpi=155)
    head(fig,.012,.970,'A','Distance to clinical MGD')
    head(fig,.495,.970,'B','Median enrichment score')
    head(fig,.012,.495,'C','Ranks after omitting one participant')
    head(fig,.526,.495,'D','WT UVB ranks in shared term draws')
    a=fig.add_axes([.019,.607,.436,.255])
    a.set(xlim=(0,1),ylim=(4.45,.55))
    a.axis('off')
    a.text(.04,.19,'Two axes',ha='left',va='center',weight='bold',fontsize=8.8)
    a.text(.96,.19,'Eight classes',ha='right',va='center',weight='bold',fontsize=8.8)
    axl,axr=.375,.625
    for f in families:
        left,right=ranks.loc[f]
        col=pal[f]
        emphasis='bold' if f=='UVB' else 'normal'
        a.plot([axl,axr],[left,right],color=col,lw=2.0 if f=='UVB' else 1.1,zorder=2,solid_capstyle='round')
        for k,(x,y) in enumerate([(axl,left),(axr,right)]):
            a.scatter(x,y,s=150,c=col,zorder=3,lw=0)
            a.text(x,y,str(y),color='white',ha='center',va='center',weight='bold',fontsize=8,zorder=5)
            tx=.326 if k==0 else .674
            ha='right' if k==0 else 'left'
            a.text(tx,y-.10,names[f],ha=ha,va='bottom',fontsize=8.3,color=col,weight=emphasis)
            a.text(tx,y+.02,f'{dist.loc[f,dist.columns[k]]:.3f}',ha=ha,va='top',fontsize=8.15,weight=emphasis,color=col)
    a.text(.50,5.02,'Rank 1 indicates the shortest distance.',ha='center',va='center',fontsize=8.1,color=grey)
    b=fig.add_axes([.633,.574,.228,.319])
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
    c=fig.add_axes([.063,.068,.427,.317])
    draw_grid(c,loo,c_rank,colors.Normalize(.5,4.5))
    c.set(yticks=range(13),yticklabels=runs,xticks=range(8),xticklabels=['Two','Eight']*4)
    c.xaxis.tick_top()
    c.tick_params(axis='x',pad=3,labelsize=7.5)
    for j,m in enumerate(families):
        c.text(2*j+.5,-2.55,names[m],ha='center',va='center',weight='bold',fontsize=8.1,color=pal[m])
        c.plot([2*j-.43,2*j+1.43],[-1.91,-1.91],color=pal[m],lw=1.25,clip_on=False)
    for tick in c.get_yticklabels()[:1]:
        tick.set_weight('bold')
    for k in [1.5,3.5,5.5]:c.axvline(k,lw=2.35,c='white')
    for k in [.5,6.5]:c.axhline(k,lw=2,c='white')
    for (i,j),v in np.ndenumerate(loo):
        c.text(j,i,str(int(v)),ha='center',va='center',weight='bold',fontsize=8.1,color='white' if v==4 else ink)
    c.text(3.5,13.69,'C1–C6, controls      M1–M6, MGD cases',ha='center',va='center',color=grey,fontsize=8.1)
    transition_panel(fig,[.609,.068,.362,.317],'UVB',True)
    finish(fig,9,preview)

def figureS8(preview):
    fig=plt.figure(figsize=(7.36,8.30),dpi=155)
    head(fig,.012,.970,'A','Nearest on two axes')
    head(fig,.494,.970,'B','Rank after omitting one class')
    head(fig,.012,.650,'C','Clinical scores after omitting one participant')
    a=fig.add_axes([.135,.750,.296,.159])
    a.set(xlim=(0,40),ylim=(3.57,-.57),xticks=[0,10,20,30,40],yticks=range(4),
          yticklabels=[names[f] for f in families],xlabel='Share of independent term draws (%)')
    a.set_axisbelow(True)
    a.grid(axis='x',color=grid,lw=.55)
    a.tick_params(axis='y',length=0,pad=5)
    vals=independent.nearest_2axis_fraction*100
    a.barh(range(4),vals,color=[pal[f] for f in families],height=.59)
    for y,val in enumerate(vals):
        a.text(val-.80,y,f'{val:.2f}%',color='white',fontsize=7.7,weight='bold',ha='right',va='center')
    b=fig.add_axes([.632,.737,.350,.187])
    draw_grid(b,omissions.to_numpy(),c_rank,colors.Normalize(.5,4.5))
    for (i,j),val in np.ndenumerate(omissions.to_numpy()):
        b.text(j,i,f'{int(val)}',ha='center',va='center',weight='bold',fontsize=8.2,color='white' if val==4 else ink)
    b.set(yticks=range(8),yticklabels=labels,xticks=range(4))
    b.set_xticklabels([names[f].replace(' loss','\nloss') for f in families],fontsize=7.8)
    b.tick_params(axis='y',labelsize=7.9)
    c=fig.add_axes([.162,.394,.820,.183])
    vals=clinical.to_numpy()
    vmax=max(2.0,np.ceil(np.abs(vals).max()*2)/2)
    norm=colors.Normalize(-vmax,vmax)
    draw_grid(c,vals,c_nes,norm)
    c.set(yticks=range(8),yticklabels=labels,xticks=range(13),xticklabels=runs)
    c.xaxis.tick_top()
    c.tick_params(axis='y',labelsize=7.9)
    c.get_xticklabels()[0].set_weight('bold')
    for k in [.5,6.5]:c.axvline(k,c='white',lw=2.3)
    for j,tag in enumerate(['Control omitted','MGD case omitted']):
        c.text(3.5+j*6,-2.15,tag,ha='center',va='center',color=grey,fontsize=8.1,weight='bold')
        c.plot([.57+6*j,6.43+6*j],[-1.57,-1.57],lw=1,color=grey,clip_on=False)
    for (i,j),v in np.ndenumerate(vals):
        c.text(j,i,f'{v:+.2f}'.replace('-','−'),ha='center',va='center',weight='bold' if j==0 else 'normal',
               color=textcol(c_nes,norm,v),fontsize=7.6)
    cb=fig.add_axes([.774,.647,.208,.0112])
    fig.text(.759,.6526,'Median NES',ha='right',va='center',color=ink,fontsize=8.2)
    cb.imshow(np.linspace(-vmax,vmax,512)[None,:],cmap=c_nes,aspect='auto',extent=(-vmax,vmax,0,1))
    cb.set(yticks=[],xticks=[-vmax,0,vmax],xticklabels=[f'−{vmax:g}','0',f'+{vmax:g}'])
    cb.spines[:].set_visible(False)
    cb.tick_params(axis='x',labelsize=7.2,length=1.8,pad=1.5)
    for i,m in enumerate(families[1:]):
        x=.012+.333*i
        head(fig,x,.343,chr(68+i),names[m],fs=9.25)
        transition_panel(fig,[x+.064,.049,.234,.219],m)
    finish(fig,'S8',preview)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description='Plot manuscript sensitivity figures from frozen tables.')
    parser.add_argument('--preview',action='store_true',help='Draw only quick PNG previews.')
    args=parser.parse_args()
    load_inputs()
    figure9(args.preview)
    figureS8(args.preview)
    if not args.preview:
        info={'python':sys.version.split()[0],'platform':platform.system(),
            'font':Path(font_path).name,'font_sha256':sha(Path(font_path)),
            'versions':{m.__name__:m.__version__ for m in (mpl,PIL,np,pd)},
            'script_sha256':sha(Path(__file__)),'input_manifest_sha256':sha(ROOT/'sources.json'),
            'joint_percent_color_range':[0,float(freqmax)],
            'outputs':{p.name:sha(p) for p in sorted(OUT.glob('Figure_*'))}}
        (ROOT/'export.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf-8')

