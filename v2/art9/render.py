"""Plot Figure 9 and the graphical abstract from deposited summaries. No fitting."""
from pathlib import Path
import hashlib, json, platform, sys
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, font_manager as fm, colors, patches
import PIL
from PIL import Image

ROOT = Path(__file__).resolve().parent
OUT, INPUT = ROOT / 'output', ROOT / 'inputs'
OUT.mkdir(exist_ok=True)
ink, grey, grid = '#172D3B', '#536976', '#D9E1E5'
blue, gold, purple, teal = '#306B99', '#C36327', '#7650A1', '#007A70'
rust = '#A84411'
families = ['UVB', 'Hsd3b6_loss', 'aging', 'Awat2_loss']
names = {'aging':'Aging','Awat2_loss':'Awat2 loss','Hsd3b6_loss':'Hsd3b6 loss','UVB':'WT UVB'}
pal = dict(zip(families,[purple,'#B45219','#596D7B','#BE454D']))
classes=['innate_neuroimmune','interferon_positive_control','adaptive_immune',
         'lipid_metabolism','secretion_proteostasis_ER','epithelial_barrier_wound',
         'mitochondrial_oxidative','sensory_neuron_injury']
labels=['Innate immunity','Interferon','Adaptive immunity','Lipid metabolism',
        'Secretion / ER','Barrier / wound','Mitochondrial','Sensory / injury']
runs=['Full']+[k+str(i) for k in 'CM' for i in range(1,7)]
c_rank=['#EDF3F6','#B9D1E0','#6C99B6','#285774']
c_freq=colors.LinearSegmentedColormap.from_list('draws',['#F0F5F7','#B5D0DF','#568AA9','#174864'])
mpl.rcParams.update({'font.family':'Arial','font.size':8.2,'text.color':ink,'pdf.fonttype':42,
                     'ps.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'MGD-BC-2026',
                     'savefig.facecolor':'white','axes.linewidth':0.65})
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def read(n):
    return pd.read_csv(INPUT/(n+'.tsv'),sep='\t',keep_default_na=False)
def num(n):
    return str(int(n)) if n<10000 else f'{n:,}'.replace(',',' ')
def pct(n):
    return f'{(n*100/N):.2f}%'
def verify():
    global dist,ranks,mat,loo,tab,N,freqmax,retained,exceptions,ng,nt
    for row in json.loads((ROOT/'sources.json').read_text(encoding='utf-8')):
        if sha(INPUT/row['filename'])!=row['sha256']:
            raise ValueError('Source hash mismatch: '+row['filename'])
    terms=read('term_classes')
    nt=terms.term.nunique()
    assert nt==30 and set(terms.module_class)==set(classes)
    d=read('MGD_PRIMARY_PROFILE_PAIRWISE_V3_2026-09-01')
    dist=d[d.family_2=='clinical_MGD'].set_index('family_1').loc[families,['euclidean_distance_2axis','euclidean_distance_8class']]
    ranks=dist.rank().astype(int)
    assert ranks.loc['UVB'].to_list()==[1,4]
    c=read('MGD_DUAL_AXIS_CLASS_PROFILES_V3_2026-09-01')
    c=c[c.profile_label.isin(['UVB','clinical_MGD'])]
    assert set(c.effect_scale)=={'median_frozen_term_NES','median_frozen_term_NES_age_sex_corrected'}
    mat=c.pivot(index='module_class',columns='profile_label',values='class_effect').loc[classes,['UVB','clinical_MGD']]
    ref=read('loo_classes').pivot(index='module_class',columns='run',values='median_NES').loc[classes,'Full']
    np.testing.assert_allclose(ref,mat['clinical_MGD'],atol=1e-8)
    rr=read('loo_ranks')
    ng=rr.groupby('omitted_group').run.nunique()
    full=read('loo_fits').set_index('run').loc['Full']
    assert full.n_control==ng.Control==6 and full.n_mgd==ng.MGD==6 and set(rr.run)==set(runs)
    assert full.genes==19593 and full.genes_q_lt_0_05==0 and full.terms==nt
    loo=np.column_stack([rr[rr.family==m].set_index('run').loc[runs,['rank_2axis','rank_8class']].to_numpy(dtype=int) for m in families])
    np.testing.assert_array_equal(loo[0],ranks.to_numpy().ravel())
    for j in range(2):
        np.testing.assert_array_equal(np.sort(loo[:,j::2],axis=1),np.tile([1,2,3,4],(len(runs),1)))
    exceptions=[r for r,z in zip(runs,loo) if not np.array_equal(z[:2],loo[0,:2])]
    retained=len(runs)-1-len(exceptions)
    assert retained==9 and exceptions==['C2','C3','M1']
    tt=read('transitions')
    ss=read('summary').set_index('family').loc['UVB']
    N=int(ss.iterations)
    assert ss.invalid==ss.tied_2axis==ss.tied_8class==0 and N==10000
    tab=tt[tt.family=='UVB'].pivot(index='rank_2axis',columns='rank_8class',values='count').loc[[1,2,3,4],[1,2,3,4]].to_numpy(dtype=int)
    assert tab.sum()==N and tab[0,3]==ss.first_to_fourth==3113
    assert tab[:,3].sum()==ss.farthest_8class==8105 and tab[0,:].sum()==ss.nearest_2axis==3822
    freqmax=5*np.ceil(tt.fraction_all.max()*100/5)
    assert freqmax==35
def begin(width,height):
    global fig,ax,txts
    txts=[]
    fig=plt.figure(figsize=(width/72,height/72),dpi=178)
    ax=fig.add_axes([0,0,1,1],xlim=(0,width),ylim=(height,0))
    ax.axis('off')
def text(x,y,s,size=8.25,col=ink,bold=False,ha='center',angle=0):
    txts.append(ax.text(x,y,str(s),ha=ha,va='center',fontsize=size,color=col,weight='bold' if bold else 'normal',rotation=angle,zorder=8))
def line(x,y,u,v,col=grid,w=.6,z=1):
    ax.plot([x,u],[y,v],lw=w,c=col,zorder=z,solid_capstyle='butt')
def rect(x,y,w,h,c,ec='none',lw=0,z=0):
    ax.add_patch(patches.Rectangle((x,y),w,h,facecolor=c,edgecolor=ec,linewidth=lw,zorder=z))
def symbol(x,y,col,kind='o',size=26):
    ax.scatter(x,y,marker=kind,s=size,fc=col,ec='white',lw=.45,zorder=5)
def label(x,y,l,s):
    text(x,y,l,13.5,ink,True,'left')
    text(x+19,y,s,9.6,ink,True,'left')
def fg(c):
    rgb=np.array(colors.to_rgb(c))
    lum=(np.where(rgb<=.04045,rgb/12.92,((rgb+.055)/1.055)**2.4)*np.array([.2126,.7152,.0722])).sum()
    return 'white' if lum<.18 else '#050E17' if lum<.286 else ink
def save(tag):
    fig.canvas.draw()
    rr=fig.canvas.get_renderer()
    bounds=[]
    for t in txts:
        b=t.get_window_extent(rr)
        if b.x0<-.5 or b.y0<-.5 or b.x1>fig.bbox.x1+.5 or b.y1>fig.bbox.y1+.5:
            raise ValueError(f'Off page: {t.get_text()} {b.bounds}')
        for label2,b2 in bounds:
            if b.overlaps(b2):
                raise ValueError(f'Overlapping text: {label2}, {t.get_text()}')
        bounds.append((t.get_text(),b))
    fig.savefig(ROOT/f'preview_{tag}.png',dpi=196 if tag=='Figure_9' else 268)
    if '--preview' not in sys.argv:
        f=OUT/tag
        fig.savefig(f.with_suffix('.pdf'),metadata={'CreationDate':None,'ModDate':None})
        fig.savefig(f.with_suffix('.svg'),metadata={'Date':None})
        fig.savefig(f.with_suffix('.png'),dpi=600)
        with Image.open(f.with_suffix('.png')) as pic:
            im=pic.convert('RGB')
        im.save(f.with_suffix('.png'),dpi=(600,600))
        im.save(f.with_suffix('.tiff'),dpi=(600,600),compression='tiff_lzw')
        print(tag,im.size)
    plt.close(fig)
def slope(x1,x2,top,step,ga=False):
    rad=5.6 if ga else 6.8
    def ypos(k):
        return top+(k-1)*step
    for f in families[::-1]:
        y1,y2=map(ypos,ranks.loc[f])
        if f=='UVB':
            line(x1,y1,x2,y2,'white',3.7,2)
        line(x1,y1,x2,y2,pal[f] if f=='UVB' or not ga else '#93A5AF',2.0 if f=='UVB' else 1.1,3 if f=='UVB' else 1)
    for f in families:
        isuvb=f=='UVB'
        fc=pal[f] if not ga or isuvb else '#607784'
        for k,(x,sign,align) in enumerate([(x1,-1,'right'),(x2,1,'left')]):
            rank=ranks.loc[f].iloc[k]
            y=ypos(rank)
            ax.add_patch(patches.Circle((x,y),rad,fc=fc,ec='none',zorder=4))
            text(x,y,rank,7.5 if ga else 8.2,'white',True)
            tx=x+sign*(rad+3.6)
            lab='UVB' if ga and isuvb else names[f]
            text(tx,y if ga else y-5.25,lab,7.8 if ga else 8.4,fc if isuvb or not ga else ink,isuvb,align)
            if not ga:
                text(tx,y+5.6,f'{dist.loc[f].iloc[k]:.3f}',8.0,fc,isuvb,align)
def figure9():
    begin(530,506)
    label(5,14,'A','Distance to human MGD')
    label(265,14,'B','Enrichment before standardization')
    label(5,260,'C','Ranks after omitting one participant')
    label(265,260,'D',f'WT UVB ranks in {num(N)} pathway draws')
    # A. Match the same model across the two rank orders.
    text(50,44,'Two axes',8.7,ink,True)
    text(201,44,'Eight classes',8.7,ink,True)
    slope(82,169,73,42)
    text(126,228,'Rank 1 denotes the shortest distance.',8.2,grey)
    # B. Dot plot. The horizontal scale shows median unstandardized NES.
    def xp(v):return 396+32*v
    for j,(title,col,marker) in enumerate([('UVB',purple,'D'),('MGD',teal,'o')]):
        x=480+33*j
        # Column headings match the corresponding marker color.
        text(x,44,title,7.5,col,True)
    symbol(311,43,purple,'D',22)
    text(317,43,'WT UVB',7.9,purple,True,'left')
    symbol(379,43,teal,'o',22)
    text(385,43,'Human MGD',7.9,teal,True,'left')
    line(xp(0),52,xp(0),210,grey,.8,1)
    for i,label_i in enumerate(labels):
        y=61+18.8*i
        text(350,y,label_i,8.0,ink,False,'right')
        line(xp(-1.2),y,xp(2.05),y,grid,.5,-1)
        pair=mat.iloc[i].to_numpy()
        # Offset nearly coincident endpoints so both remain visible.
        offset=2.9 if abs(pair[0]-pair[1])<.22 else 0
        line(xp(pair[0]),y-offset,xp(pair[1]),y+offset,'#92A8B3',1.2,2)
        for j,(col,marker) in enumerate([(purple,'D'),(teal,'o')]):
            symbol(xp(pair[j]),y+(-1 if j==0 else 1)*offset,col,marker)
            text(480+33*j,y,f'{pair[j]:+.2f}'.replace('-','−'),7.95,col)
    line(xp(-1.2),210,xp(2.05),210,grey,.75)
    for k in [-1,0,1,2]:
        line(xp(k),210,xp(k),213,grey,.7)
        text(xp(k),219,str(k).replace('-','−'),7.95)
    text(409,232,'Median NES',8.3)
    # C. Exact ranks for all models and all omissions.
    sx=31.5
    w=26.7
    for j,f in enumerate(families):
        cx=sx+w+j*(2*w+2.8)
        text(cx,281,names[f],8.0,pal[f],True)
        line(cx-w,288,cx+w,288,pal[f],1.2)
        text(cx-w/2,298,'Two',7.7)
        text(cx+w/2,298,'Eight',7.7)
    h=12.25
    for i,run in enumerate(runs):
        y=312+h*i+(3.25 if i>=1 else 0)+(3.25 if i>6 else 0)
        exception=run in exceptions
        text(27,y,run,8.05,purple if exception else ink,i==0 or exception,'right')
        for j,v in enumerate(loo[i]):
            x=sx+w*j+2.8*(j//2)
            c=c_rank[v-1]
            rect(x+.3,y-h/2+.3,w-.6,h-.6,c)
            text(x+w/2,y,v,8.2,fg(c),True)
    text(128,488,f'WT UVB retained ranks 1 and 4 in {retained} of {len(runs)-1} omissions.',8.15,purple,True)
    # D. Interior percentages and both margins all use the same denominator.
    sx=304
    sy=305
    w=43.5
    h=33.8
    text(sx+2*w,281,'Rank across eight classes',8.3)
    text(273,sy+2*h,'Rank on two axes',8.3,angle=90)
    for i in range(5):
        v='All' if i==4 else str(i+1)
        text(sx+(i+.5)*w+(2.5 if i==4 else 0),298,v,8.0,ink,i==4)
        text(295.5,sy+(i+.5)*h+(2.5 if i==4 else 0),v,8.0,ink,i==4)
    vals=np.column_stack([tab,tab.sum(axis=1)])
    vals=np.vstack([vals,vals.sum(axis=0)])
    for (i,j),n in np.ndenumerate(vals):
        x=sx+w*j+(2.5 if j==4 else 0)
        y=sy+h*i+(2.5 if i==4 else 0)
        interior=i!=4 and j!=4
        bg=c_freq(n*100/N/freqmax) if interior else '#EEF0F3'
        tc=fg(bg) if interior else grey
        if (i,j)==(4,3):
            bg,tc='#EDE5F6','#67448F'
        if (i,j)==(4,4):
            bg,tc='white',ink
        rect(x+.6,y+.6,w-1.2,h-1.2,bg)
        if (i,j)==(0,3):
            rect(x+1.0,y+1.0,w-2.0,h-2.0,'none','#D96B1E',1.55,4)
        text(x+w/2,y+h/2-5.6,num(n),8.7,tc,True)
        text(x+w/2,y+h/2+5.5,pct(n) if n<N else '100%',7.65,tc,(i,j) in [(4,3),(0,3)])
    text(394,488,f'First to fourth in {pct(tab[0,3])} of all draws.',8.2,rust,True)
    save('Figure_9')

def graphical():
    # Work at final reading width (13 cm). The exported PDF is vector throughout.
    W=13/2.54*72
    begin(W,204)
    text(5,12,'Human meibomian gland dysfunction (MGD)',10.1,ink,True,'left')
    text(W-5,12,f'{ng.MGD} cases and {ng.Control} surgical controls',8.25,teal,True,'right')
    line(5,24,W-5,24,'#9DB0BC',.75)
    text(88,36,f'Model ranks across {nt} pathways',8.5,ink,True)
    text(276,36,'Median normalized enrichment scores',8.3,ink,True)
    text(36,53,'Two axes',7.95,grey,True)
    text(140,53,'Eight classes',7.95,grey,True)
    line(178,31,178,139,'#CBD7DF',.65)
    slope(63,113,71,20,ga=True)
    idx=[3,0,5,4]
    for j,(name,col) in enumerate([('Rat UVB',purple),('Human',teal)]):
        text(288+52*j,53,name,7.9,col,True)
    for i,(k,name) in enumerate(zip(idx,['Lipid metabolism','Innate immunity','Barrier repair','Secretion'])):
        y=71+20*i
        text(257,y,name,7.95,ink,False,'right')
        for j in range(2):
            v=mat.iloc[k,j]
            x=288+52*j
            bg='#FAEBDD' if v>0 else '#E4EFF8'
            col='#934012' if v>0 else '#20588C'
            rect(x-23,y-8.5,46,17,bg)
            text(x,y,f'{v:+.2f}'.replace('-','−'),8.6,col,True)
    line(5,147,W-5,147,'#9DB0BC',.75)
    text(W/2,159,'UVB ranked closest to human MGD on two axes and last across eight classes',9.0,purple,True)
    text(W/2,176,f'This shift recurred in {retained} of {len(runs)-1} participant omissions and {pct(tab[0,3])} of {num(N)} pathway draws.',7.85,ink)
    text(W/2,191,'No individual human gene met the 5% false discovery rate threshold.',7.85,grey)
    save('Graphical_Abstract')

if __name__=='__main__':
    verify()
    figure9()
    graphical()
    if '--preview' not in sys.argv:
        fonts=[Path(fm.findfont(fm.FontProperties(family='Arial',weight=w),fallback_to_default=False)) for w in ('normal','bold')]
        report=dict(python=platform.python_version(),platform=platform.system(),
            versions={mod.__name__:mod.__version__ for mod in [mpl,PIL,np,pd]},
            fonts={f.name:sha(f) for f in fonts},input_manifest_sha256=sha(ROOT/'sources.json'),
            script_sha256=sha(Path(__file__)),outputs={f.name:sha(f) for f in sorted(OUT.glob('*')) if f.is_file()},
            joint_percent_color_range=[0,int(freqmax)],omissions_retained=retained,
            first_to_fourth=int(tab[0,3]),fourth_8class=int(tab[:,3].sum()),iterations=N,
            bounding_box_check='PASS')
        (ROOT/'export.json').write_text(json.dumps(report,indent=2),encoding='utf-8')

