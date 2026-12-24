"""Reproduce Supplementary Figure S9 from six frozen sources."""
from pathlib import Path
import hashlib, json, platform, sys, argparse
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, font_manager
from matplotlib.lines import Line2D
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
purple, teal = '#7650A1', '#007A70'
original = '#436889'
families = ['UVB', 'Hsd3b6_loss', 'aging', 'Awat2_loss']
names = ['WT UVB','Hsd3b6 loss','Aging','Awat2 loss']
cls = ['innate_neuroimmune', 'interferon_positive_control', 'adaptive_immune',
       'lipid_metabolism', 'secretion_proteostasis_ER', 'epithelial_barrier_wound',
       'mitochondrial_oxidative', 'sensory_neuron_injury']
labels=['Innate immunity','Interferon','Adaptive immunity','Lipid metabolism',
        'Secretion / ER','Barrier / wound','Mitochondrial','Sensory / injury']
runs=['Full']+[k+str(i) for k in 'CM' for i in range(1,7)]
mpl.rcParams.update({'font.family':'Arial', 'font.size':8.6,'font.weight':'normal','text.color':ink,
    'axes.labelcolor':ink,'axes.labelsize':8.7,'xtick.color':ink,'ytick.color':ink,
    'xtick.labelsize':8,'ytick.labelsize':8,'axes.linewidth':.7,
    'axes.edgecolor':grey,'axes.spines.top':False,'axes.spines.right':False,
    'xtick.major.size':2.7,'ytick.major.size':2.7,'pdf.fonttype':42,'ps.fonttype':42,
    'svg.fonttype':'none','svg.hashsalt':'MGD-2026-constant-check','savefig.facecolor':'white'})
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def read(stem):
    return pd.read_csv(SRC/(stem+'.tsv'),sep='\t',keep_default_na=False)
def load_data():
    global clinical,uvb,metrics,terms
    for row in json.loads((ROOT/'sources.json').read_text(encoding='utf8')):
        f=SRC/row['filename']
        if sha(f)!=row['sha256']:
            raise ValueError('Input checksum mismatch: '+str(f))
    clinical=read('clinical_filtered').pivot(index='module_class',columns='run',values='median_NES').loc[cls,runs]
    uvb=read('uvb_reference').pivot(index='module_class',columns='profile_label',values='class_effect').loc[cls,'UVB']
    assert clinical.shape==(8,13) and np.isfinite(clinical.to_numpy()).all()
    metrics=[];terms=[];retained=set()
    for style in ['original','filtered']:
        frame=read('matched_'+style).set_index('family').loc[families]
        assert (frame.iterations==10000).all()
        assert (frame[['invalid','tied_2axis','tied_8class']]==0).all().all()
        measures=frame[['nearest_2axis','farthest_8class','first_to_fourth']].div(frame.iterations,axis=0)*100
        assert abs(measures.iloc[:,0].sum()-100)<1e-8 and abs(measures.iloc[:,1].sum()-100)<1e-8
        assert (measures.first_to_fourth<=measures.iloc[:,:2].min(axis=1)).all()
        metrics.append(measures.to_numpy())
        tt=read('clinical_'+style+'_terms')
        t=tt.loc[tt.run=='Full'].set_index('term')
        assert len(t)==t.index.nunique()==30
        retained.update(t.index[t.fdr_qvalue<.05])
        terms.append(t)
    assert set(terms[0].index)==set(terms[1].index)
    assert len(retained)==4 and all((t.loc[list(retained),'fdr_qvalue']<.05).all() for t in terms)
    order=terms[0].loc[sorted(retained)].sort_values('NES',ascending=False).index
    terms=[t.loc[order] for t in terms]

def head(fig,y,letter,topic):
    fig.text(.012,y,letter,weight='bold',fontsize=13.5,va='center')
    fig.text(.049,y,topic,weight='bold',fontsize=9.5,va='center')
def key(fig,items,y):
    handles=[Line2D([0],[0],marker=marker,ms=ms,mfc=fc,mec=ec,mew=.7,lw=0,label=txt) for marker,ms,fc,ec,txt in items]
    fig.legend(handles=handles,loc='center right',bbox_to_anchor=(.987,y),ncol=len(handles),borderaxespad=0,
               frameon=False,columnspacing=1.1,handlelength=.92,handletextpad=.36,fontsize=8.1)
def swarm(values,step_x,step_y):
    # Both reference markers are placed first. Only the y offset varies.
    xs=np.array(values)*step_x
    radii=[3.8,3.8]+[1.92]*12
    rr=np.array(radii)
    for width in [.94]:
        placed=[]
        order=[0,1]+list(np.argsort(xs[2:])+2)
        for pos in order:
            compatible=False
            tries=[0]+[s*j/4 for j in range(1,48) for s in [1,-1]]
            close=abs(xs[0]-xs[1])<7.8
            if close and pos<2:tries=[-8.9,8.9][pos:pos+1]
            for y in tries:
                if abs(y)+rr[pos]*width>step_y*(.655 if close else .498):continue
                if all((xs[pos]-xs[prev])**2+(y-yp)**2>((rr[pos]+rr[prev])*width+.15)**2 for prev,yp in placed):
                    placed.append((pos,y));compatible=True;break
            if not compatible:break
        if len(placed)==14:
            return np.array([v for i,v in sorted(placed)])/step_y,width
    raise ValueError('Insufficient space for individual omissions.')
def class_panel(fig):
    head(fig,.966,'A','Clinical scores after filtering')
    key(fig,[('o',3.8,'#B5CFDD','#668699','One omission'),('D',5.6,teal,teal,'Full cohort'),('s',5.6,purple,purple,'WT UVB')],.966)
    pos=[.158,.625,.647,.279]
    a=fig.add_axes(pos)
    xs=(-1.4,2.6);ys=(7.98,-.5)
    row=np.r_[np.arange(7),7.30]
    a.set(xlim=xs,ylim=ys,xticks=np.arange(-1,2.6,.5),yticks=row,yticklabels=labels,xlabel='Median normalized enrichment score')
    a.set_xticklabels(['−1','−0.5','0','0.5','1','1.5','2','2.5'])
    a.set_axisbelow(True)
    a.tick_params(axis='y',length=0,pad=4,labelsize=8.2)
    a.spines['left'].set_visible(False)
    a.axvline(0,c=grey,lw=.95,zorder=1)
    step_x=fig.get_figwidth()*pos[2]*72/(xs[1]-xs[0])
    step_y=fig.get_figheight()*pos[3]*72/(ys[0]-ys[1])
    for i in range(8):
        a.plot(xs,[row[i],row[i]],c=grid,lw=.52,zorder=0)
        vals=np.r_[clinical.iloc[i,0],uvb.iloc[i],clinical.iloc[i,1:].to_numpy()]
        assert vals.min()>xs[0] and vals.max()<xs[1]
        offsets,k=swarm(vals,step_x,step_y)
        a.scatter(vals[2:],row[i]+offsets[2:],marker='o',s=10.7*k*k,fc='#B5CFDD',ec='#668699',lw=.45,zorder=2)
        for j,(marker,color) in enumerate([('D',teal),('s',purple)]):
            a.scatter(vals[j],row[i]+offsets[j],marker=marker,s=30*k*k,c=color,ec='white',lw=.5,zorder=3)
    for j,(column,color,lab) in enumerate([(clinical.Full,teal,'Full'),(uvb,purple,'WT UVB')]):
        xx=1.077+j*.134
        a.text(xx,-.95,lab,ha='center',va='center',fontsize=8.2,weight='bold',color=color,transform=a.get_yaxis_transform())
        for y,v in enumerate(column):
            a.text(xx,row[y],f'{v:+.2f}'.replace('-','−'),ha='center',va='center',fontsize=8.3,color=color,transform=a.get_yaxis_transform())
def rank_panel(fig):
    head(fig,.543,'B','Model ranks across 10,000 shared draws')
    key(fig,[('s',5.6,original,original,'Original'),('s',5.6,teal,teal,'Filtered')],.543)
    for i,title in enumerate(['First on two axes','Fourth across eight classes','First to fourth in one draw']):
        x=.135+.292*i
        a=fig.add_axes([x,.339,.196,.143])
        a.set(ylim=(3.50,-.50),xlim=(0,100),xticks=[0,50,100],xticklabels=['0','50','100%'],yticks=range(4),yticklabels=names if i==0 else ['']*4)
        a.tick_params(axis='y',length=0,pad=5,labelsize=8.25)
        a.tick_params(axis='x',pad=2,labelsize=7.8)
        a.spines[:].set_visible(False)
        a.set_axisbelow(True)
        a.grid(axis='x',color=grid,lw=.6)
        for y in [.5,1.5,2.5]:
            a.plot([0,135],[y,y],c=grid,lw=.4,clip_on=False)
        a.text(.68,1.135,title,ha='center',va='center',weight='bold',fontsize=8.3,transform=a.transAxes)
        for j,col in enumerate([original,teal]):
            yy=np.arange(4)+(j-.5)*.378
            vals=metrics[j][:,i]
            a.barh(yy,vals,color=col,height=.269)
            for y,v in zip(yy,vals):
                a.text(135,y,f'{v:.2f}%',ha='right',va='center',color=col,fontsize=8.1)
def terms_panel(fig):
    head(fig,.268,'C','Clinical pathways with FDR q < 0.05')
    key(fig,[('o',5.7,'white',original,'Original'),('D',5.6,teal,teal,'Filtered')],.268)
    lab=['Oxidative phosphorylation','Interferon-α response','Interferon-γ response','Fatty acid metabolism']
    assert list(terms[0].index)==['Oxidative Phosphorylation','Interferon Alpha Response','Interferon Gamma Response','Fatty Acid Metabolism']
    a=fig.add_axes([.222,.071,.347,.133])
    a.set(xlim=(1.47,2.39),ylim=(3.5,-.5),xticks=[1.5,1.7,1.9,2.1,2.3],
          yticks=range(4),yticklabels=lab,xlabel='Normalized enrichment score')
    a.tick_params(axis='y',length=0,pad=4,labelsize=8.2)
    a.spines['left'].set_visible(False)
    a.set_axisbelow(True)
    for i in range(4):
        a.axhline(i,c=grid,lw=.53)
        a.plot([terms[j].iloc[i].NES for j in range(2)],[i,i],c=grey,lw=1.05,zorder=1)
    for j,(col,mark,txt) in enumerate([(original,'o','Original'),(teal,'D','Filtered')]):
        arr=terms[j]
        a.scatter(arr.NES,np.arange(4),marker=mark,s=29,fc='white' if j==0 else col,ec=col if j==0 else 'white',lw=1.1 if j==0 else .42,zorder=3)
        cx=1.335+.557*j
        a.text(cx,-1.62,txt,ha='center',va='center',weight='bold',color=col,fontsize=8.5,transform=a.get_yaxis_transform())
        a.plot([cx-.25,cx+.25],[-1.24,-1.24],lw=.95,c=col,transform=a.get_yaxis_transform(),clip_on=False)
        for k,(lab,field) in enumerate([('NES','NES'),('FDR q','fdr_qvalue')]):
            xx=cx+(k-.5)*.256
            a.text(xx,-.85,lab,ha='center',va='center',fontsize=8.05,color=col,weight='bold',transform=a.get_yaxis_transform())
            for i,v in enumerate(arr[field]):
                s=f'{v:.2f}' if k==0 else '<0.001' if v<.001 else f'{v:.3f}'
                a.text(xx,i,s,ha='center',va='center',fontsize=8.3,color=col,transform=a.get_yaxis_transform())
def finish(fig,preview):
    base=OUT/'Figure_S9'
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    for a in fig.findobj(mpl.text.Text):
        if a.get_visible() and a.get_text():
            b=a.get_window_extent(renderer)
            if b.x0<-.5 or b.y0<-.5 or b.x1>fig.bbox.x1+.5 or b.y1>fig.bbox.y1+.5:
                raise ValueError(f'Off canvas: {a.get_text()} at {b}')
    if preview:
        fig.savefig(ROOT/'preview_S9.png',dpi=178)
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
    rgb.save(ROOT/'preview_S9.png')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--preview',action='store_true')
    args=parser.parse_args()
    load_data()
    fig=plt.figure(figsize=(7.36,8.3),dpi=155)
    class_panel(fig);rank_panel(fig);terms_panel(fig)
    finish(fig,args.preview)
    if not args.preview:
        info={'python':sys.version.split()[0],'platform':platform.system(),
              'font':Path(font_path).name,'font_sha256':sha(Path(font_path)),
              'versions':{m.__name__:m.__version__ for m in (mpl,PIL,np,pd)},
              'script_sha256':sha(Path(__file__)),'input_manifest_sha256':sha(ROOT/'sources.json'),
              'outputs':{p.name:sha(p) for p in sorted(OUT.glob('Figure_S9.*'))}}
        (ROOT/'export.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf-8')

