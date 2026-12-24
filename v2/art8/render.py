"""Figure 8. Run python render.py with Arial and the environment specified in export.json."""
from pathlib import Path
import hashlib, json, platform
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,font_manager as fm
import numpy as np, pandas as pd, PIL
from PIL import Image
root=Path(__file__).resolve().parent
out=root/'output'
out.mkdir(exist_ok=True)
hashfile=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
src=json.loads((root/'sources.json').read_text('utf8'))
def data(k):
 p=root/'inputs'/(k+'.tsv')
 assert src[k]['sha256']==hashfile(p)
 return pd.read_csv(p,sep='\t')
def paired(name,index):
 a,b=[data(name+k).query("run=='Full'").set_index(index) for k in ('','_qc')]
 assert a.index.is_unique and set(a.index)==set(b.index)
 return a,b.loc[a.index]
sc=data('score')
axp=data('axis').set_index('axis')
g=data('genes')
cl,cq=paired('classes','module_class')
t,tq=paired('terms','term')
assert len(cl)==8 and len(t)==30 and len(g)==24 and len(sc)==12
assert set(t.query('fdr_qvalue<0.05').index)==set(tq.query('fdr_qvalue<0.05').index)
orig=data('fits').iloc[0];qc=data('fits_qc').iloc[0]
assert qc.genes_q_lt_0_05==orig.genes_q_lt_0_05==0
navy='#19344A'; dark='#1D303D'; blue='#2D699D'; orange='#B94F1B';teal='#00786C';purple='#7653A4';gray='#65798B';light='#E9EFF3'
mpl.rcParams.update({'font.family':'Arial','font.size':8,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','axes.labelcolor':dark,'text.color':dark,'xtick.color':dark,'ytick.color':dark,'axes.linewidth':.55,'axes.edgecolor':gray,'axes.spines.right':False,'axes.spines.top':False,'xtick.labelsize':7.5,'ytick.labelsize':7.7,'xtick.major.size':2.4,'ytick.major.size':0,'axes.labelsize':8})
font=fm.findfont('Arial',fallback_to_default=False)
fig=plt.figure(figsize=(7.46,9.6))
def head(x,y,letter,title):
 fig.text(x,y,letter,fontsize=12,weight='bold',color=navy,va='center')
 fig.text(x+.038,y,title,fontsize=9.5,weight='bold',color=navy,va='center')
def key(x,y,m,c,s):
 fig.add_artist(plt.Line2D([x],[y],transform=fig.transFigure,marker=m,c=c,markeredgewidth=0,ms=5))
 fig.text(x+.012,y,s,va='center',fontsize=7.7,color=dark)
def base(ax):
 ax.grid(axis='x',color=light,lw=.6)
 ax.spines['left'].set_visible(False)
 ax.set_axisbelow(True)
 ax.axvline(0,c=gray,lw=.7)
def dual(ax,xx,qq,y):
 for i,(a,b) in enumerate(zip(xx,qq)):
  ax.plot([a,b],[y[i]-.115,y[i]+.115],color='#96A7B4',lw=1.1,zorder=2)
 ax.scatter(xx,y-.115,c=purple,marker='D',s=17,edgecolor='white',lw=.35,zorder=4)
 ax.scatter(qq,y+.115,c=teal,marker='o',s=19,edgecolor='white',lw=.35,zorder=4)
head(.008,.979,'A','Participant scores')
head(.464,.979,'B','Clinical response classes')
key(.078,.947,'o',blue,'Control (6)');key(.236,.947,'s',orange,'MGD (6)')
key(.539,.947,'D',purple,'Original ranking');key(.766,.947,'o',teal,'Constants excluded')
a=fig.add_axes([.08,.732,.339,.185])
a.set(ylim=(-.53,.545),xlim=(-.52,1.52),xticks=[0,1],xticklabels=['Defense','Epithelial fate'],yticks=np.arange(-.4,.41,.2),ylabel='Sample score')
a.grid(axis='y',color=light,lw=.6);a.set_axisbelow(True);a.axhline(0,c=gray,lw=.65)
for i,col in enumerate(['defense_axis','epithelial_fate_axis']):
 a.text(i,.497,'P = %.3f'%axp.loc[col,'OLS_two_sided_pvalue'],ha='center',fontsize=7.6,va='center')
 for j,(color,marker) in enumerate([(blue,'o'),(orange,'s')]):
  v=np.sort(sc.loc[sc.MGD==j,col])
  x=i+(j-.5)*.335
  a.scatter(x+np.array([-.06,.055,-.086,.086,-.033,.036]),v,c=color,marker=marker,edgecolor='white',lw=.5,s=19,zorder=3)
  a.hlines(v.mean(),x-.135,x+.135,lw=1.2,color=color,zorder=2)
a=fig.add_axes([.675,.732,.3,.185])
ids=['innate_neuroimmune','interferon_positive_control','adaptive_immune','lipid_metabolism','secretion_proteostasis_ER','epithelial_barrier_wound','mitochondrial_oxidative','sensory_neuron_injury']
lab=['Innate defense','Interferon','Adaptive immunity','Lipid metabolism','Secretion / ER','Barrier / wound repair','Mitochondrial','Sensory injury']
base(a);ys=np.arange(8)
a.set(yticks=ys,yticklabels=lab,ylim=(7.53,-.53),xlim=(-1.28,2.15),xticks=[-1,0,1,2],xlabel='Median NES')
dual(a,cl.loc[ids].median_NES,cq.loc[ids].median_NES,ys)
head(.008,.647,'C','Pathway enrichment in human MGD')
key(.501,.647,'D',purple,'Original ranking');key(.732,.647,'o',teal,'Constants excluded')
a=fig.add_axes([.364,.374,.376,.238])
base(a);ys=np.arange(12)
sub=t.loc[t.NES.abs().nlargest(12).index].sort_values('NES',ascending=False)
lab=['Oxidative phosphorylation','Interferon α response','Interferon γ response','Fatty acid metabolism','Wound healing','Sensory perception of pain','Fatty acid β-oxidation','Inflammatory response','Neuronal apoptosis','ER to Golgi transport','Epithelial to mesenchymal transition','Response to ER stress']
assert all(s.lower() in term.lower() for s,term in zip(['oxid','alpha','gamma','fatty','wound','sensory','beta','inflam','neuron','golgi','mesenchymal','stress'],sub.index))
a.set(yticks=ys,yticklabels=lab,ylim=(11.55,-.55),xlim=(-2.2,2.52),xticks=[-2,-1,0,1,2],xlabel='Normalized enrichment score (NES)')
a.axhspan(-.49,3.49,color='#EAF5F3',zorder=-1)
dual(a,sub.NES,tq.loc[sub.index].NES,ys)
for x,dat,label,col in [(1.176,sub,'Original q',purple),(1.487,tq.loc[sub.index],'Filtered q',teal)]:
 a.text(x,-.95,label,transform=a.get_yaxis_transform(),ha='center',va='center',fontsize=7.8,color=col,weight='bold')
 for i,q in enumerate(dat.fdr_qvalue):
  a.text(x,i,'<0.001' if q<.001 else '%.3f'%q,transform=a.get_yaxis_transform(),ha='center',va='center',color=col if q<.05 else dark,weight='bold' if q<.05 else 'normal',fontsize=7.8)
head(.008,.296,'D','Gene differences after adjustment for age and sex')
fig.text(.981,.296,'0 of 19 593 genes at BH q < 0.05',ha='right',va='center',fontsize=8,color=navy)
for col,left,tks,lim,title,k in [(blue,.13,[-8,-6,-4,-2,0],(-8.05,.15),'Lower in MGD','negative'),(orange,.632,[0,2,4,6,8],(-.15,8.05),'Higher in MGD','positive')]:
 a=fig.add_axes([left,.063,.34,.19])
 subset=g[g.direction==k].sort_values('statistic',ascending=k=='negative')
 assert len(subset)==12
 base(a)
 a.set(yticks=ys,yticklabels=subset.gene,ylim=(11.6,-.6),xlim=lim,xticks=tks,xlabel='Disease coefficient t statistic')
 a.set_title(title,color=col,weight='bold',fontsize=8.2,pad=5)
 a.hlines(ys,0,subset.statistic,color=col,lw=1.1)
 a.scatter(subset.statistic,ys,c=col,s=12,zorder=5)
 for w in a.get_yticklabels():w.set_fontstyle('italic')
fig.canvas.draw()
for obj in fig.findobj(mpl.text.Text):
 if obj.get_text() and obj.get_visible() and obj.get_alpha()!=0:
  box=obj.get_window_extent(fig.canvas.get_renderer())
  if box.width and box.height and box.x0>0 and box.y0>0 and box.x1>fig.bbox.width+1: raise RuntimeError(obj.get_text())
for s in ['pdf','svg','png']: fig.savefig(out/('Figure_8.'+s),dpi=600,facecolor='white')
with Image.open(out/'Figure_8.png') as im:
 x=im.convert('RGB');x.save(out/'Figure_8.tiff',compression='tiff_lzw',dpi=(600,600))
 x.thumbnail((1180,1420));x.save(root/'preview.png')
(root/'export.json').write_text(json.dumps({'Python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'Matplotlib':mpl.__version__,'Pillow':PIL.__version__,'font':Path(font).name,'font_sha256':hashfile(Path(font)),'files':{p.name:hashfile(p) for p in out.glob('Figure_8.*')}},indent=2),'utf8')
