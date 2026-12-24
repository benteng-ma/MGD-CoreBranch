"""CBC Figures 1, 2 and 5. Run python render.py in this directory, no network needed."""
from pathlib import Path
import os
os.environ['SOURCE_DATE_EPOCH']='1798070400'
import sys,hashlib,json,platform
import numpy as np
import pandas as pd
import PIL
from PIL import Image
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties,findfont
from matplotlib.colors import LinearSegmentedColormap,Normalize
from matplotlib.ticker import NullFormatter
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
wd=Path(__file__).resolve().parent
ind=wd/'inputs'
out=wd/'output'
out.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
for row in json.loads((wd/'sources.json').read_text('utf8')):
 assert sha(ind/row['input'])==row['sha256'],row['input']
def data(s):
 p=ind/s
 return pd.read_csv(p,sep=',' if s.endswith('.csv') else '\t',float_precision='round_trip')
ink='#172D3B'
gray='#536976'
grid='#D9E1E5'
light='#F1F5F7'
orange='#C36327'
blue='#2C6D9C'
red='#BE454D'
teal='#007A70'
fontfile=Path(findfont(FontProperties(family=['Arial','Liberation Sans','DejaVu Sans'])))
font=FontProperties(fname=fontfile).get_name()
mpl.rcParams.update({'font.family':font,'mathtext.fontset':'custom','mathtext.rm':font,'mathtext.it':font+':italic','mathtext.bf':font+':bold','font.size':8.1,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'xtick.labelsize':8,'ytick.labelsize':8,'axes.edgecolor':gray,'axes.linewidth':.7,'axes.spines.top':False,'axes.spines.right':False,'xtick.major.size':2.6,'ytick.major.size':2.6,'xtick.major.width':.7,'ytick.major.width':.7,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'MGD-CBC-2026','axes.unicode_minus':True,'figure.dpi':120,'legend.frameon':False})
def nfmt(v,fmt='.2f'):return format(v,fmt).replace('-','−')
W=7.36
def canvas(h):
 global fig,H
 H=h
 fig=plt.figure(figsize=(W,H),facecolor='white')
def ax(x,y,w,h):
 return fig.add_axes([x/W,1-(y+h)/H,w/W,h/H])
def tx(x,y,txt,sz=8.1,c=ink,weight='normal',ha='left',**kw):
 return fig.text(x/W,1-y/H,txt,ha=ha,va='center',fontsize=sz,color=c,weight=weight,**kw)
def title(x,y,letter,label):
 tx(x,y,letter,13.3,weight='bold');tx(x+.275,y,label,9.6,weight='bold')
def glyph(x,y,marker,color,sz=5.8,edge=None):
 fig.add_artist(Line2D([x/W],[1-y/H],transform=fig.transFigure,marker=marker,ms=sz,mfc=color,mec=edge or color,mew=.65,ls='none'))
def leg(x,y,label,cl,m='o',sz=5,fs=8,edge=None):
 glyph(x,y,m,cl,sz,edge);tx(x+.094,y,label,fs)
def tidy(a,axis='x',left=False):
 a.spines['left'].set_visible(left)
 a.set_axisbelow(True)
 a.grid(axis=axis,lw=.53,color=grid)
 if not left:a.tick_params(axis='y',length=0,pad=4)
def bands(a,n):
 for i in range(0,n,2):a.axhspan(i-.5,i+.5,color=light,lw=0,zorder=-3)
def export(num,proof=True):
 path=out/f'Figure_{num}'
 fig.canvas.draw()
 rr=fig.canvas.get_renderer()
 fbox=fig.get_window_extent()
 texts=[t for t in fig.findobj(mpl.text.Text) if t.get_visible() and t.get_text() and t.get_window_extent(rr).width>0]
 bad=[]
 for t in texts:
  b=t.get_window_extent(rr)
  p=fig.transFigure.inverted().transform([b.p0,b.p1])
  if np.any(p<-.001) or np.any(p>1.001):
   bad.append((t.get_text(),p.round(3).tolist()))
 print('Fig',num,'outside',bad)
 fig.savefig(wd/f'preview_{num}.png',dpi=155,facecolor='white')
 if proof:return
 assert not bad
 for fmt in ['png','pdf','svg','tiff']:
  kw={}
  if fmt=='tiff':kw['pil_kwargs']={'compression':'tiff_lzw'}
  fig.savefig(path.with_suffix('.'+fmt),dpi=600,facecolor='white',**kw)
 # Preserve the 600-dpi Matplotlib output on opaque white in RGB.
 for fmt in ['png','tiff']:
  p=path.with_suffix('.'+fmt)
  with Image.open(p) as src:im=src.convert('RGB')
  if fmt=='tiff':im.save(p,dpi=(600,600),compression='tiff_lzw')
  else:im.save(p,dpi=(600,600))
 plt.close(fig)
def f1():
 canvas(6.67)
 k=data('formal_K5to20_selection_stats.csv')
 assert list(k.k)==list(range(5,21)) and set(k.local_density_threshold)=={.5}
 assert k.loc[k.silhouette.idxmax(),'k']==8
 title(.035,.144,'A','cNMF rank selection')
 tx(.315,.391,'Local density cutoff 0.5',8,gray)
 for i,tag in enumerate(('silhouette','prediction_error')):
  a=ax(.665,.62+i*1.02,2.39,.85)
  tidy(a,'y',True)
  a.axvline(8,c=gray,lw=.88,ls=(0,(3,2)))
  a.set_xlim(4.65,20.35)
  a.set_xticks([5,8,12,16,20])
  a.plot(k.k,k[tag]/(1 if i==0 else 1e6),color=blue if i==0 else orange,lw=1.35,marker='o' if i==0 else 's',ms=4.1,markeredgecolor='white',mew=.35)
  if i==0:
   a.set_ylim(.73,1.01);a.set_yticks([.75,.85,.95])
   a.set_ylabel('Stability')
   a.tick_params(labelbottom=False)
   a.annotate('0.966',xy=(8,.965913),xytext=(8,0),textcoords='offset points',va='center',ha='left',color=blue,weight='bold')
  else:
   a.set_ylabel('Prediction error\n(millions)')
   a.set_ylim(25.95,28.45);a.set_yticks([26,27,28])
   a.set_xlabel('Number of programs (K)',labelpad=3.1)
 title(3.32,.144,'B','Program usage by epithelial state')
 terms=['Ductal basal','Ductal suprabasal','Ductular','Orifice','Acinar basal','Differentiating meibocyte','Differentiated meibocyte']
 vals=data('formal_K8_mean_usage_by_MG_state.csv').set_index('MG_state').loc[terms].to_numpy()
 assert np.allclose(vals.sum(axis=1),1)
 a=ax(4.74,.43,2.485,2.05)
 cmap=LinearSegmentedColormap.from_list('blues',['#F5F9FC','#ACCFE6','#397EAB','#103D65'])
 h=a.pcolormesh(np.arange(9)-.5,np.arange(8)-.5,vals,cmap=cmap,vmin=0,vmax=.70);a.invert_yaxis()
 for i,row in enumerate(vals):
  j=row.argmax()
  a.text(j,i,nfmt(row[j]),va='center',ha='center',fontsize=7.75,weight='bold',c='white' if row[j]>.41 else ink)
 a.set_xticks(range(8),[f'P{j+1}' for j in range(8)])
 a.set_yticks(range(7),[s.replace(' meibocyte','\nmeibocyte') for s in terms])
 a.tick_params(length=0,pad=3)
 for sp in a.spines.values():sp.set_visible(False)
 for cut in np.arange(.5,7):a.axvline(cut,c='white',lw=.7)
 for cut in np.arange(.5,6):a.axhline(cut,c='white',lw=.7)
 bar=fig.colorbar(h,cax=ax(4.74,2.8,2.485,.085),orientation='horizontal',ticks=[0,.2,.4,.6,.7])
 bar.solids.set_rasterized(False);bar.outline.set_visible(False);bar.ax.tick_params(length=2,pad=1.8)
 tx(4.58,2.853,'Mean fraction',8,gray,ha='right')
 title(.035,3.34,'C','Enrichment of curated terms')
 leg(.37,3.607,'GO biological process',blue)
 leg(2.02,3.607,'Reactome',orange,'s')
 e=data('formal_K8_curated_pathways_with_stats.csv')
 assert e.Program.tolist()==[f'P{i}' for i in range(1,9) for _ in range(2)]
 assert np.allclose(e.neglog10_FDR,-np.log10(e['Adjusted P-value']))
 labels=['RNA polymerase II','GPCR signaling','Cytoplasmic translation','Translation elongation','Integrated stress response','NGF-induced transcription','Axon guidance','Receptor tyrosine kinases','Fiber organization','RHO GTPase cycle','Keratinocyte differentiation','Cornified envelope','Cholesterol biosynthesis','SREBF activation','Fatty acid elongation','Wax and plasmalogen synthesis']
 a=ax(2.20,3.82,1.82,2.27)
 a.set(xscale='log',xlim=(1.38,300),ylim=(15.5,-.5))
 a.set_xticks([2,5,10,50,200],['2','5','10','50','200'])
 a.xaxis.set_minor_formatter(NullFormatter())
 a.set_yticks([])
 for sp in ['left','right','top']:a.spines[sp].set_visible(False)
 for i in range(8):
  top=3.82+2.27*2*i/16
  if i%2==0: fig.add_artist(Rectangle((.028/W,1-(top+2.27*2/16)/H),4.03/W,(2.27*2/16)/H,transform=fig.transFigure,fc=light,ec='none',zorder=-1))
  tx(.078,top+2.27/16,f'P{i+1}',8.15,gray,weight='bold')
 a.patch.set_alpha(0);a.grid(axis='x',color=grid,linewidth=.58)
 for j,row in e.iterrows():
  tx(2.124,3.82+(j+.5)*2.27/16,labels[j],7.9,ha='right')
  go=row.Library.startswith('GO')
  a.plot(row.neglog10_FDR,j,marker='o' if go else 's',markersize=5.45,markerfacecolor=blue if go else orange,mec='white',mew=.5,zorder=3)
 a.set_xlabel('−log$_{10}$(adjusted P), log scale',labelpad=3)
 title(4.24,3.34,'D','Meibocyte program usage')
 leg(4.59,3.607,'8 weeks',blue,'s',5)
 leg(5.485,3.607,'21 months',orange,'s',5)
 leg(6.515,3.607,'R1',ink,'o',5)
 leg(6.935,3.607,'R2',ink,'s',5)
 a=ax(4.92,3.82,2.34,2.27)
 tidy(a,'y',True)
 a.set(xlim=(-.47,1.47),ylim=(.4,.75))
 a.set_yticks([.4,.5,.6,.7]);a.set_ylabel('Fractional usage in matched state')
 a.set_xticks([0,1],['P7\nDifferentiating','P8\nDifferentiated'])
 a.axvline(.5,color=grid,ls='--',lw=.8,zorder=0)
 pool=data('formal_K8_P7_P8_library_age_summary.csv')
 assert len(pool)==8
 for _,row in pool.iterrows():
  age=row.age=='21M'
  r2=row['sample'].endswith('R2')
  x=int(row.Program=='P8')+(.135 if age else -.135)+(.047 if r2 else -.047)
  a.scatter(x,row[f'normalized_{row.Program}_usage'],color=orange if age else blue,s=44,marker='s' if r2 else 'o',edgecolor='white',linewidth=.65,zorder=4)
 tx(6.07,6.544,'Each point represents one pool',7.9,gray,ha='center')
def f2():
 canvas(7.545)
 title(.035,.14,'A','Epithelial composition after Awat2 loss')
 title(4.285,.14,'B','Awat2 KO vs WT3 expression')
 comp=data('Awat2_state_composition.tsv')
 defense=data('Awat2_state_defense.tsv')
 assert len(comp)==6 and len(defense)==24
 assert sum(defense.KO_CPM_above_all_3_WT)==22
 assert (defense.log2FC_KO_vs_WT3>0).sum()==23
 assert np.allclose(comp['KO_pct']-comp.WT3_pct,comp.KO_minus_WT3_pp,atol=.012)
 labels=['Basal duct','Differentiated duct','Defense/stress duct','Cycling MG','Early meibocyte','Lipogenic meibocyte']
 a=ax(1.17,.579,2.38,1.87)
 a.set(xlim=(-.25,35.25),ylim=(5.5,-.5))
 a.set_yticks(range(6),labels)
 a.set_xticks([0,5,10,15,20,25,30,35])
 tidy(a);bands(a,6)
 for j,(key,label,color,m) in enumerate([('WT1','WT1','#ABCCDF','o'),('WT2','WT2','#568CB0','o'),('WT3','WT3','#194F72','o'),('KO','KO',red,'D')]):
  leg(1.216+j*.577,.399,label,color,m,5.2,7.8,edge=gray if j==0 else None)
  a.scatter(comp[key+'_pct'],np.arange(6)+(j-1.5)*.219,s=24 if j!=3 else 27,c=color,marker=m,edgecolors=gray if j==0 else 'white',linewidth=.4,zorder=3)
 for i,val in enumerate(comp['KO_minus_WT3_pp']):
  tx(3.865,.579+1.87*(i+.5)/6,nfmt(val,'+.1f'),8.2,ink,weight='bold',ha='center')
 tx(3.865,.398,'Δ (pp)',8,gray,'bold','center')
 tx(2.34,2.797,'Epithelial state fraction per library (%)',8.3,ha='center')
 b=ax(4.32,.579,2.46,1.87)
 genes=['Cxcl5','Ifitm1','Il1rn','Lcn2']
 v=defense.pivot(index='State',columns='Gene',values='log2FC_KO_vs_WT3').loc[comp['State'],genes].to_numpy()
 vmask=defense.pivot(index='State',columns='Gene',values='KO_CPM_above_all_3_WT').loc[comp['State'],genes].to_numpy()
 cmap=LinearSegmentedColormap.from_list('defense',[(0,'#91BBD6'),(1/5.5,'#F8FAFB'),(.56,'#EDB6AC'),(1,'#A92F3D')])
 h=b.pcolormesh(np.arange(5)-.5,np.arange(7)-.5,v,cmap=cmap,vmin=-1,vmax=4.5);b.invert_yaxis()
 b.xaxis.tick_top();b.set_xticks(range(4),genes,fontstyle='italic',weight='bold')
 b.tick_params(length=0,pad=5);b.set_yticks([])
 for cut in np.arange(.5,3):b.axvline(cut,color='white',lw=.8)
 for cut in np.arange(.5,5):b.axhline(cut,color='white',lw=.8)
 for sp in b.spines.values():sp.set_visible(False)
 for i in range(6):
  for j in range(4):
   k=v[i,j]
   b.text(j,i,nfmt(k)+('*' if vmask[i,j] else ''),va='center',ha='center',color='white' if k>3.2 else ink,weight='bold' if k>=3 else 'normal',fontsize=8.45)
 cb=fig.colorbar(h,cax=ax(6.92,.579,.095,1.87),ticks=[-1,0,1,2,3,4])
 cb.solids.set_rasterized(False);cb.outline.set_visible(False);cb.ax.tick_params(length=2,pad=1.75)
 tx(5.551,2.607,'log$_{2}$ fold change',8.1,ha='center')
 tx(5.551,2.797,'* KO CPM above all three WT pools',7.95,gray,ha='center')
 title(.035,3.085,'C','Expression after Hsd3b6 loss')
 title(3.795,3.085,'D','Overlap across knockout models')
 up=data('Hsd3b6_FDR_UP.tsv')
 down=data('Hsd3b6_FDR_DOWN.tsv')
 assert len(up)==18 and len(down)==20
 sel=pd.concat([d.sort_values('adj_pvalue').head(8) for d in [down,up]]).sort_values('log2FoldChange',ascending=False).reset_index(drop=True)
 tx(.31,3.336,'18 higher and 20 lower at FDR < 0.05',8,gray)
 c=ax(.728,3.518,2.785,2.127)
 c.set(ylim=(15.6,-.6),xlim=(-10.6,6.65))
 c.set_yticks(range(16),sel.Gene,fontstyle='italic')
 c.set_xticks([-10,-5,0,5]);tidy(c);c.axvline(0,c=gray,lw=.8)
 for i,row in sel.iterrows():
  color=blue if row.log2FoldChange<0 else orange
  c.hlines(i,0,row.log2FoldChange,color=color,lw=1.15,zorder=2)
  c.scatter(row.log2FoldChange,i,marker='o',s=25,c=color,ec='white',lw=.48,zorder=3)
 c.set_xlabel('Hsd3b6 KO vs WT, log$_{2}$ fold change',labelpad=3)
 d=ax(4.572,3.518,2.656,2.127)
 over=data('CrossModel_overlap.tsv').sort_values('Hsd3b6_log2FC',ascending=False,kind='stable').reset_index(drop=True)
 assert len(over)==9 and sum(over['Awat2_KO_above_all_WT'])==6
 leg(4.127,3.334,'Awat2 KO above all WT pools (6/9)',red,'s',6)
 d.set(xlim=(0,6.04),ylim=(8.5,-.5));tidy(d)
 d.set_xticks([0,2,4,6]);d.set_yticks(range(9),over.Gene,fontstyle='italic')
 d.barh(range(9),over.Hsd3b6_log2FC,color=np.where(over.Awat2_KO_above_all_WT,red,'#B9C6CE'),height=.62,edgecolor='none')
 d.set_xlabel('Hsd3b6 KO vs WT, log$_{2}$ fold change',labelpad=3)
 tx(5.856,6.135,'OR = 5.90, one-sided Fisher P = 0.0107',7.94,gray,ha='center')
 title(.035,6.455,'E','Awat2 enrichment over ten runs')
 e=ax(1.535,6.802,5.687,.665)
 wt=data('Awat2_WTref_GSEA_summary.tsv')
 comparisons=['KO vs WT1','KO vs WT2','KO vs WT3','KO vs WT mean','WT3 vs WT1','WT3 vs WT2']
 paths=['Type II interferon','Response to cytokine','Defense response to virus']
 st=wt.pivot(index='Pathway',columns='Comparison',values='10-run stability').loc[paths,comparisons]
 lut={'not stable':(light,'Not stable',ink),'10/10 positive':(orange,'Positive','white'),'10/10 negative':(blue,'Negative','white')}
 e.set(xlim=(-.5,5.5),ylim=(2.5,-.5));e.axis('off')
 for col,lab in enumerate(comparisons):
  e.text(col,-.895,lab,fontsize=7.8,ha='center',va='center',color=ink,clip_on=False)
 for i,lab in enumerate(paths):
  e.text(-.585,i,lab,va='center',ha='right',fontsize=7.9,clip_on=False)
  for j in range(6):
   cl,txt,fg=lut[st.iloc[i,j]]
   e.add_patch(Rectangle((j-.5,i-.5),1,1,fc=cl,ec='white',lw=.85))
   e.text(j,i,txt,color=fg,va='center',ha='center',weight='bold' if fg=='white' else 'normal',fontsize=7.95)
def f5():
 canvas(5.87)
 title(.035,.141,'A','WT response to UVB')
 title(3.79,.141,'B','Lipid abundance after UVB')
 title(.035,2.932,'C','Direction of lipid species changes')
 title(3.79,2.932,'D','MR × UVB interaction')
 order=['innate_neuroimmune','interferon_positive_control','adaptive_immune','lipid_metabolism','secretion_proteostasis_ER','epithelial_barrier_wound','mitochondrial_oxidative','sensory_neuron_injury']
 names=['Innate','IFN','Adaptive','Lipid','Secretion/ER','Barrier/wound','Mito/ROS','Sensory injury']
 lip=['CHOL','CER','WE','TG','DE-II','DE-I']
 eff=data('rat_class_effects.tsv')
 lipid=data('rat_lipids.tsv').set_index('lipid_class').loc[lip]
 assert np.all(lipid.species_count==lipid.positive_species_count+lipid.negative_species_count)
 assert lipid.loc['DE-II','negative_species_count']==91
 def getprofile(label):return eff.loc[eff.profile_label==label].set_index('module_class').loc[order,'class_effect'].values
 def profile(pos,vals,labs,lim,ticks,xlab):
  a=ax(*pos)
  n=len(labs)
  a.set(xlim=lim,ylim=(n-.5,-.5));tidy(a)
  a.set_xticks(ticks);a.set_yticks(range(n),labs)
  a.axvline(0,color=gray,lw=.8,zorder=3)
  a.barh(range(n),vals,height=.50,color=[orange if v>0 else blue for v in vals])
  for i,v in enumerate(vals):
   a.annotate(nfmt(v),xy=(v,i),xytext=((3.3 if v>0 else -3.3),0),textcoords='offset points',ha='left' if v>0 else 'right',va='center',fontsize=7.95,color=ink,bbox=dict(facecolor='white',edgecolor='none',pad=.14))
  a.set_xlabel(xlab,labelpad=3.5)
 profile([.922,.368,2.598,1.949],getprofile('UVB'),names,(-1.03,2.31),[-1,0,1,2],'Median NES, WT UVB vs control')
 profile([4.594,.368,2.626,1.949],lipid.median_log2_UVB_to_control_ratio.values,lip,(-.483,.974),[-.4,0,.4,.8],'Median log$_{2}$ ratio, UVB vs control')
 profile([4.594,3.174,2.626,1.949],getprofile('MR_by_UVB'),names,(-1.992,1.63),[-1.5,-1,-.5,0,.5,1,1.5],'Median NES, MR × UVB')
 a=ax(.922,3.174,2.598,1.949)
 a.set(xlim=(0,106),ylim=(5.5,-.5));tidy(a)
 a.set_xticks([0,20,40,60,80,100]);a.set_yticks(range(6),lip)
 for j,(field,cl) in enumerate([('positive_species_count',orange),('negative_species_count',blue)]):
  y=np.arange(6)+(j-.5)*.35
  values=lipid[field].to_numpy()
  a.barh(y,values,color=cl,height=.298)
  for yi,v in zip(y,values):
   a.annotate(f'{v:d}',xy=(v,yi),xytext=(3,0),textcoords='offset points',va='center',fontsize=7.8,bbox=dict(facecolor='white',edgecolor='none',pad=.14))
 a.set_xlabel('Number of lipid species',labelpad=3.5)
 leg(1.338,5.709,'Positive estimate or higher abundance',orange,'s',6.7,8.3)
 leg(3.994,5.709,'Negative estimate or lower abundance',blue,'s',6.7,8.3)
if __name__=='__main__':
 proof='--preview' in sys.argv
 for i,fn in [(1,f1),(2,f2),(5,f5)]:
  fn();export(i,proof)
 if not proof:
  report=dict(python=sys.version,os=platform.system(),font=font,font_sha256=sha(fontfile),tool='Python Matplotlib, numerical data only',version={'pandas':pd.__version__,'numpy':np.__version__,'matplotlib':mpl.__version__,'PIL':PIL.__version__},script_sha256=sha(Path(__file__)),input_manifest=sha(wd/'sources.json'),figures={p.name:dict(bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(out.glob('Figure_*.*'))})
  (wd/'export.json').write_text(json.dumps(report,indent=2),encoding='utf8')
