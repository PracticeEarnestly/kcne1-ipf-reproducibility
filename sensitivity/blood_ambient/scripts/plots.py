from pathlib import Path
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from blood_paths import RUN as R, REVIEW as O
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','savefig.facecolor':'white'})
t=pd.read_csv(O/'tables/KCNE1_expression_all.tsv',sep='\t')
comps=['all_PBMC','broad_monocytes','broad_classical','broad_nonclassical','guided_Classical_Monocyte','guided_Intermediate_Monocyte','guided_Nonclassical_Monocyte']
labels=['All PBMCs','Broad monocyte parent','Original broad classical','Original broad nonclassical','Marker-guided classical','Marker-guided intermediate','Marker-guided nonclassical']
vs=['raw','decontx_broad','decontx_merged'];colors=['#555555','#43778D','#C94C4C'];names=['Raw counts','DecontX: original broad labels','DecontX: merged monocyte labels']
f,axs=plt.subplots(1,2,figsize=(12,6.3),sharey=True,layout='constrained')
for ax,method,title in zip(axs,['DESeq2','voom'],['A  DESeq2: donor-aggregate counts rounded once','B  Voom: continuous counts retained']):
 d=t[t.method==method]
 for i,v in enumerate(vs):
  x=d[d.variant==v].set_index('compartment').loc[comps];ys=np.arange(len(comps))+(i-1)*.2
  for y,row in zip(ys,x.itertuples()):
   ax.errorbar(row.log2FC,y,xerr=[[row.log2FC-row.CI_low],[row.CI_high-row.log2FC]],fmt='o',ms=5,color=colors[i],mfc=colors[i] if row.FDR<.05 else 'white',elinewidth=1,capsize=2)
 ax.axvline(0,color='#999999',lw=.8,ls='--');ax.set_title(title,loc='left',fontsize=10,pad=14);ax.set_xlabel('KCNE1 log₂ fold change (IPF − control)');ax.set_yticks(range(7),labels);ax.set_ylim(6.6,-.6);ax.grid(axis='x',alpha=.13);ax.set_xlim(min(-.2,d.CI_low.min()-.15),max(1.2,d.CI_high.max()+.15))
 for row in d.itertuples():assert ax.get_xlim()[0]<row.CI_low<row.CI_high<ax.get_xlim()[1]
handles=[Line2D([0],[0],color=c,marker='o',ls='-',label=n) for c,n in zip(colors,names)]
f.legend(handles=handles,loc='outside lower center',ncol=3,frameon=False)
f.suptitle('Blood ambient-RNA sensitivity: matched donors and fixed annotations\nFilled: reported genome-wide FDR < 0.05; open: FDR ≥ 0.05 or filtered; bars: nominal 95% CI',fontsize=11)
for ext in ['png','svg']:f.savefig(O/'figures'/f'KCNE1_expression_sensitivity.{ext}',dpi=250)
plt.close(f)
d=pd.read_csv(O/'tables/donor_decontamination.tsv',sep='\t');f,axs=plt.subplots(1,2,figsize=(10.5,4.5),layout='constrained')
rng=np.random.default_rng(20261212)
for ax,scheme,title in zip(axs,['broad','merged'],['Original broad labels','Merged monocyte labels']):
 for i,comp in enumerate(['all_PBMC','broad_monocytes']):
  for j,group in enumerate(['Control','IPF']):
   vals=d[(d.scheme==scheme)&(d.compartment==comp)&(d.disease==group)].KCNE1_retained_fraction.dropna()*100;pos=i+(j-.5)*.28
   ax.scatter(pos+rng.uniform(-.045,.045,len(vals)),vals,s=19,color=['#43778D','#C94C4C'][j],alpha=.7)
   ax.plot([pos-.07,pos+.07],[vals.median()]*2,color='black',lw=1.8)
 ax.set_xticks([0,1],['All PBMCs','Broad monocyte parent']);ax.set_ylim(-3,103);ax.set_xlim(-.5,1.5);ax.set_title(title);ax.set_ylabel('Estimated KCNE1 count retention (%)');ax.axhline(100,color='#aaaaaa',ls='--',lw=.7)
f.suptitle('DecontX estimated retention: each point represents one donor',fontsize=11)
f.legend(handles=[Line2D([0],[0],ls='',marker='o',color=c,label=n) for c,n in zip(['#43778D','#C94C4C'],['Control','IPF'])],loc='outside lower center',ncol=2,frameon=False)
for ext in ['png','svg']:f.savefig(O/'figures'/f'KCNE1_donor_retention.{ext}',dpi=250)
plt.close(f)
