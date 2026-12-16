from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=RUN;O=R/'export';F=AMBIENT_RUN/'export'
read=lambda p:pd.read_csv(p,sep='\t')
labels=read(O/'tables/Fine_annotation.tsv').set_index('cluster')
de=read(O/'tables/Fine_DESeq2.tsv');v=read(O/'tables/Fine_voom_joint.tsv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
fig,axes=plt.subplots(1,2,figsize=(15,5.6))
styles=[('DESeq2: raw','#333333',-.22),('Voom: raw','#478496',0),('Voom: DecontX','#C94C4C',.22)]
for ax,parent,title in zip(axes,['Macrophage','Macrophage_Alveolar'],['Macrophages (original atlas class)','Alveolar macrophages']):
    ds=de[de.parent==parent];clusters=sorted(ds.cluster,key=lambda s:int(s.split('__')[-1]));limits=[]
    for i,cl in enumerate(clusters):
        for j,(lab,color,off) in enumerate(styles):
            z=ds[ds.cluster==cl].iloc[0] if j==0 else v[(v.state==cl)&(v.variant==('raw' if j==1 else 'decontx'))].iloc[0]
            b=z.log2FoldChange if j==0 else z.log2FC
            ax.errorbar(b,i+off,xerr=[[b-z.CI_low],[z.CI_high-b]],fmt='o',ms=5,color=color,mfc=color if z.FDR_genomewide<.05 else 'white',capsize=2,label=lab if i==0 else None);limits.extend([z.CI_low,z.CI_high])
    ax.set(yticks=range(len(clusters)),yticklabels=[f'C{cl.split("__")[-1]}: {labels.loc[cl,"label"]}' for cl in clusters],xlabel='KCNE1 IPF–control association (log₂FC)',title=title)
    ax.axvline(0,color='.65',ls='--',lw=1);ax.invert_yaxis();ax.legend(fontsize=8,loc='lower right');ax.set_xlim(min(0,min(limits))-.15,max(0,max(limits))+.15)
fig.text(.01,.015,'Eligible clusters only (≥10 cells/donor; ≥10 donors/group). Filled: genome-wide BH-FDR < 0.05. All labels are provisional; bars are nominal 95% CIs.',fontsize=8)
fig.tight_layout(rect=(0,.05,1,1),w_pad=3);fig.savefig(O/'figures/Fine_state_expression.png',dpi=220);fig.savefig(O/'figures/Fine_state_expression.svg');plt.close(fig)
base=read(F/'tables/Frozen_primary_DESeq2.tsv');adj=read(O/'tables/Parent_composition_DE.tsv');v0=read(F/'tables/KCNE1_voom_within_state_all.tsv')
names={'cMonocyte':'Classical monocytes','ncMonocyte':'Nonclassical monocytes','Macrophage':'Macrophages (atlas class)','Macrophage_Alveolar':'Alveolar macrophages'}
fig,axes=plt.subplots(2,2,figsize=(12,8))
for ax,(st,title) in zip(axes.ravel(),names.items()):
    source=[base[base.cell_type==st].iloc[0],adj[adj.cell_type==st].iloc[0],v0[(v0.cell_type==st)&(v0.cohort=='parent_all')&(v0.variant=='raw_parent')].iloc[0],v[(v.state==st+'_composition_adjusted')&(v.variant=='raw')].iloc[0],v0[(v0.cell_type==st)&(v0.cohort=='parent_all')&(v0.variant=='decontx_author_parent')].iloc[0],v[(v.state==st+'_composition_adjusted')&(v.variant=='decontx')].iloc[0]]
    labs=['DESeq2: original','DESeq2: + composition','Voom raw: original','Voom raw: + composition','Voom DecontX: original','Voom DecontX: + composition'];limits=[]
    for i,z in enumerate(source):
        b=z.log2FoldChange if i<2 else z.log2FC;color=['#333333','#333333','#478496','#478496','#C94C4C','#C94C4C'][i]
        ax.errorbar(b,i,xerr=[[b-z.CI_low],[z.CI_high-b]],fmt='o',color=color,mfc=color if z.FDR_genomewide<.05 else 'white',ms=5,capsize=2);limits.extend([z.CI_low,z.CI_high])
    ax.set(yticks=range(6),yticklabels=labs,xlabel='KCNE1 disease association (log₂FC)',title=title);ax.invert_yaxis();ax.axvline(0,color='.65',ls='--',lw=1);ax.set_xlim(min(0,min(limits))-.15,max(0,max(limits))+.15)
fig.text(.01,.012,'Composition = two prespecified PCs of fine-cluster donor proportions. Filled: genome-wide BH-FDR < 0.05; bars: nominal 95% CIs. Conditional sensitivity, not causal mediation.',fontsize=8)
fig.tight_layout(rect=(0,.04,1,1),h_pad=2,w_pad=2);fig.savefig(O/'figures/Composition_adjustment.png',dpi=220);fig.savefig(O/'figures/Composition_adjustment.svg');plt.close(fig)
print('COMPLETE')
