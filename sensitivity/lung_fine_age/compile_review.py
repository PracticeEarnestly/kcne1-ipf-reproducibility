"""Read computed full-precision results, produce a compact combined review workbook."""
from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import json,shutil
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=RUN
O=R/'export'
for d in [O,O/'tables',O/'figures']:d.mkdir(exist_ok=True,parents=True)
F=AMBIENT_RUN/'export'
read=lambda p:pd.read_csv(p,sep='\t',float_precision='round_trip')
join=lambda pattern:pd.concat([read(p) for p in sorted(R.glob(pattern))],ignore_index=True)
tables={}
for name,fn in [('P1_All_effects','KCNE1_all_effects.tsv'),('P1_Primary_NB','Frozen_primary_NB_interactions.tsv'),('P1_DecontX_fits','DecontX_fit_diagnostics.tsv'),('P1_Interactions','KCNE1_voom_interactions_all.tsv'),('P1_Author_composition','author_subclass_composition_tests.tsv'),('P1_DecontX_summary','group_decontx_summary.tsv'),('P1_Cell_label_summary','grouped_composition_summary.tsv'),('P1_Marker_retention','marker_retention_summary.tsv')]:tables[name]=read(F/'tables'/fn)
base=read(F/'tables/Frozen_primary_DESeq2.tsv');base['analysis']='Original full age-sex-adjusted'
age=join('results/age_deseq/*_KCNE1.tsv');age['analysis']='Age 54–78'
strict=join('results/age_strict_deseq/*_KCNE1.tsv');strict['analysis']='Age 54–67 (strict support)'
tables['Age_DESeq2']=pd.concat([base,age,strict],ignore_index=True)
nb=[];nd=[];no=[];age_meta=[]
for folder,scope in [('age_NB','54–78'),('age_strict_NB','54–67')]:
    d=R/'results'/folder
    for fn in ['pairwise_contrasts.tsv','complete_pair_contrast.tsv']:
        x=read(d/fn);x['age_scope']=scope;nb.append(x)
    x=read(d/'diagnostics.tsv');x['age_scope']=scope;nd.append(x)
    x=read(d/'omnibus.tsv');x['age_scope']=scope;no.append(x)
    x=read(d/'model_input.tsv').drop_duplicates('subject');x['age_scope']=scope;age_meta.append(x[['subject','disease','age','sex','age_scope']])
tables['Age_NB_contrasts']=pd.concat(nb,ignore_index=True);tables['Age_NB_diagnostics']=pd.concat(nd,ignore_index=True);tables['Age_NB_omnibus']=pd.concat(no,ignore_index=True);tables['Age_donors']=pd.concat(age_meta,ignore_index=True)
tables['Fine_annotation']=read(R/'inputs/annotation_frozen.tsv')
evidence=[]
for parent,gg in tables['Fine_annotation'].groupby('parent'):
    means=read(R/'results/fine'/parent/'all_marker_means.tsv.gz').set_index('gene_symbol')
    detection=read(R/'results/fine'/parent/'all_marker_detection.tsv.gz').set_index('gene_symbol')
    for _,row in gg.iterrows():
        for gene in row.marker_evidence.split(','):
            assert (means.index==gene).sum()==1
            evidence.append({'parent':parent,'cluster':row.cluster,'label':row.label,'gene':gene,'mean_log1p':means.loc[gene,row.cluster],'fraction_detected':detection.loc[gene,row.cluster]})
tables['Fine_marker_evidence']=pd.DataFrame(evidence)

tables['Fine_coverage']=join('results/fine/*/cluster_coverage.tsv').merge(tables['Fine_annotation'][['cluster','label','annotation_status']],on='cluster',validate='one_to_one')
tables['Fine_stability']=pd.DataFrame([dict(parent=p.parent.name,**json.loads(p.read_text())) for p in sorted(R.glob('results/fine/*/QA.json'))])
tables['Fine_comp_tests']=read(R/'results/fine_composition_tests.tsv');tables['Fine_comp_summary']=read(R/'results/fine_composition_summary.tsv');tables['Fine_donor_detection']=read(R/'results/fine_donor_detection.tsv')
tables['Fine_DE_diagnostics']=join('results/fine_DE/*_diagnostics.tsv')
paths=list(R.glob('results/fine_DE/*_KCNE1.tsv'))
fd=pd.concat([read(p) for p in paths],ignore_index=True) if paths else pd.DataFrame()
if len(fd):
    fd['BH_across_tested_KCNE1_states']=multipletests(fd.pvalue,method='fdr_bh')[1];tables['Fine_DESeq2']=fd
tables['Parent_composition_DE']=join('results/composition_adjusted/*_KCNE1.tsv')
tables['Fine_voom_joint']=join('results/fine_voom/*_KCNE1.tsv')
tables['Composition_PC_variance']=read(R/'results/biological_composition_PC_variance.tsv')
for name,d in tables.items():d.to_csv(O/'tables'/f'{name}.tsv',sep='\t',index=False)
info=pd.DataFrame({'Topic':['Scope','Inference','Labels'], 'Description':['Lung sensitivity results; primary models retained separately','Raw integer DESeq2; continuous corrected counts in matched voom; warnings retained','Provisional KCNE1-blinded within-parent labels; no lineage inference']})
with pd.ExcelWriter(O/'KCNE1_lung_combined_sensitivity_results.xlsx',engine='openpyxl') as w:
    info.to_excel(w,sheet_name='READ_ME',index=False)
    for name,d in tables.items():d.to_excel(w,sheet_name=name,index=False)
    for ws in w.book.worksheets:
        ws.freeze_panes='A2';ws.auto_filter.ref=ws.dimensions
        for col in ws.columns:
            header=str(col[0].value);ws.column_dimensions[col[0].column_letter].width=min(46,max(14,len(header)+2))
            for cell in col[1:]:
                if isinstance(cell.value,float):cell.number_format='0.000E+00' if ('FDR' in header or header in ['P','pvalue','padj']) else '0.0000'
        for cell in ws[1]:cell.font=__import__('openpyxl').styles.Font(bold=True,color='FFFFFF');cell.fill=__import__('openpyxl').styles.PatternFill('solid',fgColor='29495B')
names={'cMonocyte':'Classical monocytes','ncMonocyte':'Nonclassical monocytes','Macrophage':'Macrophages (atlas class)','Macrophage_Alveolar':'Alveolar macrophages'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
fig,axes=plt.subplots(1,2,figsize=(12,5.1),gridspec_kw={'width_ratios':[1.4,1]})
colors=['#777777','#407D93','#C94C4C'];states=list(names)
for j,(lab,d) in enumerate(tables['Age_DESeq2'].groupby('analysis',sort=False)):
    for i,st in enumerate(states):
        z=d[d.cell_type==st].iloc[0];y=i+(j-1)*.20
        axes[0].errorbar(z.log2FoldChange,y,xerr=[[z.log2FoldChange-z.CI_low],[z.CI_high-z.log2FoldChange]],fmt='o',color=colors[j],mfc=colors[j] if z.FDR_genomewide<.05 else 'white',ms=5,capsize=2,label=lab if i==0 else None)
axes[0].set(yticks=range(4),yticklabels=[names[s] for s in states],xlabel='KCNE1 disease association (log₂FC)',title='Age-range sensitivity');axes[0].invert_yaxis();axes[0].axvline(0,color='.7',ls='--',lw=1);axes[0].legend(fontsize=8,loc='lower right')
dm=read(DEMOGRAPHICS)
rng=np.random.default_rng(20261211)
for i,(group,col) in enumerate([('Control','#407D93'),('IPF','#C94C4C')]):
    dd=dm[dm.disease==group];axes[1].scatter(i+rng.uniform(-.13,.13,len(dd)),dd.age,s=25,color=col,alpha=.8)
axes[1].axhspan(54,78,color='#E1ECEF',alpha=.5,zorder=0);axes[1].axhspan(54,67,color='#C3D9DF',alpha=.7,zorder=0);axes[1].set(xticks=[0,1],xticklabels=['Control','IPF'],ylabel='Age (years)',title='Observed donor-age support');axes[1].text(1.35,73,'54–78',fontsize=9);axes[1].text(1.35,60,'54–67',fontsize=9);axes[1].set_xlim(-.4,1.9)
fig.text(.01,.01,'Filled: genome-wide BH-FDR < 0.05; open: ≥ 0.05. Bars: nominal 95% Wald CI. Age restrictions are sensitivity analyses.',fontsize=8)
fig.tight_layout(rect=(0,.04,1,1));fig.savefig(O/'figures/Age_sensitivity.png',dpi=220);fig.savefig(O/'figures/Age_sensitivity.svg');plt.close(fig)
# Cluster marker evidence: selected programs, target gene deliberately absent.
marker_order=['FCN1','S100A8','IL1B','FCGR3A','HLA-DRA','CD74','FABP4','INHBA','MARCO','PPARG','SPP1','GPNMB','LPL','CHIT1','FN1','CCL18','C1QA','APOE','ISG15','IFIT3','MKI67','TOP2A','HSPA1A','DNAJB1']
fig,axes=plt.subplots(2,2,figsize=(15,11))
for ax,parent in zip(axes.ravel(),states):
    means=read(R/'results/fine'/parent/'all_marker_means.tsv.gz').groupby('gene_symbol').mean(numeric_only=True)
    detect=read(R/'results/fine'/parent/'all_marker_detection.tsv.gz').groupby('gene_symbol').mean(numeric_only=True)
    clusters=sorted(means.columns,key=lambda x:int(x.split('__')[-1]));markers=[g for g in marker_order if g in means.index]
    for i,cl in enumerate(clusters):
        for j,g in enumerate(markers):
            pt=ax.scatter(j,i,s=55*detect.loc[g,cl],c=[means.loc[g,cl]],vmin=0,vmax=4,cmap='viridis',edgecolors='none')
    ax.set(xticks=range(len(markers)),xticklabels=markers,yticks=range(len(clusters)),yticklabels=[f'C{c.split("__")[-1]}' for c in clusters],title=names[parent]);ax.tick_params(axis='x',rotation=90);ax.invert_yaxis()
cax=fig.add_axes([.905,.30,.018,.40])
fig.colorbar(pt,cax=cax,label='Mean log1p normalized expression')
for ax in axes.ravel():
    for tick in ax.get_xticklabels():tick.set_fontstyle('italic')
handles=[plt.scatter([],[],s=55*f,color='#526F79',label=f'{f:.0%}') for f in [.1,.5,.9]]
fig.legend(handles=handles,title='Detection',loc='upper left',bbox_to_anchor=(.89,.88),frameon=False,fontsize=9)
fig.text(.06,.025,'Area = detected-cell fraction; color = mean including zeros (color cap 4). Descriptive provisional labels; KCNE1 excluded.',fontsize=9)
fig.subplots_adjust(left=.06,right=.85,bottom=.13,top=.95,hspace=.42,wspace=.22);fig.savefig(O/'figures/Fine_state_marker_evidence.png',dpi=220);fig.savefig(O/'figures/Fine_state_marker_evidence.svg');plt.close(fig)
