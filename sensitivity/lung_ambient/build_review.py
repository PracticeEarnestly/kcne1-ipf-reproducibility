"""Readable review artifacts; no modifications to manuscript/submission packages."""
from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import pandas as pd,numpy as np,json,shutil
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from openpyxl.styles import Font,PatternFill,Alignment
from openpyxl.utils import get_column_letter
R=RUN

D=R/'export'
D.mkdir(exist_ok=True,parents=True);(D/'tables').mkdir(exist_ok=True);(D/'figures').mkdir(exist_ok=True)
read=lambda name:pd.read_csv(R/'results'/name,sep='\t')
w=read('KCNE1_voom_within_state_all.tsv');ints=read('KCNE1_voom_interactions_all.tsv');raw=read('KCNE1_raw_subclass_DESeq2.tsv')
primary=pd.read_csv(PRIMARY_LUNG/'KCNE1_within_state_DESeq2.tsv',sep='\t')
primary=primary[primary.model=='age_sex_adjusted'].copy()
nbsource=PRIMARY_LUNG
nb=pd.read_csv(nbsource/'NB_all_pairwise_contrasts.tsv',sep='\t');nb=nb[nb.model=='age_sex_adjusted'].copy();nb['cohort']='full_60_donors_221_libraries'
nbpair=pd.read_csv(nbsource/'age_sex_adjusted_complete_pair_contrast.tsv',sep='\t');nbpair['cohort']='original_complete_pair_58_donors_116_libraries'
nb=pd.concat([nb,nbpair],ignore_index=True);nb.to_csv(D/'tables/Frozen_primary_NB_interactions.tsv',sep='\t',index=False)
primary.to_csv(D/'tables/Frozen_primary_DESeq2.tsv',sep='\t',index=False)
keep=['KCNE1_raw_subclass_DESeq2.tsv','KCNE1_voom_within_state_all.tsv','KCNE1_voom_interactions_all.tsv','author_subclass_composition_tests.tsv','author_subclass_descriptive_QC.tsv','grouped_composition_summary.tsv','donor_grouped_composition.tsv','donor_subclass_composition.tsv','donor_decontx_summary.tsv','group_decontx_summary.tsv','donor_marker_retention.tsv','marker_retention_summary.tsv']
for name in keep:shutil.copy2(R/'results'/name,D/'tables'/name)
shutil.copy2(R/'qa/decontx_diagnostics.tsv',D/'tables/DecontX_fit_diagnostics.tsv')
# Unified rows are explicitly labeled by framework and sampling cohort.
combined=[]
for source,framework in [(primary,'Frozen primary DESeq2'),(raw,'Raw-count DESeq2 sensitivity')]:
 for _,a in source.iterrows():
  combined.append(dict(cell_type=a.cell_type,framework=framework,cohort='See n_control/n_IPF',variant=a.model,log2FC=a.log2FoldChange,CI_low=a.CI_low,CI_high=a.CI_high,P=a.pvalue,FDR_genomewide=a.FDR_genomewide,n_control=a.n_control,n_IPF=a.n_IPF,CI_method='nominal 95% Wald'))
for _,a in w.iterrows():
 combined.append(dict(cell_type=a.cell_type,framework='Matched limma-voom sensitivity',cohort=a.cohort,variant=a.variant,log2FC=a.log2FC,CI_low=a.CI_low,CI_high=a.CI_high,P=a.P,FDR_genomewide=a.FDR_genomewide,n_control=a.n_control,n_IPF=a.n_IPF,CI_method='nominal 95% moderated-t'))
combined=pd.DataFrame(combined);combined.to_csv(D/'tables/KCNE1_all_effects.tsv',sep='\t',index=False)
notes=pd.DataFrame([
('Input','GSE136831; 60 donors (28 Control/32 IPF); 83 physical libraries; 239707 non-Multiplet cells.'),
('DecontX backend','Official celda::decontX, celda 1.22.0, R 4.4.3, separate environment; estimated default prior, seed 20261211 + library index. No empty-droplet background.'),
('author','Fixed original Manuscript_Identity labels for decontamination.'),
('merged','Only contamination-estimation labels merge monocyte pair and macrophage pair; downstream original cell identities unchanged.'),
('core','Original exact base Subclass_Cell_Identity. Not certified pure cells; no reannotation or selective disease-dependent exclusion.'),
('parent_all','Original 221 donor-by-cell-type libraries with at least 10 cells; original cell population and samples.'),
('core_matched','Parent and core compared on the same core-eligible donors separately within each original parent; 219 libraries/59 donors across four types.'),
('paired57','57 donors with at least 10 core cells in both classical-monocyte and alveolar-macrophage types; 114 libraries.'),
('DESeq2','Raw integer counts only; age/sex adjusted; independentFiltering=FALSE, cooksCutoff=FALSE; BH across all finite genome-wide P in each model.'),
('limma-voom','Raw and continuous DecontX counts undergo the same TMM/voom workflow. Age/sex adjusted; donor duplicateCorrelation in cross-type models. No rounding of corrected counts.'),
('Gene filter','Fixed from raw parent counts on each matched cohort; expression in at least ceiling(25% of samples). TMM and weights re-estimated in each variant.'),
('FDR','Within-state genome-wide BH per model/population; interaction genome-wide BH per contrast, and separate BH over planned KCNE1 contrasts. No global across-workflow FDR claim.'),
('Interaction','Disease effect in alveolar macrophages minus disease effect in classical or nonclassical monocytes; log2 scale. This is not a cell-count ratio or a differentiation trajectory.'),
('Composition','Age/sex-adjusted donor beta-binomial tests; 23 estimable original subclasses form BH family; one constant subclass and two unstable boundary fits have no inferential P.'),
('Retention','Sum of estimated corrected KCNE1 counts / original KCNE1 counts within donor and type; not the measured probability that an original transcript is contamination.'),
('Corrected detection','Continuous estimated count >0 or >=1 is labeled separately; cannot be equated with raw observed UMI detection.'),
('Limits','Filtered-cell DecontX assumptions and supplied labels affect estimates. Original subclasses mainly encode cell cycle/outliers, not every biological fine state.'),
],columns=['Item','Explanation'])
sheets={'README':notes,'All_effects':combined,'Frozen_primary':primary,'Frozen_NB_interactions':nb,'Raw_DESeq2':raw,'Voom_within_state':w,'Voom_interactions':ints,'Composition_tests':read('author_subclass_composition_tests.tsv'),'Subclass_QC':read('author_subclass_descriptive_QC.tsv'),'Group_composition':read('grouped_composition_summary.tsv'),'Donor_composition':read('donor_grouped_composition.tsv'),'DecontX_summary':read('group_decontx_summary.tsv'),'Donor_DecontX':read('donor_decontx_summary.tsv'),'Marker_retention':read('marker_retention_summary.tsv'),'Fit_diagnostics':pd.read_csv(R/'qa/decontx_diagnostics.tsv',sep='\t')}
with pd.ExcelWriter(D/'KCNE1_lung_phase1_results.xlsx',engine='openpyxl') as writer:
 for name,data in sheets.items():
  data.to_excel(writer,sheet_name=name,index=False);ws=writer.sheets[name]
  ws.freeze_panes='A2';ws.auto_filter.ref=ws.dimensions
  for cell in ws[1]:cell.font=Font(bold=True,color='FFFFFF');cell.fill=PatternFill('solid',fgColor='294E63')
  for j,col in enumerate(data.columns,1):
   width=min(40,max(14,len(str(col))+2));ws.column_dimensions[get_column_letter(j)].width=width
  for row in ws.iter_rows(min_row=2):
   for cell in row:
    if isinstance(cell.value,float):cell.number_format='0.00000E+00' if cell.value!=0 and abs(cell.value)<.001 else '0.000000'
  if name=='README':
   ws.column_dimensions['A'].width=25;ws.column_dimensions['B'].width=115
   for row in ws.iter_rows(min_row=2):
    row[1].alignment=Alignment(wrap_text=True,vertical='top');ws.row_dimensions[row[0].row].height=44
# Six matched-flow panels, all four original types and the two planned contrasts.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
states=['cMonocyte','ncMonocyte','Macrophage','Macrophage_Alveolar']
label={'cMonocyte':'Classical monocytes','ncMonocyte':'Nonclassical monocytes','Macrophage':'Macrophages (original atlas class)','Macrophage_Alveolar':'Alveolar macrophages'}
variants=['raw_parent','decontx_author_parent','decontx_merged_parent','raw_core','decontx_author_core','decontx_merged_core']
vl=['Raw / full parent','DecontX / author labels / parent','DecontX / merged labels / parent','Raw / base subclass','DecontX / author labels / base','DecontX / merged labels / base']
color={v:('#555F67' if v.startswith('raw') else '#BD5947' if 'author' in v else '#397C96') for v in variants}
fig,axes=plt.subplots(3,2,figsize=(15,12),layout='constrained')
for j,ax in enumerate(axes.flat):
 if j<4:
  state=states[j];data=w[(w.cohort=='core_matched')&(w.cell_type==state)].set_index('variant')
  title=f'{chr(65+j)}  {label[state]}';sub=f"Control {int(data.iloc[0].n_control)} / IPF {int(data.iloc[0].n_IPF)} donors"
  q='FDR_genomewide'
 else:
  contrast=['AM_minus_classical','AM_minus_nonclassical'][j-4]
  data=ints[(ints.cohort=='core_matched')&(ints.contrast==contrast)].set_index('variant')
  title=f"{chr(65+j)}  Alveolar macrophages − {'classical' if j==4 else 'nonclassical'} monocytes";sub='Disease-by-cell-type contrast; donor-aware model';q='BH_planned_contrasts'
 for y,v in enumerate(variants):
  a=data.loc[v];c=color[v]
  ax.errorbar(a.log2FC,y,xerr=[[a.log2FC-a.CI_low],[a.CI_high-a.log2FC]],fmt='o',ms=6,color=c,mfc=c if a[q]<.05 else 'white',mec=c,capsize=3,lw=1.4)
  ax.text(1.02,y,f'{a[q]:.3g}',transform=ax.get_yaxis_transform(),va='center',fontsize=9)
 lo=data.CI_low.min();hi=data.CI_high.max();padding=max(.15,(hi-lo)*.12)
 ax.set_xlim(min(0,lo)-padding,max(0,hi)+padding)
 assert ((data.CI_low>ax.get_xlim()[0])&(data.CI_high<ax.get_xlim()[1])).all()
 ax.axvline(0,c='#BCC2C6',ls='--',lw=.9);ax.set_yticks(range(6),vl);ax.invert_yaxis()
 ax.set_title(title+'\n'+sub,loc='left',fontsize=11);ax.set_xlabel('log₂ fold change (IPF − Control)' if j<4 else 'Difference in disease log₂ fold changes')
 ax.text(1.02,1.03,'FDR' if j<4 else '2-contrast BH',transform=ax.transAxes,fontsize=9)
fig.suptitle('$\\it{KCNE1}$: matched-sample sensitivity analyses\nBars: nominal 95% CI; filled: corresponding BH < 0.05; open: BH ≥ 0.05',fontsize=14)
fig.savefig(D/'figures/Sensitivity_effects.png',dpi=200,bbox_inches='tight');fig.savefig(D/'figures/Sensitivity_effects.svg',bbox_inches='tight');plt.close(fig)
# Donor-level composition and retention, not pooled-cell pseudo replication.
don=read('donor_decontx_summary.tsv');comp=read('donor_grouped_composition.tsv')
fig,axes=plt.subplots(2,2,figsize=(14,9),layout='constrained')
control='#477D96';ipf='#C7584D';rng=np.random.default_rng(20261211)
ax=axes[0,0]
for j,sg in enumerate(['CellCycle','other_author_flags']):
 for k,g in enumerate(['Control','IPF']):
  a=comp[(comp.parent=='Macrophage_Alveolar')&(comp.subgroup==sg)&(comp.disease==g)]['fraction'].values*100
  x=j*3+k;ax.scatter(x+rng.uniform(-.12,.12,len(a)),a,s=13,c=control if k==0 else ipf,alpha=.65)
  ax.plot([x-.24,x+.24],[np.median(a)]*2,c='black',lw=2)
ax.set_xticks([.5,3.5],['Cell-cycle subclasses','Other author flags']);ax.set_ylabel('% of donor alveolar macrophages');ax.set_title('A  Author subclass composition',loc='left')
ax.legend(handles=[Line2D([0],[0],marker='o',ls='',color=control,label='Control'),Line2D([0],[0],marker='o',ls='',color=ipf,label='IPF')],frameon=False)
for ax,col,title in [(axes[0,1],'median_contamination','B  Estimated contamination'),(axes[1,0],'KCNE1_retention','C  $\\it{KCNE1}$ count retention')]:
 for j,state in enumerate(states):
  for k,(sc,g) in enumerate([('author','Control'),('author','IPF'),('merged','Control'),('merged','IPF')]):
   a=don[(don.parent==state)&(don.scheme==sc)&(don.disease==g)][col].dropna().values*100
   x=j*5+k
   ax.boxplot(a,positions=[x],widths=.65,showfliers=False,patch_artist=True,boxprops=dict(facecolor=control if g=='Control' else ipf,alpha=.8 if sc=='author' else .35),medianprops=dict(color='black'),whiskerprops=dict(lw=.8),capprops=dict(lw=.8))
 ax.set_xticks(np.arange(4)*5+1.5,['Classical','Nonclassical','Macrophages','Alveolar\nmacrophages']);ax.set_ylabel('%; donor-level summary');ax.set_ylim(-2,102);ax.set_title(title,loc='left')

ax=axes[1,1]
m=read('marker_retention_summary.tsv');markers=['KCNE1','LYZ','LST1','FCN1','FCGR3A','PPARG','FABP4','MARCO','SFTPC','SFTPA1','EPCAM','CD3D']
# Both diseases pooled here ONLY as median of donor ratios; no disease inference from heatmap.
dm=read('donor_marker_retention.tsv');a=dm[(dm.scheme=='author')&dm.parent.isin(states)&dm.gene.isin(markers)].pivot_table(index='gene',columns='parent',values='retention',aggfunc='median').reindex(index=markers,columns=states)
cmap=plt.get_cmap('Blues').copy();cmap.set_bad('#dddddd');im=ax.imshow(a.values,vmin=0,vmax=1,cmap=cmap,aspect='auto');ax.set_yticks(range(len(markers)),[r'$\it{'+g+'}$' for g in markers]);ax.set_xticks(range(4),['Classical','Nonclassical','Macrophages','Alveolar'],rotation=25,ha='right');ax.set_title('D  Marker count retention: author-label scheme',loc='left');fig.colorbar(im,ax=ax,label='Median donor corrected/raw count ratio')
fig.suptitle('Lung composition and DecontX diagnostics\nOriginal author labels retained; no new clustering\nBoxes within each type: author Control/IPF, then merged Control/IPF',fontsize=14)
fig.savefig(D/'figures/Composition_and_decontX.png',dpi=200,bbox_inches='tight');fig.savefig(D/'figures/Composition_and_decontX.svg',bbox_inches='tight');plt.close(fig)
