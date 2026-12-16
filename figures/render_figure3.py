"""Final two-panel Figure 3 covering classical and nonclassical monocytes.

No statistical model is fitted. Panel A reads the saved age/sex-adjusted
within-state results. Panel B is derived from archived donor-state libraries.
"""
from pathlib import Path
import argparse, hashlib, json, re, shutil, csv
from zipfile import ZipFile
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.legend_handler import HandlerBase
from matplotlib.text import Text
from PIL import Image, ImageOps, ImageDraw
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from kcne1_paths import PROJECT_ROOT, REPRO_ROOT, RUN_DIR, manifest_entry


class CappedBarHandle:
    def __init__(self, color='#334155', lw=1.0):
        self.color = color
        self.lw = lw


class CappedBarHandler(HandlerBase):
    def create_artists(self, legend, orig_handle, xdescent, ydescent, width, height, fontsize, trans):
        y = ydescent + height * 0.5
        x0 = xdescent + width * 0.12
        x1 = xdescent + width * 0.88
        cap = height * 0.34
        horiz = Line2D([x0, x1], [y, y], color=orig_handle.color, lw=orig_handle.lw, transform=trans)
        left_cap = Line2D([x0, x0], [y - cap, y + cap], color=orig_handle.color, lw=orig_handle.lw, transform=trans)
        right_cap = Line2D([x1, x1], [y - cap, y + cap], color=orig_handle.color, lw=orig_handle.lw, transform=trans)
        return [horiz, left_cap, right_cap]

from figure_style import apply_figure_style, NATURE_DOUBLE_COLUMN_IN, save_nature_figure
PACKAGE=REPRO_ROOT
ROOT=RUN_DIR/'rendered'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def writejson(path,obj):path.write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n')
def save(fig,name):
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    texts=[(t,t.get_window_extent(renderer)) for t in fig.findobj(Text) if t.get_visible() and t.get_text().strip()]
    outside=[t.get_text() for t,b in texts if b.x0<0 or b.y0<0 or b.x1>fig.bbox.x1 or b.y1>fig.bbox.y1]
    overlaps=[(a.get_text(),b.get_text()) for i,(a,ba) in enumerate(texts) for b,bb in texts[i+1:] if ba.overlaps(bb)]
    writejson(ROOT/'qa'/f'{name}_geometry.json',dict(outside=outside,text_overlaps=overlaps))
    assert not outside and not overlaps,(outside,overlaps)
    fig.savefig(ROOT/'figures'/f'{name}.svg', facecolor='white')
    fig.savefig(ROOT/'figures'/f'{name}.png', dpi=600, facecolor='white')
    with Image.open(ROOT/'figures'/f'{name}.png') as im:
        rgb=im.convert('RGB');rgb.save(ROOT/'figures'/f'{name}.tiff',compression='tiff_lzw',dpi=(600,600))
        preview=ImageOps.contain(rgb,(1250,1650));preview.save(ROOT/'qa'/f'{name}_preview.png')
        for letter,box in {'A':(0,0,1,.45),'B':(0,.40,1,1)}.items():
            crop=rgb.crop(tuple(round(v*(im.width if i%2==0 else im.height)) for i,v in enumerate(box)))
            ImageOps.contain(crop,(1450,1000)).save(ROOT/'qa'/f'{name}_{letter}.png')
    plt.close(fig)

def render():
    for d in ['figures','data','qa']:(ROOT/d).mkdir(parents=True,exist_ok=True)
    source=RUN_DIR/'lung/results/KCNE1_within_state_DESeq2.tsv'
    lung=pd.read_csv(source,sep='\t')
    lung=lung.loc[lung.model.eq('age_sex_adjusted') & lung.cell_type.isin(['cMonocyte','ncMonocyte','Macrophage_Alveolar'])].copy()
    lung=lung.set_index('cell_type').loc[['cMonocyte','ncMonocyte','Macrophage_Alveolar']].reset_index()
    lung=lung.rename(columns={'cell_type':'subtype','log2FoldChange':'log2FC'})
    lung['display_subtype']=lung.subtype.map({'cMonocyte':'Classical monocytes','ncMonocyte':'Nonclassical monocytes','Macrophage_Alveolar':'Alveolar macrophages'})
    lung.to_csv(ROOT/'data/Figure3A_adjusted_source.tsv',sep='\t',index=False)
    libraries=pd.read_csv(PACKAGE/'data/processed/round5_nb_full_residuals.tsv',sep='\t',dtype={'subject':str})
    libraries['display_log2CPM']=np.log2(libraries.KCNE1_count/libraries.library_size*1e6+1)
    comparison_specs=[dict(key='classical',denominator_code='cMonocyte',denominator='Classical monocytes'),dict(key='nonclassical',denominator_code='ncMonocyte',denominator='Nonclassical monocytes')]
    paired_rows=[]
    paired_wide={}
    for spec in comparison_specs:
        subset=libraries.loc[libraries.cell_type.isin([spec['denominator_code'],'Macrophage_Alveolar'])]
        wide=subset.pivot(index=['subject','disease'],columns='cell_type',values='display_log2CPM').dropna()
        wide['paired_difference']=wide.Macrophage_Alveolar-wide[spec['denominator_code']]
        paired_wide[spec['key']]=wide
        for (subject,disease),row in wide.iterrows():
            paired_rows.append(dict(
                comparison=spec['key'],subject=subject,disease=disease,
                numerator='Alveolar macrophages',denominator=spec['denominator'],
                numerator_log2CPM=row.Macrophage_Alveolar,
                denominator_log2CPM=row[spec['denominator_code']],
                paired_difference=row.paired_difference))
    paired_long=pd.DataFrame(paired_rows)
    paired_long.to_csv(ROOT/'data/Figure3B_two_monocyte_paired_differences.tsv',sep='\t',index=False)
    assert paired_long.groupby(['comparison','disease']).size().to_dict()=={
        ('classical','Control'):26,('classical','IPF'):32,
        ('nonclassical','Control'):19,('nonclassical','IPF'):25}
    summaries=[]
    apply_figure_style(frame='open', sizes=(7,6,5), grid=False)
    plt.rcParams.update({'svg.hashsalt':'KCNE1-Nature-Figure3-two-panel','savefig.bbox':None})
    fig=plt.figure(figsize=(NATURE_DOUBLE_COLUMN_IN,5.20))
    def title(letter,y,text):
        fig.text(.025,y,letter.lower(),fontsize=8,weight='bold',va='top')
        fig.text(.07,y-.002,text,fontsize=7,va='top')
    title('a',.97,'Age- and sex-adjusted lung KCNE1 associations (DESeq2)')
    # Exact donor counts, P values and FDRs are retained in Table 1.  Panel A
    # therefore carries only the pattern-defining effect estimates and CIs.
    a=fig.add_axes([.24,.655,.46,.25])
    a.set_ylim(-.5,2.75)
    assert list(lung.subtype)==['cMonocyte','ncMonocyte','Macrophage_Alveolar']
    for y,(_,r) in zip([2,1,0],lung.iterrows()):
        artist=a.errorbar(r.log2FC,y,xerr=[[r.log2FC-r.CI_low],[r.CI_high-r.log2FC]],fmt='o',color='#C94C4C' if r.log2FC>=0 else '#43778D',mfc=('#C94C4C' if r.log2FC>=0 else '#43778D') if r.FDR_genomewide<.05 else 'white',mew=1.0,ms=4,capsize=2,lw=1)
        assert np.allclose(np.asarray(artist.lines[0].get_xdata(),dtype=float),[r.log2FC])
        assert np.allclose(artist.lines[2][0].get_segments()[0][:,0],[r.CI_low,r.CI_high])
    a.set(yticks=[2,1,0],yticklabels=lung.display_subtype,xlim=(-1.35,1.65),xticks=[-1,-.5,0,.5,1,1.5],xlabel='log₂ fold change (IPF − control)')
    a.tick_params(axis='y',length=0,pad=6);a.axvline(0,color='.6',lw=.65,ls='--');a.spines[['top','right','left']].set_visible(False)

    for _,r in lung.iterrows():
        assert a.get_xlim()[0]<r.CI_low<r.CI_high<a.get_xlim()[1], 'CI outside axis'
    leg_color='#334155'
    leg=a.legend(
        [
            Line2D([0],[0],marker='o',linestyle='none',color=leg_color,markerfacecolor=leg_color,markeredgewidth=1.0,markersize=4.2),
            Line2D([0],[0],marker='o',linestyle='none',color=leg_color,markerfacecolor='white',markeredgewidth=1.0,markersize=4.2),
            CappedBarHandle(color=leg_color,lw=1.0),
        ],
        ['Genome-wide BH-FDR < 0.05','Genome-wide BH-FDR ≥ 0.05','Nominal 95% Wald CI'],
        handler_map={CappedBarHandle:CappedBarHandler()},
        loc='center left',bbox_to_anchor=(1.04,0.50),
        frameon=True,facecolor='#F8FAFC',edgecolor='#CBD5E1',framealpha=1.0,
        fontsize=5.6,handlelength=1.7,handletextpad=0.65,labelspacing=0.65,borderpad=0.65,
    )
    leg.get_frame().set_linewidth(0.55)

    title('b',.56,'Within-donor expression differences')
    colors=['#667085','#C94C4C']
    b_axes=[]
    for j,spec in enumerate(comparison_specs):
        b=fig.add_axes([.12+j*.45,.13,.36,.335])
        b_axes.append(b)
        wide=paired_wide[spec['key']]
        for i,group in enumerate(['Control','IPF']):
            sub=wide.xs(group,level='disease').sort_values(['paired_difference'])
            vals=sub.paired_difference.to_numpy()
            positions=[]
            for y in vals:
                offsets=[0]+[sign*k*.022 for k in range(1,18) for sign in [-1,1]]
                x=next(o for o in offsets if all(abs(y-y0)>.21 or abs(o-x0)>.020 for x0,y0 in positions))
                positions.append((x,y))
            artist=b.scatter([i+x for x,y in positions],vals,s=15,c=colors[i],alpha=.85,edgecolors='white',linewidths=.30,zorder=3)
            assert np.array_equal(np.asarray(artist.get_offsets())[:,1],vals)
            q1,med,q3=np.quantile(vals,[.25,.5,.75],method='linear')
            center=i+.23
            b.plot([center,center],[q1,q3],c='black',lw=2.0,zorder=4)
            b.plot([center-.05,center+.05],[med,med],c='black',lw=1.6,zorder=5)
            summaries.append(dict(
                comparison=spec['key'],disease=group,n=len(vals),median=med,
                q1=q1,q3=q3,min=float(vals.min()),max=float(vals.max())))
        counts=wide.groupby(level='disease').size().to_dict()
        b.axhline(0,color='.55',lw=.7,ls='--',zorder=1)
        b.set(
            xlim=(-.32,1.40),ylim=(-1.6,6.5),xticks=[0,1],
            xticklabels=[f"Control\n(n = {counts['Control']})",f"IPF\n(n = {counts['IPF']})"],
            yticks=[-1,0,2,4,6])
        if j==0:b.set_ylabel('Within-donor Δ log₂(CPM + 1)')
        else:b.tick_params(axis='y',labelleft=False)
        b.spines[['top','right']].set_visible(False);b.grid(axis='y',color='.93',lw=.5);b.set_axisbelow(True)
        fig.text(.12+j*.45,.505,f"Alveolar macrophages − {spec['denominator']}",fontsize=6)
    fig.text(.12,.035,'Each point: one donor; black marks: median and interquartile range',fontsize=6)
    pd.DataFrame(summaries).to_csv(ROOT/'data/Figure3B_descriptive_summaries.tsv',sep='\t',index=False)

    save(fig,'Figure3')

if __name__=='__main__':render()
