"""R6 display-only entry point; no DE, enrichment, clustering or new embedding."""
from pathlib import Path
import argparse,json,importlib.util,shutil
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from PIL import Image
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from kcne1_paths import PROJECT_ROOT, REPRO_ROOT, RUN_DIR, manifest_entry
ROOT=REPRO_ROOT;CODE=ROOT/'data/processed';TABLE=ROOT/'results/tables'
ORDER=['Classical_Monocyte','Intermediate_Monocyte','Nonclassical_Monocyte','DC','Monocyte_platelet_mixed','Monocyte_T_NK_mixed','Monocyte_B_mixed']
LABELS=['Classical monocytes','Intermediate monocytes','Nonclassical monocytes','DC','Monocyte–platelet mixed','Monocyte–T/NK mixed','Monocyte–B mixed']
COLORS=['#0072B2','#E69F00','#009E73','#CC79A7','#56B4E9','#7B61A8','#6B6B6B']
STRATA=['Not detected','Low','High'];EXPR_COLORS=['#D9D9D9','#6BAED6','#CB181D']

def frame(ax,data):
    x=data.UMAP1;y=data.UMAP2
    ax.set(xlim=(x.min()-.06*np.ptp(x),x.max()+.06*np.ptp(x)),
           ylim=(y.min()-.09*np.ptp(y),y.max()+.06*np.ptp(y)),xticks=[],yticks=[])
    ax.set_aspect('equal');ax.spines[:].set_visible(False)
    for end in [(.2,.06),(.07,.20)]:
        ax.annotate('',xy=end,xytext=(.07,.06),xycoords='axes fraction',arrowprops={'arrowstyle':'->','lw':.6})
    ax.text(.145,.00,'UMAP 1',transform=ax.transAxes,ha='center',va='top',fontsize=6)
    ax.text(.005,.135,'UMAP 2',transform=ax.transAxes,rotation=90,ha='center',va='center',fontsize=6)

def strata_table(data,key):
    t=data.groupby([key,'KCNE1_stratum'],observed=True).size().rename('n_cells').reset_index()
    t['denominator']=t.groupby(key).n_cells.transform('sum')
    t['percent']=100*t.n_cells/t.denominator
    return t

def stack(ax,t,key,order,labels,xlabel):
    p=t.pivot(index=key,columns='KCNE1_stratum',values='percent').reindex(index=order,columns=STRATA).fillna(0)
    assert np.allclose(p.sum(axis=1),100)
    y=np.arange(len(order));left=np.zeros(len(order))
    for state,color in zip(STRATA,EXPR_COLORS):
        ax.barh(y,p[state],left=left,height=.64,color=color,edgecolor='white',lw=.3);left+=p[state]
    ax.set(yticks=y,yticklabels=labels,xlim=(0,100),ylim=(len(order)-.5,-.5),xlabel=xlabel)
    ax.set_xticks([0,25,50,75,100]);ax.tick_params(axis='y',length=0)
    ax.spines[['top','right','left']].set_visible(False)
