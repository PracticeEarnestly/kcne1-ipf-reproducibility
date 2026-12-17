#!/usr/bin/env python3
"""Explicit, opt-in model replay from bundled accepted count inputs.

Not run during archival. Specify an existing compatible Rscript. Results go to
a new directory and must be compared with reference values before acceptance.
"""
from pathlib import Path
import argparse,json,os,shutil,subprocess
ROOT=Path(__file__).resolve().parent

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('target',choices=['all-pbmc','broad-parent','broad-adjusted','broad-unadjusted','marker-monocyte-states','external-GSE249513','external-GSE264196','lung-nb','lung-voom'])
    p.add_argument('--rscript',default='Rscript');p.add_argument('--execute',action='store_true')
    a=p.parse_args();env=os.environ.copy();data=Path(env.get('KCNE1_PROCESSED_DIR', str(ROOT/'data/processed')));run=Path(env.get('KCNE1_MODEL_OUTPUT_ROOT', str(ROOT/'reproduced/models')))/a.target
    if a.target=='all-pbmc':
        command=[a.rscript,str(ROOT/'code/03_pbmc_models/04_all_pbmc_deseq2.R'),str(run),str(run/'environment')]
    elif a.target=='broad-parent':
        command=[a.rscript,str(ROOT/'code/03_pbmc_models/06_broad_monocyte_parent_deseq2.R'),str(run)]
    elif a.target.startswith('broad-'):
        env['KCNE1_COMPACT_INPUT_DIR']=str(data)
        command=[a.rscript,str(ROOT/'code/03_pbmc_models/01_broad_deseq2.R'),a.target.split('-')[1],str(run)]
    elif a.target=='marker-monocyte-states':
        command=[a.rscript,str(ROOT/'code/02_pbmc_doublets/17_manual_monocyte_state_two_models.R'),str(data/'manual_monocyte_states'),str(run/'tables')]
    elif a.target.startswith('external-'):
        acc=a.target.split('-')[1]
        external_data=Path(os.environ.get('KCNE1_EXTERNAL_INPUT_DIR', str(data/'external')))
        command=[a.rscript,str(ROOT/'code/04_external_pbmc/02_deseq2.R'),str(external_data/f'{acc}_classical_monocyte_pseudobulk_counts.tsv.gz'),str(external_data/f'{acc}_classical_monocyte_pseudobulk_coldata.tsv'),str(run)]
    elif a.target=='lung-nb':command=[a.rscript,str(ROOT/'code/07_lung_models/03_nb_interaction.R'),str(run)]
    else:
        env['KCNE1_SOURCE_ROOT']=str(data/'lung')
        command=[a.rscript,str(ROOT/'code/07_lung_models/02_voom_sensitivity.R'),str(run)]
    print('Command:',json.dumps(command))
    if not a.execute:
        print('NOT EXECUTED. Add --execute only for an intentional model replay.');return
    if run.exists():raise FileExistsError('Choose a clean checkout; refusing to overwrite prior model outputs: '+str(run))
    for d in ['tables','evidence','logs','models','qa','environment','manifests']:(run/d).mkdir(parents=True,exist_ok=True)
    if a.target=='all-pbmc':
        for name in ['all_PBMC_donor_raw_counts.tsv.gz','all_PBMC_donor_coldata.tsv']:shutil.copy2(data/'all_pbmc'/name,run/name)
    if a.target=='broad-parent':
        for name in ['broad_monocytes_counts.tsv.gz','broad_monocytes_coldata.tsv']:shutil.copy2(data/'broad_monocytes_parent'/name,run/name)
    if a.target=='lung-nb':shutil.copy2(data/'GSE136831_KCNE1_interaction_model_input.tsv',run/'evidence/GSE136831_KCNE1_interaction_model_input.tsv')
    subprocess.run(command,env=env,check=True,cwd=run)

if __name__=='__main__':main()
