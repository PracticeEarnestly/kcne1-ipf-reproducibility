"""Bounded CPU jobs; no scientific parameter retry or selective library removal."""
from pathlib import Path
from paths import configured_path, RUN, AMBIENT_RUN, PRIMARY_LUNG, DEMOGRAPHICS, REPRO_ROOT
import subprocess,os,concurrent.futures,json,time
import pandas as pd

R=str(configured_path('KCNE1_DECONTX_RSCRIPT'))
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER=str(RUN/'empty_user_library'))
libraries=pd.read_csv(RUN/'inputs/libraries.tsv',sep='\t')
def execute(job):
    lib,scheme=job
    if (RUN/'decontx'/scheme/lib/'COMPLETE.txt').exists():
        return {'library':lib,'scheme':scheme,'exit_code':0,'seconds':0,'reused':True}
    log=RUN/'logs'/f'decontx_{scheme}_{lib}.log'
    start=time.time()
    with log.open('w') as f:
        res=subprocess.run([R,'--vanilla',str(Path(__file__).with_name('run_decontx_library.R')),str(RUN),lib,scheme],stdout=f,stderr=subprocess.STDOUT,env=env)
    row={'library':lib,'scheme':scheme,'exit_code':res.returncode,'seconds':time.time()-start}
    print(row,flush=True);return row
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--pilot',action='store_true');args=p.parse_args()
    if args.pilot:
        # One fixed alphabetic-first library per group; not chosen by KCNE1.
        chosen=[libraries[libraries.disease==g].sort_values('library').iloc[0]['library'] for g in ['Control','IPF']]
        jobs=[(lib,'author') for lib in chosen]
    else:jobs=[(lib,scheme) for scheme in ['author','merged'] for lib in libraries.library]
    with concurrent.futures.ThreadPoolExecutor(max_workers=2 if args.pilot else 12) as pool:
        rows=list(pool.map(execute,jobs))
    pd.DataFrame(rows).to_csv(RUN/'qa'/('pilot_jobs.tsv' if args.pilot else 'decontx_jobs.tsv'),sep='\t',index=False)
    if any(x['exit_code']!=0 for x in rows):raise SystemExit('Some libraries failed; do not silently exclude them.')
