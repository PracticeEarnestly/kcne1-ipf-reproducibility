from pathlib import Path
import subprocess,os,concurrent.futures,time,pandas as pd
from blood_paths import RUN as R, CODE, decontx_r
exe=decontx_r()
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/nonexistent')
def run(job):
 lib,scheme=job;out=R/'decontx'/scheme/lib
 if (out/'COMPLETE.txt').exists():return dict(library=lib,scheme=scheme,code=0,reused=True)
 t=time.time()
 with (R/'logs'/f'decontx_{scheme}_{lib}.log').open('w') as f:p=subprocess.run([exe,'--vanilla',str(CODE/'scripts/decontx.R'),str(R),lib,scheme],env=env,stdout=f,stderr=subprocess.STDOUT)
 row=dict(library=lib,scheme=scheme,code=p.returncode,seconds=time.time()-t);print(row,flush=True);return row
if __name__=='__main__':
 libs=pd.read_csv(R/'inputs/libraries.tsv',sep='\t')
 jobs=[(lib,scheme) for lib in libs.library for scheme in ['broad','merged']]
 with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:rows=list(pool.map(run,jobs))
 pd.DataFrame(rows).to_csv(R/'qa/decontx_jobs.tsv',sep='\t',index=False)
 assert all(x['code']==0 for x in rows)
