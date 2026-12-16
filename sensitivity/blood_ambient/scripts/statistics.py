from pathlib import Path
import subprocess,os,concurrent.futures,pandas as pd,sys,time
from blood_paths import RUN as R, CODE, deseq_r, voom_r
mode=sys.argv[1]
assert mode in ("raw", "corrected")
comp=pd.read_csv(R/'inputs/pseudobulk_coldata.tsv',sep='\t').compartment.unique().tolist()
exes={'deseq':deseq_r(),'voom':voom_r()}
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/nonexistent')
if mode=='raw':jobs=[('deseq',s,'raw') for s in comp]
else:jobs=[('deseq',s,v) for s in comp for v in ['decontx_broad','decontx_merged']]+[('voom',s) for s in comp]
def execute(job):
 method=job[0];t=time.time()
 with (R/'logs'/('_'.join(job)+'.log')).open('w') as f:res=subprocess.run([exes[method],'--vanilla',str(CODE/'scripts'/f'{method}.R'),str(R),*job[1:]],env=env,stdout=f,stderr=subprocess.STDOUT)
 row={'job':'_'.join(job),'code':res.returncode,'seconds':time.time()-t};print(row,flush=True);return row
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:rows=list(pool.map(execute,jobs))
pd.DataFrame(rows).to_csv(R/'qa'/f'statistics_{mode}.tsv',sep='\t',index=False)
assert all(x['code']==0 for x in rows)
