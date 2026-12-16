"""Actual dependency-ordered driver; check-inputs never fits models."""
from pathlib import Path
import argparse,csv,hashlib,os,subprocess,sys
sys.dont_write_bytecode=True
sys.path.insert(0,str(Path(__file__).resolve().parent/'scripts'))
from blood_paths import CODE,RUN,REVIEW,resolve_input,decontx_r

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('stage',choices=['check-inputs','prepare','raw-models','decontaminate','aggregate','corrected-models','screen','summarize','qa','plots','all'])
p.add_argument('--verify-hashes',action='store_true',help='Read external files and compare all archived input SHA-256 values; no models are run.')
a=p.parse_args()
inputs=list(csv.DictReader((CODE/'manifests/INPUTS.tsv').open(),delimiter='\t'))
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for part in iter(lambda:f.read(8*1024*1024),b''):h.update(part)
    return h.hexdigest()
for row in inputs:
    f=resolve_input(row['root'],row['path'])
    if not f.is_file():raise FileNotFoundError(f"Missing input: {row['root']} / {row['path']}")
    if a.verify_hashes and row['sha256'] and sha(f)!=row['sha256']:
        raise RuntimeError(f"Input hash mismatch: {row['root']} / {row['path']}")
if a.stage=='check-inputs':
    print(f'{len(inputs)} required inputs available; hashes checked: {a.verify_hashes}; no analysis started.')
    raise SystemExit(0)
for name in ['inputs/libraries','qa','logs','provenance','results','decontx','summaries/tables','summaries/figures']:(RUN/name).mkdir(parents=True,exist_ok=True)
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/nonexistent')
python=sys.executable
commands={
'prepare':[python,str(CODE/'scripts/prepare.py')],
'raw-models':[python,str(CODE/'scripts/statistics.py'),'raw'],
'decontaminate':[python,str(CODE/'scripts/dispatch.py')],
'aggregate':None,
'corrected-models':[python,str(CODE/'scripts/statistics.py'),'corrected'],
'screen':[python,str(CODE/'scripts/genetic_screen.py')],
'summarize':[python,str(CODE/'scripts/summarize.py')],
'qa':[python,str(CODE/'scripts/qa.py')],
'plots':[python,str(CODE/'scripts/plots.py')],
}
for stage in commands if a.stage=='all' else [a.stage]:
    cmd=commands[stage] if stage!='aggregate' else [decontx_r(),'--vanilla',str(CODE/'scripts/aggregate.R'),str(RUN)]
    print('Running',stage,flush=True)
    with (RUN/'logs'/f'driver_{stage}.log').open('w') as out:
        subprocess.run(cmd,env=env,stdout=out,stderr=subprocess.STDOUT,check=True)
print('Requested stages completed. This is sensitivity analysis, not independent replication.')
