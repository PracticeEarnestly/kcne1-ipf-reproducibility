"""Explicit portable input roots for the frozen discovery-blood sensitivity."""
from pathlib import Path
import os

CODE = Path(__file__).resolve().parents[1]
def configured(name):
    value = os.environ.get(name)
    if not value:
        raise RuntimeError(f'Set {name}; see sensitivity/blood_ambient/README.md.')
    return Path(value).expanduser().resolve()

REPRO = configured('KCNE1_REPRO_ROOT')
BASE = REPRO / 'data/processed'
H5 = configured('KCNE1_BLOOD_H5AD')
EQTLGEN = configured('KCNE1_EQTLGEN')
FINNGEN_R5 = configured('KCNE1_FINNGEN_R5')
BASELINE_R5 = configured('KCNE1_BLOOD_BASELINE_R5')
RUN = Path(os.environ['KCNE1_BLOOD_AMBIENT_RUN']).expanduser().resolve() if os.environ.get('KCNE1_BLOOD_AMBIENT_RUN') else configured('KCNE1_RUN_DIR') / 'blood_ambient'
REVIEW = RUN / 'summaries'
for forbidden in (CODE, REPRO):
    if RUN == forbidden or forbidden in RUN.parents:
        raise RuntimeError('The writable output root must be outside the code and accepted input trees.')

INPUTS = {
    'KCNE1_BLOOD_H5AD': H5,
    'KCNE1_EQTLGEN': EQTLGEN,
    'KCNE1_FINNGEN_R5': FINNGEN_R5,
    'KCNE1_BLOOD_BASELINE_R5': BASELINE_R5,
    'KCNE1_REPRO_ROOT': REPRO,
}
def input_record(path):
    path = Path(path).resolve()
    for key, target in INPUTS.items():
        if key != 'KCNE1_REPRO_ROOT' and path == target:
            return {'root': key, 'path': '.'}
    return {'root': 'KCNE1_REPRO_ROOT', 'path': path.relative_to(REPRO).as_posix()}

def resolve_input(root, relative):
    if root == 'KCNE1_REPRO_ROOT':
        return REPRO / relative
    if relative != '.':
        raise ValueError('File-valued input variables must use the . relative marker.')
    return INPUTS[root]

def executable(variable):
    value = os.environ.get(variable)
    if not value:
        raise RuntimeError(f'Set {variable} to the pinned interpreter; no model has started.')
    return value

def decontx_r(): return executable('KCNE1_DECONTX_RSCRIPT')
def deseq_r(): return executable('KCNE1_DESEQ2_RSCRIPT')
def voom_r(): return executable('KCNE1_VOOM_RSCRIPT')
