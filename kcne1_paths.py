"""Portable paths shared by the reviewer-analysis scripts."""
from pathlib import Path
import os

def configured_path(name):
    value = os.environ.get(name)
    if not value:
        raise RuntimeError(f'Set {name}; see README.md. No analysis has started.')
    return Path(value).expanduser().resolve()

PROJECT_ROOT = configured_path('KCNE1_PROJECT_ROOT')
REPRO_ROOT = configured_path('KCNE1_REPRO_ROOT')
RUN_DIR = configured_path('KCNE1_RUN_DIR')

def manifest_entry(path):
    """Record an input relative to a declared root; never emit personal paths."""
    path = Path(path).resolve()
    for name, root in [('KCNE1_PROJECT_ROOT', PROJECT_ROOT),
                       ('KCNE1_REPRO_ROOT', REPRO_ROOT),
                       ('KCNE1_RUN_DIR', RUN_DIR)]:
        try:
            return {'root': name, 'path': path.relative_to(root).as_posix()}
        except ValueError:
            pass
    raise ValueError('Input lies outside all configured project roots')
