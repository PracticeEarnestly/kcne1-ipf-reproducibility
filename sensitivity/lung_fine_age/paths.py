"""Explicit data/output roots. Inputs are not bundled with the source code."""
from pathlib import Path
import os

def configured_path(name):
    value = os.environ.get(name)
    if not value:
        raise RuntimeError(f"Set {name}; see this module's README.md")
    return Path(value).expanduser().resolve()

AMBIENT_RUN = configured_path("KCNE1_LUNG_AMBIENT_RUN")
RUN = configured_path("KCNE1_LUNG_FINE_RUN")
REPRO_ROOT = configured_path("KCNE1_REPRO_ROOT")
DEMOGRAPHICS = configured_path("KCNE1_LUNG_DEMOGRAPHICS")
PRIMARY_LUNG = configured_path("KCNE1_PRIMARY_LUNG_RESULTS")
