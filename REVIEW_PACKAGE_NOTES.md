# Code review package scope

This package contains code, configuration, source/input manifests, observed environment records and documentation. Manuscripts, figures, tables, donor-level records, input matrices and fitted objects are not included. Public accessions and scientific labels are preserved. Required processed inputs and historical fits are not distributed; consult the module READMEs and manifests.

This release contains the code previously prepared for editorial review. No end-to-end analysis was run for this package. OmicVerse 1.7.9 was independently tested with the current Figure 2 renderer and archived inputs; the resulting PNG matched the submitted Figure 2 byte for byte. A historical 2.4.3 runtime JSON is retained as provenance. The exact original rendering environment is not inferred from the successful rerun.

This code release does not distribute the external inputs or fitted objects. Publication and archiving are separate from scientific reproducibility; verification details and scope are described below.

The earlier review-only package check parsed 52 Python files, 4 shell scripts, 5 JSON files and the C++ source; R was not parsed at that stage. The subsequent manuscript-module packaging check parsed all 69 Python files, 40 R files (R 4.1.3), 8 JSON files, 4 shell scripts, both notebooks and the C++ source. These are syntax checks; no scientific model or notebook was run.

For public release, a small number of scripts use sanitized aliases for historical input paths; statistical model code was not changed. The review-copy README was updated to remove unnecessary repository identifiers and document the Figure 2 reproduction and historical runtime record; stale package-level checksums and an earlier privacy report were replaced by current records. Public study accessions and MIT license were retained.

The numbered notebooks call the existing module scripts and default to command previews. The eight notebooks passed `nbformat` validation and default-mode execution with `nbclient`; this did not execute scientific workflows, download data or rerender figures. Notebook outputs are not saved in the repository.
