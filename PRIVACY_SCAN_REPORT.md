# Code-only release checks

- The release contains source code, configuration, documentation, input/source manifests and environment records. It excludes manuscripts, reviewer response letters, figures, workbooks, count matrices, fitted models and donor-level records.
- Automated scans of the complete release tree checked for private local paths, email addresses, common credential patterns, selected personal identifiers and private-network addresses. No matching material was found. Pattern-based scanning cannot guarantee the absence of every possible sensitive item.
- Python and R syntax, JSON parsing, shell syntax and C++ syntax checks passed. The graphical abstract script generated a test PNG and SVG outside the repository; the PNG dimensions were 3840 × 2160. Source-map staged hashes were verified.
- No scientific analysis was rerun. These checks do not establish an independent raw-data-to-paper reproduction; see module READMEs for required inputs and historical environment limitations.
- This historical report describes the earlier release checks; see REVIEW_PACKAGE_NOTES.md for the later packaging checks.
