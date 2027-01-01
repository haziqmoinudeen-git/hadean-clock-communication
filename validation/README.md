# Reproducing HADEAN CLOCK

Run from the root with the environment in the [quick start](../README.md). The archived build used [these software versions](../software_versions.tsv). The optional [Conda environment](../environment.yml) also requests IQ-TREE 1.6.12. Use the Python quick start for routine verification.

| Command | Scope |
| --- | --- |
| `bash reproduce.sh verify` | SHA-256 integrity of retained scientific files and scripts |
| `bash reproduce.sh` | Check inputs, replay the analysis, validate the publication and recheck hashes |
| `bash reproduce.sh results` | Recalculate the comparative and chronological outputs |
| `bash reproduce.sh tables` | Regenerate the derived tables, workbook, data dictionary and figure mapping |
| `bash reproduce.sh figures` | Draw the analysis plates, supplementary plots and panel sources |
| `bash reproduce.sh manuscript` | Typeset the preprint with pdfLaTeX, three passes |

Use Bash, GNU sha256sum and Python with assertions enabled. Allow several minutes for the default checks. Use a fresh checkout for optional builds. Office and vector graphics metadata can change file checksums. The default run checks the distributed versions. After a separate publication build, restore the distributed binaries in your disposable checkout before verifying the original checksums. The workbook incorporates archived sensitivity exports alongside regenerated tables.

The author-provided PNGs sit directly in [figures](../figures). Plotting writes to main, panels, source_data and supplementary within that directory. The analysis plates are separate renders. The two PNGs supplied with the preprint are the reference for its typography and image placement.

The [preprint](../manuscript/manuscript.tex) uses an embedded bibliography. Install TeX Live with newtx, sourcesans, titlesec, fancyhdr, microtype, caption and cite. Rebuild the editable supplement with LibreOffice using `libreoffice --headless --convert-to pdf --outdir supplementary supplementary/Supplement.docx`. The supplement has its own numbered references. For model definitions see [S49](../supplementary/tables/S49.tsv) and the LG and profile mixture articles in the main bibliography.

## From fitted trees to rates

1. Read the [fit parameters](../data/profile_panel.tsv) with the [trees](../03_PHYLOGENETICS). S33 contains the full fits. S34 links the trained models to their records. Fixed paths and within-copy means determine the divergence ratios.
2. S30–S32 document held-out columns and predictive scores. Aggregate each column once, then apply the tie rule in the [methods](../supplementary/SUPPLEMENTARY_METHODS.md). S35–S39 retain paired draws and likelihood checks. These intervals condition on the fitted model and topology.
3. The [analysis](../scripts/analysis.py) transforms the ratios and paired draws over the complete age and delay grids. S13 and S14 give the forward and inverse calculations.
4. Run `python scripts/ef_robustness.py check` to verify S50 alone. The 103 records include reused trees, alternative weightings and 48 additional unique trees. Compare the copy and domain splits before interpreting an edge. Where a search loses the required groups, its geometric distance cannot establish the same ancestral contrast.

## Sequence inputs and optional inference

S20 records ten input hashes. To audit a local set, place the five PHYLIP alignments and five BV files directly in external/ and run `python scripts/retrieve.py --flat`. This checks all five families and 1,230 paths. Alternatively, `python scripts/retrieve.py` requests the pinned upstream inputs and model parameters over HTTPS. Availability depends on the source servers. The cache is ignored by Git.

For optional computation, use a separate checkout and IQ-TREE 1.6.12 on PATH. Set IQTREE to its absolute executable if needed. After retrieval, `python scripts/refit.py` fits LG and C20. The four non-EF families use `python scripts/folds.py` for the baseline partitions. The additional fixed-topology jobs are defined in [complete.py](../scripts/complete.py). S34 records about 3.85 CPU hours across the 100 fits. Allow four concurrent processes for baseline fitting and up to five for the extension. Conditional resampling and sensitivity searches require additional time. S50 records runtimes for individual searches.

The replay uses retained likelihoods, branch records, masks and site draws. Historical EF optimisations, structural mapping, realignments, expanded ATP sampling and the original site optimisation environment rely on archived evidence. Source labels H/ and external/ in S50 identify historical fit files. EF_ORIGIN and EF_FITS are optional archive locations for source reconstruction. The archive-dependent export functions require original reports. They write study inputs and should be run only in a separate working checkout. The default workflow needs neither archive.

[Analysis provenance](provenance.tsv) · [Software versions](../software_versions.tsv) · [Input rights](../THIRD_PARTY_NOTICES.md)

## Checking placement and model sources

The workbook index identifies inputs by path. The [mapping](../supplementary/SUPPLEMENTARY_MAPPING.tsv) records the supporting tables and plotting scripts. Its literature numbers refer to the supplementary bibliography. The [analysis manifest](provenance.tsv) identifies the analysis and scripts associated with each listed file. Script names are relative to the [scripts directory](../scripts). For the 17 numerical inputs and 27 EF trees inherited from [HADEAN CLOCK](../THIRD_PARTY_NOTICES.md), the source columns identify the observation or fit and the SHA-256 of the upstream record. Three tables use selected fields or different formatting. Compare their distributed bytes using the sha256 column. The other 41 entries match their source digests. Blank source columns indicate that no separate upstream digest is recorded.

The [checksum list](checksums.sha256) covers the complete distribution except the list itself. S20 records the hashes of the third-party sequence and tree inputs. S50 identifies the alignment, model, search and topology for each robustness fit. Its archive labels distinguish fits that used different input files.

For optional full-data and training fits after the five alignment and branch pairs have been staged in external/, the following entry points run IQ-TREE. Use a fresh external/ directory for a new run. Baseline fitting uses the fixed EF topology. S34 identifies the particular fit records reused for the study.

```bash
python scripts/refit.py
python scripts/folds.py
WORKERS=5 python scripts/complete.py
```

For interrupted fitting, [resume.py](../scripts/resume.py) schedules missing tree fits. [monitor.py](../scripts/monitor.py) periodically scores completed fits until all 100 reports are present. The collector also expects older EF reports for remaining folds and model fits. The fit commands populate external/ only. To compare new estimates, match family, model and fold to S34 and check the input hashes, topology and fitted log likelihood. The S50 command field and Methods describe the separate sensitivity experiments. Optimisation seeds, retained versions and alignment provenance are specific to each experiment.
