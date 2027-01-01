# Evidence partitions

The retained tip distances and resampling records come from the [earlier HADEAN CLOCK study](../THIRD_PARTY_NOTICES.md). The grouped paths and equal-weight estimates use the original labels. The executable workflow checks suffix partitions and labels against published sequences. The five labels refer to protein pairs in upstream part order. The accessions file records curated sequence anchors. The sequence manifest contains the 833 observed records and downstream data sources provide the unambiguous alignment record locations where accession links are absent.

refits.tsv records new optimisation, taxon/site perturbation and local searches. family_cv.tsv retains new predictive scores. refit_boot.tsv contains the new paired draws. rates.tsv and scenarios.tsv record the curated reference comparisons and context. The other EF tables are recovered numerical evidence. The structure map includes residue projections, PDB agreement and mask labels.

See the [provenance register](../validation/provenance.tsv) and [claim register](../supplementary/SUPPLEMENTARY_MAPPING.tsv). No source publication grants are assumed for alignments. Source alignment order and revision are part of the data definition.

The comparative replay reads profile_panel.tsv (all fit parameters, hashes and site scores) and profile_draws.tsv.gz (paired estimates). See S30–49 for transparent exports. EF_C60_pilot, conditional_audit and draw_checks record controls. rates is the realised-rate evidence set. excluded_rate_records contains the two historical exclusions. Third-party alignments remain upstream.


[Five alignment and branch-file pairs](data_sources.tsv) are pinned by commit and SHA-256. The [workflow](../validation/README.md) describes retrieval and local verification. [Sequence manifest](sequence_manifest.tsv) gives observed records. EF_structure_map.tsv gives per-site correspondences. The [robustness ledger](../supplementary/tables/S50.tsv) records the mask, topology and provenance of each sensitivity fit.
