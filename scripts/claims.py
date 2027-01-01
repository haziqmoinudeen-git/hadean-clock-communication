from analysis import *
claims="""C01|Both copies have representation across the cellular split|1|A|S2|01,02,18,20|sequence_manifest|data/sequence_manifest.tsv|1–6|counts checked
C02|Mean daughter distance is half the edge|1|A|S2|05,18,19,44|profile_panel|figures/source_data/1A.tsv|1|tree replay
C03|Five selected ratios and their distances|1|C|S1|05,33,43|profile_panel|figures/source_data/1C.tsv|7|direct distances
C04|Conditional paired ranges|1|C|S4|35,36,37,48|profile_draws.tsv.gz|supplementary/tables/S36.tsv|7|draw percentiles
C05|EF leads every series and effects differ in sign|1|B|S1|33,43|profile_panel|figures/source_data/1B.tsv|7|ranking
C06|Predictive selection across all families|1|B|S1|30,31,32,33,34,47,49|profile_panel|supplementary/tables/S33.tsv|7|fold sums
C07|EF structural and taxon sensitivity|1|C|S3|03,04,11,21,25,28|EF_structure_map|supplementary/tables/S21.tsv|1|retained fits
C08|Topology sensitivity|1|A|S2|06,10,44|EF_topology_splits|03_PHYLOGENETICS/free.nwk|1|splits
C09|Paired edge and scale calibration|1|C|S4|38,39,40|conditional_audit|supplementary/tables/S39.tsv|7|matched pilot
C10|Earth reference and assumed delay|2|A|S6|29,45|scenarios|figures/source_data/2A.tsv|13|dates and units
C11|Five point trajectories conditional on duplication at 4.33 Ga|2|B|S6|13,35,36,45|profile_panel|figures/source_data/2B.tsv|6|point ratios and supplementary endpoints
C12|Two-dimensional rate classes and invalid windows|2|C|S6|13,29,43|profile_panel|figures/source_data/2C.tsv|13|valid domain and analytic contours
C13|Conditional duplication ages and delays|2|B|S6|14,46|profile_panel|supplementary/tables/S46.tsv|6|inverse check
C14|Site simulation and conventional reference|1|B|S3|26,33|profile_panel|supplementary/tables/S26.tsv|7|archived controls
C16|Source paths and pruned alignments|1|A|S2|02,18,19,20|sequence_manifest|supplementary/tables/S18.tsv|6|1230 distances
C17|Effect of the start and chemistry assumptions|2|A|S6|13,29,45|scenarios|supplementary/tables/S45.tsv|8|scenario and date checks
C18|Copy-specific distances and resampling limits|1|C|S4|05,35,36,37,38,48|profile_panel|supplementary/tables/S35.tsv|7|endpoint check
C19|ATP copy identity and representation|1|A|S2|01,02,17,44|sequence_manifest|supplementary/tables/S02.tsv|9|panel register
C15|Copy weighting and LG resampling|1|C|S3|05,09,22,42,43|refit_boot|supplementary/tables/S43.tsv|7|paired LG
"""
entries=[]
for line in claims.splitlines():
    code,text,figure,panel,supp,items,src,out,cite,verdict=line.split('|')
    codepath='analysis.py comparison_tables.py atlas.py panel_outputs.py artwork.py'
    if code in ['C02','C03','C04','C05','C06','C09','C10','C11','C12']:codepath+=' compare.py exact_prediction.py conditional.py'
    if code in ['C02','C03','C05']:codepath+=' refit.py resample.py sensitivity.py'
    if code in ['C01','C04','C16']:codepath+=' retrieve.py'
    if code=='C04':
        src=next(Path('data').glob('profile_*.gz')).name
    entries.append([code,text,figure,panel,supp,','.join('S'+i for i in items.split(',')),' '.join('scripts/'+f for f in codepath.split()),'data/'+src+('' if src.endswith('.gz') else '.tsv'),out,cite,verdict])
save(pd.DataFrame(entries,columns='claim_id claim main_figure panel supplementary_figure supplementary_table script input output literature validation'.split()),'supplementary/SUPPLEMENTARY_MAPPING.tsv')
