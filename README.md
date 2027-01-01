# Deep ancestral protein divergences reveal rate requirements for Hadean evolution

**HADEAN CLOCK** &nbsp; · &nbsp; Haziq Moinudeen · Alp Duygu<br>
University College London

[Read the preprint](manuscript/manuscript.pdf) · [Supplementary Methods](supplementary/Supplement.pdf) · [Tables S1–S50](supplementary/SUPPLEMENTARY_TABLES.xlsx) · [Reproduction guide](validation/README.md)

## Overview

Protein duplications that predate the last universal common ancestor (LUCA) preserve a record of molecular evolution on both sides of LUCA. How quickly would substitutions have had to accumulate before LUCA to account for that record?

Across five ancient paralogue pairs, we compare half the branch length connecting the two ancestral copies with their mean subsequent divergence. For a given divergence ratio, a shorter interval between duplication and LUCA requires a higher ancestral rate.

## Principal findings

- Models selected by held-out predictive performance give relative ancestral divergences of **8.2% to 115.5%** across the five pairs.
- EF-Tu/EF-G has the largest estimate under every model examined. Structural masks and alternative alignments preserve extensive divergence. Some unconstrained trees lose the reference groupings and require a separate interpretation.
- With duplication at 4.33 Ga and LUCA at 4.20 Ga, mean ancestral rates range from **2.7 to 37.3 times** subsequent rates. Delaying duplication shortens the available interval further. These calculations condition on the specified dates.

### Figure 1 · Relative ancestral divergence

<a href="figures/figure1.png"><img src="figures/figure1.png" width="680" alt="Ancestral branch distances and model comparisons across five protein pairs"></a>

The branch connecting the two copies provides a common measure of ancestral divergence. EF-Tu/EF-G stands out across substitution models. [Full resolution](figures/figure1.png) · [Panel data](figures/source_data)

### Figure 2 · Time and substitution rates

<a href="figures/figure2.png"><img src="figures/figure2.png" width="680" alt="Required ancestral substitution rates across LUCA ages and duplication delays"></a>

The rate required to accumulate a given molecular distance rises as the interval before LUCA contracts. [Full resolution](figures/figure2.png) · [Chronological calculations](supplementary/tables/S13.tsv)

## Reproduce the analysis

From the repository root, using Python 3.12 and GNU coreutils:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
bash reproduce.sh
```

The default run verifies checksums, rebuilds distances, comparisons and chronological scenarios from retained records, then tests the estimates, conditional uncertainty, S50 trees and workbook. It runs offline after setup. Use a clean checkout because replay writes the derived tables.

For optional IQ-TREE fits, alignment retrieval, figure rendering and publication builds, see the [workflow and computational requirements](validation/README.md).

## Repository guide

```text
manuscript/        LaTeX source, inline bibliography and preprint
figures/           Author plates, plotting inputs and supplementary figures
data/              Fit records, masks, draws and input manifests
03_PHYLOGENETICS/  Newick trees indexed by the archived tables
results/           Molecular distances, model comparisons and rate grids
scripts/           Analysis, inference, plotting and validation
supplementary/     Methods, workbook, table definitions and TSV exports
validation/        Replay instructions and checksums
```

Follow the [input records](data/README.md) and [tree index](03_PHYLOGENETICS/README.md) to the [comparative results](results/COMPARATIVE_MODELS.tsv). The [supplementary figures](figures/supplementary) accompany the [figure legends](supplementary/SUPPLEMENTARY_FIGURE_LEGENDS.md). The [table dictionary](supplementary/SUPPLEMENTARY_DATA_DICTIONARY.md) describes the [machine-readable tables](supplementary/tables), including the [103 EF sensitivity records](supplementary/tables/S50.tsv).

## Publication and citation

**Communication manuscript** · [GitHub release v1.0.0](https://github.com/haziqmoinudeen-git/hadean-clock-communication/releases/tag/v1.0.0). The provisional citation uses the repository preparation year. Cite the [software](CITATION.cff) with the commit used.

```bibtex
@unpublished{MoinudeenDuyguHadeanClock,
  author = {Moinudeen, Haziq and Duygu, Alp},
  title  = {Deep ancestral protein divergences reveal rate requirements for {Hadean} evolution},
  year   = {2027},
  url    = {https://github.com/haziqmoinudeen-git/hadean-clock-communication/releases/tag/v1.0.0},
  note   = {Preprint manuscript, University College London}
}
```

## Licence and correspondence

The [MIT licence](LICENSE) covers original software. Author-owned text and illustrations carry [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The authors dedicate their original numerical results and derived data to the public domain under [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/). See [attribution and exclusions](THIRD_PARTY_NOTICES.md) for inherited material and third-party inputs.

Correspondence · [Alp Duygu](mailto:alp.duygu.25@ucl.ac.uk), UCL Department of Chemistry
