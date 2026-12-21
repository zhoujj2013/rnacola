# RNAcola

RNAcola is an analysis framework for studying subcellular RNA colocalization. It enables biologists to discover RNA distribution patterns inside cells from spatial transcriptomics data.

**Documentation and tutorials:** <https://rnacola.readthedocs.io/>

Related work in this direction has been published in [TODO] [1].

## 1. Overview

RNAcola analyzes RNA colocation communities in spatial transcriptomics data. The workflow has two stages:

**Stage 1: Detection of colocalized gene pairs**

Stage 1 is performed by the standalone program `cal_clscore` (a Python script and a C implementation with identical parameters). Given transcript coordinates and cell assignments at single-molecule resolution, it builds a null distribution for each gene pair by randomly permuting transcript locations while keeping the number of transcripts per gene fixed. It then tests whether the transcripts of two genes are significantly closer in space than expected by chance — that is, whether they are colocalized.

For every gene pair the output reports `p_value`, `min_p_value`, `effect_area`, `last_intersection`, `max_enrichment`, `max_z_score`, `max_enrichment_radius`, and `max_z_radius`, quantifying both the significance and the effect size of colocalization.

This stage is the foundation of the workflow: the significant gene pairs it produces become the edges of the network built in Stage 2.

**Stage 2: Network construction, community detection, and enrichment analysis**

Stage 2 is performed in Python with the `RNAcola` class, which inherits from `SpatialData`. It is demonstrated end to end in the tutorials:

Step-by-step tutorials, with code and figures, are available for three platforms:

- [MERFISH tutorial](https://rnacola.readthedocs.io/en/latest/tutorials/merfish.html)
- [NanoString tutorial](https://rnacola.readthedocs.io/en/latest/tutorials/nanostring.html)
- [Xenium tutorial](https://rnacola.readthedocs.io/en/latest/tutorials/xenium.html)

## 2. Before you start

### 2.1 Python dependencies

The example code uses or depends on the following Python packages:

- `spatialdata`
- `spatialdata-plot`
- `anndata`
- `numpy`
- `pandas`
- `scipy`
- `matplotlib`
- `networkx`
- `igraph`
- `leidenalg`
- `statsmodels`
- `shapely`
- `scikit-image`
- `tqdm`

### 2.2 Installation

Run the following command in the project root directory:

```bash
pip install .
```

### 2.3 Choosing the clscore implementation

Stage 1 is available in two implementations with **identical parameters and identical output**:

| Implementation | Location | Notes |
|---|---|---|
| **C (recommended)** | `release/` | Substantially faster; precompiled binaries provided. |
| Python | `script/cal_clscore.py` | Same interface; useful if you need to modify the algorithm. |

Precompiled C binaries:

| File | Platform |
|---|---|
| `clscore-x86_64-unknown-linux-musl` | Linux x86-64 |
| `clscore.exe` | Windows x86-64 |

The examples below use the C program. To use the Python version instead, replace the binary name with `python rnacola/cal_clscore.py`; all parameters are the same.

If no precompiled binary fits your platform, build from `release/clscore.c`, which has no third-party dependencies:

```bash
# Linux
gcc -O3 -std=c11 -ffp-contract=off -pthread clscore.c -o clscore -lm

# Windows (MinGW)
gcc -O3 -std=c11 -ffp-contract=off clscore.c -o clscore.exe -lm
```

> **Note:** keep `-ffp-contract=off` and do **not** enable `-ffast-math`, otherwise the last digits of floating-point results may differ from the reference output.

### 2.4 Example data

The three tutorials are built on public spatial transcriptomics datasets from different platforms.

| Tutorial | Platform | Object | figshare |
|---|---|---|---|
| MERFISH | MERFISH (U-2 OS) | `merish_test_data.zarr` | [TODO: DOI] |
| NanoString | CosMx SMI (human liver) | `nanostring_test_data.zarr` | [TODO: DOI] |
| Xenium | Xenium (psoriasis) | converted from vendor output | [TODO: DOI] |


**MERFISH.** Single-molecule RNA profiles of cultured U-2 OS cells covering 130 genes plus 5 non-targeting controls, with cell and nucleus segmentation masks and 2D transcript coordinates. The original measurement was described in Moffitt et al., *PNAS* 2016 [2]; the data were provided by the Zhuang laboratory (Harvard University).

**NanoString.** A FFPE human liver section imaged on the CosMx Spatial Molecular Imager with the 1,000-plex Human Universal Cell Characterization panel. The converted object contains the normal-liver sample only, with nucleus, cytoplasm and cell masks together with a per-cell count table. Source: CosMx SMI Human Liver RNA FFPE Dataset (Bruker Spatial Biology) [3].

**Xenium.** 

> **Note:** the converted objects are cropped regions used to keep the tutorials fast to run. Cell and transcript counts in the tutorials are therefore much smaller than the totals reported for the full datasets in the original sources, and should not be compared with them.

If you prefer to start from the raw vendor output, download it from the sources above and convert it with the corresponding `spatialdata_io` reader; all downstream code in the tutorials is unchanged.

## 3. Usage

### 3.1 Stage 1: Detection of colocalized gene pairs

The input is a CSV file with at least six columns: gene name, x, y, z, an unused column, and cell type.

**1. All gene pairs (default)**

```bash
clscore-x86_64-unknown-linux-musl \
  -i transcripts_with_celltype.all_samples.csv \
  -o ./pair.result.tsv
```

**2. A specific list of gene pairs**

`--pair-file` takes a two-column CSV (`observe_gene,reference_gene`). Only these pairs are computed, which is much faster when you already know which pairs you care about. Every listed pair is written to the output, even when its observed count is zero.

```bash
clscore-x86_64-unknown-linux-musl \
  -i transcripts_with_celltype.all_samples.csv \
  -o ./pair.result.tsv \
  --pair-file pair-file.csv
```

By default the reverse pair is added automatically, so a single `A,B` line produces both `A→B` and `B→A` rows. The two directions are numerically identical, so add `--no-reverse` if you only want the direction written in the file:

```bash
clscore-x86_64-unknown-linux-musl \
  -i transcripts_with_celltype.all_samples.csv \
  -o ./pair.result.tsv \
  --pair-file pair-file.csv --no-reverse
```

**3. A specific cell subpopulation**

```bash
clscore-x86_64-unknown-linux-musl \
  -i transcripts_with_celltype.all_samples.csv \
  -o ./pair.result.tsv \
  --select-cell Mel-1
```

`--select-cell` accepts several values, for example `--select-cell Gra Basal-1 Basal-2`.

**4. Interrupting and resuming**

Both implementations write a checkpoint after every permutation. If a run is interrupted, rerun the same command and it resumes where it stopped; you can also raise `--n-permutations` to extend a finished run. The checkpoint is stored next to the output file unless `--checkpoint-dir` says otherwise. A checkpoint is discarded automatically when the input data or the analysis parameters change.


### 3.2 Stage 2: Network construction, community detection, and enrichment analysis

Stage 2 reads the TSV produced by Stage 1 and is run in Python:

```python
import spatialdata_plot  # noqa: F401 - registers the SpatialData plotting extension
import spatialdata as sd
from rnacola import RNAcola

# 1. Read SpatialData and convert it into an RNAcola object
sdata = sd.read_zarr("path/to/sample.zarr")
rdata = RNAcola(
    images=sdata.images,
    labels=sdata.labels,
    points=sdata.points,
    shapes=sdata.shapes,
    tables=sdata.tables,
)

# 2. Read the colocalization results from Stage 1
rdata.read_clscore(input_file="path/to/pair.result.tsv")

# 3. Build the colocation network and detect communities with Leiden
communities = rdata.build_gene_colocation_communities(
    pval_threshold=0.01,
    resolution=1,
    random_seed=42,
)

# 4. Subcellular-region enrichment
rdata.community_enrich_region(gene_loc_file="path/to/gene_loc.csv")
rdata.draw_community_enrich("./community_heatmap.png")

# 5. GO functional enrichment (requires an email address and network access)
go_df = rdata.run_david_go(ensg_list, "you@example.com")
```

The complete analysis, including visualization and the per-cell `lscore`, is demonstrated in the tutorials:

- [MERFISH tutorial](https://rnacola.readthedocs.io/en/latest/tutorials/merfish.html)
- [NanoString tutorial](https://rnacola.readthedocs.io/en/latest/tutorials/nanostring.html)
- [Xenium tutorial](https://rnacola.readthedocs.io/en/latest/tutorials/xenium.html)

## Additional resources

- [API reference](https://rnacola.readthedocs.io/en/latest/api.html) — all public methods and their parameters
- [Quick start](https://rnacola.readthedocs.io/en/latest/quickstart.html)
- [Command-line reference](https://rnacola.readthedocs.io/en/latest/cli.html)

## Acknowledgments

For more information, please visit LCB: [TODO: main website]

## References

[1] [TODO]

[2] Moffitt, J. R., Hao, J., Wang, G., Chen, K. H., Babcock, H. P. & Zhuang, X. High-throughput single-cell gene-expression profiling with multiplexed error-robust fluorescence in situ hybridization. *Proc. Natl. Acad. Sci. USA* **113**, 11046–11051 (2016).

[3] CosMx SMI Human Liver RNA FFPE Dataset. Bruker Spatial Biology. <https://brukerspatialbiology.com/products/cosmx-spatial-molecular-imager/human-liver-rna-ffpe-dataset/>

[4] Jiang, R. et al. Dynamic neutrophil–keratinocyte communication network centered on IL-36/TNFSF15 responses characterizes inflammatory responses in generalized pustular psoriasis. *Nat. Commun.* (2025). GEO accession GSE309097.
