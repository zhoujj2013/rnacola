# RNAcola

RNAcola is an analysis framework for studying subcellular RNA colocalization. It enables biologists to discover RNA distribution patterns inside cells from spatial transcriptomics data.

**Documentation and tutorials:** <https://rnacola.readthedocs.io/>

Related work in this direction has been published in [TODO] [1].

## 1. Overview

RNAcola analyzes RNA colocation communities in spatial transcriptomics data. The workflow has three steps:

**Step 1: gene-pair colocalization**
Quantify, for every pair of genes, whether their transcripts are significantly closer in space than expected by chance. The result is a score for each gene pair describing how strongly the two genes colocalize.

**Step 2: build the network, detect communities (Leiden) and subcellular-region enrichment**
Treat the significantly colocalized gene pairs as links in a network and group the genes into communities, so that genes colocalizing with one another end up in the same community. Optionally, also identify which subcellular regions each community is enriched in.

**step 3: GO enrichment (annotate)**
Characterize each community functionally, reporting the biological processes, molecular functions and cellular components that are over-represented among its genes.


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
git clone https://github.com/zhoujj2013/rnacola.git
cd rnacola
pip install ./
```


### 2.3 Choosing the clscore implementation

Step 1 is available in two implementations with **identical parameters and identical output**:

| Implementation | Location | Notes |
|---|---|---|
| **C (recommended)** | `release/rnacola-c` | Substantially faster; precompiled Linux binary is bundled. |
| Python | `script/cal_clscore.py` | Same interface; useful if you need to modify the algorithm. |


| `--backend` | Behavior |
|---|---|
| `auto` (default) | Uses `release/rnacola-c` if it exists and is usable; otherwise falls back to `script/cal_clscore.py`. |
| `c` | Requires the C binary; fails with a hint if it is missing. |
| `python` | Always uses `script/cal_clscore.py`. |

Use `--release-dir DIR` if the `rnacola-c` binary lives somewhere other than the bundled `release/` directory. When the C binary is used, `rnacola clscore` invokes it as `rnacola-c clscore ...`.

Precompiled C binary:

| File | Platform |
|---|---|
| `release/rnacola-c` | Linux x86-64 |

### 2.4 Building the C implementation

The C sources live in `src/`. Build from the package root with:

```bash
make          # produces bin/rnacola-c
make DEBUG=1  # debug symbols, no optimization
```

Notes:
- Copy `bin/rnacola-c` to `release/rnacola-c` if you want `rnacola clscore` to pick it up automatically.

### 2.5 Example data

The tutorial is built on public spatial transcriptomics datasets.

| Tutorial | Platform | Object | figshare |
|---|---|---|---|
| MERFISH | MERFISH (U-2 OS) | `merish_test_data.zarr` | [TODO: DOI] |


**MERFISH.** Single-molecule RNA profiles of cultured U-2 OS cells covering 130 genes plus 5 non-targeting controls, with cell and nucleus segmentation masks and 2D transcript coordinates. The original measurement was described in Moffitt et al., *PNAS* 2016 [2]; the data were provided by the Zhuang laboratory (Harvard University).


## 3. Usage

### 3.1 Command-line workflow

The Python CLI (`rnacola`) can read a transcript CSV/TSV or a SpatialData zarr directory directly, and chains Stage 1 and Stage 2:

```bash
# 0. Inspect the input: list keys/columns and suggest the parameters to use
rnacola check --input sample.zarr

# 1. step 1: gene-pair colocalization (uses release/rnacola-c by default)
rnacola clscore -i sample.zarr -o pair.result.tsv \
    --points-table transcripts \
    --gene-col feature_name --x-col x --y-col y \
    --celltype-col cell_type \
    --n-permutations 100

# 2. step 2: build the network, detect communities (Leiden) and subcellular-region enrichment
rnacola community -i pair.result.tsv -o ./out --gene-loc gene_loc.csv

# 3. step 3: GO enrichment (needs a registered DAVID email; input via --gtf or --ensg-map)
rnacola annotate -c ./out/communities.tsv -o ./out --email you@example.com --gtf gencode.annotation.gtf

# Or run the whole chain at once
rnacola autorun -i sample.zarr -o ./out \
    --points-table transcripts --gene-col feature_name --x-col x --y-col y \
    --celltype-col cell_type --n-permutations 100 \
    --email you@example.com --gtf gencode.annotation.gtf \
    --gene-loc gene_loc.csv
```

For TSV/CSV input, either pass the 6-column layout below directly or name the columns with `--gene-col / --x-col / --y-col / --celltype-col`; RNAcola reorders them into the 6-column layout for Stage 1. Run `rnacola check -i <file>` to see which columns were detected.

**One-shot pipeline: `rnacola autorun`**

`autorun` runs the three stages in sequence and stops at the first failure, naming the stage that failed:

| Stage | What it does | Skipped when |
|---|---|---|
| 1/3 `clscore` | gene-pair colocalization via `rnacola-c` | never |
| 2/3 `community` | network + Leiden communities, plus subcellular-region enrichment | region enrichment is skipped without `--gene-loc` |
| 3/3 `annotate` | DAVID GO enrichment per community | `--email` is omitted |

```bash
rnacola autorun -i sample.zarr -o ./out \
    --points-table transcripts --gene-col feature_name --x-col x --y-col y \
    --celltype-col cell_type --n-permutations 100 \
    --email you@example.com --gene-loc gene_loc.csv
```

Outputs land under `./out`: `pair.result.tsv`, `communities.tsv`, `community_summary.tsv`, `community/`, `local_enrichment.tsv` + `local_heatmap.png` (when `--gene-loc` is given), and `go/` + `go_summary.tsv` (when `--email` is given).

### 3.2 API Tutorial

RNAcola can be used either through the command line or through its Python API, both covering the same analysis steps. Worked examples of both routes, with code and figures, are provided in the tutorials:
- [MERFISH tutorial](https://rnacola.readthedocs.io/en/latest/tutorials/merfish.html)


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
