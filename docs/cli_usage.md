# RNAcola v4 使用说明（纯 Python）

v4 相对 v3 的核心变化只有两件事：

1. 新增 `check` 子命令：读取 SpatialData zarr，把里面每个元素、每张表的键名和形状都打印出来，并直接给出下一步该填的参数。
2. `clscore` / `run` 的输入从「只接受 TSV」扩展到「TSV 或 zarr 都接受」。TSV 的用法完全没变。

v4 不含任何 C 代码，`--backend` 只剩 `python`。

---

## 为什么需要 `check`

zarr 里的键名不是固定的。同为 10x Xenium，`points` 表可能叫 `transcripts`，也可能叫别的；基因列可能叫 `feature_name`，也可能叫 `gene`；坐标可能叫 `x`，也可能叫 `x_location`。细胞类型更是可能压根不在 `points` 里，而藏在 `tables[name].obs`。

所以 `--gene-col` / `--x-col` / `--y-col` / `--celltype-col` 必须保留，由用户显式指定。`check` 的职责就是告诉用户：**这四个参数该填什么，`--points-table` 该填什么。**

---

## 1. `check`：先看清楚数据

```bash
rnacola check -i <zarr目录或表格文件>
```

它会打印：

- 输入类型（spatialdata / anndata / 表格）
- `images` / `labels` / `points` / `shapes` / `tables` 各有多少个元素，名字分别是什么
- 每个元素的维度、形状、dtype、层级数
- 每张表的列名、dtype、前几个取值
- 一份「建议参数」清单，以及一条可直接复制执行的 `clscore` 命令

常用选项：

| 选项 | 作用 |
| --- | --- |
| `--deep` | 深挖 points/tables 的列统计（更慢，但信息更全） |
| `--no-count-rows` | 不数行数（大文件时明显更快） |
| `--sample-rows N` | 每列采样多少行来推断类型（默认 200） |
| `--json out.json` | 把元数据另存为 JSON |
| `--json-only` | 只输出 JSON，不打印报告 |
| `--quiet` | 只打印建议参数段 |

### 示例：Xenium zarr

```
rnacola check -i .../zhenfeng.AFL.spRNAseq.P1-24.zarr
```

输出要点：

```
== Images（1 个）==
  morphology_focus   dims=cyx shape=[4,12000,12000] dtype=uint16 层级=5

== Points（1 个）==
  transcripts   3046991 行，13 列
      x / y / z / feature_name / cell_id / is_gene ...

== Tables（1 个）==
  [table]  AnnData shape=(3201, 4491)
      obs 列（66）：... cell_type ...

== 建议参数 ==
  --points-table   transcripts
  --gene-col       feature_name
  --x-col          x
  --y-col          y
  --celltype-col   cell_type
  --cell-id-col    cell_id
```

这里 `cell_type` 只存在于 `tables['table'].obs`，不在 `points` 里，所以建议参数会额外给出回填三件套：

```
  --celltype-table table --celltype-obs-col cell_type --cell-id-obs-col cell_id
```

### 示例：没有细胞类型的数据

```
rnacola check -i .../merish_test_data.v2.zarr
```

`points` 只有 `gene, x, y, fov, z, cell_id`，`tables.obs` 也没有细胞类型列。`check` 会明确写：

```
  --celltype-col   （无；该数据没有细胞类型列）
  警告：points 表与 tables 的 obs 里都没有细胞类型列；
        请改用 --permutation-mode global，或自行提供注释表。

  下一步（可直接复制执行）：
  （该数据没有细胞类型列，因此改用 global 置换模式）
    rnacola clscore -i ... -o pair.result.tsv \
        --points-table transcripts \
        --gene-col gene --x-col x --y-col y \
        --permutation-mode global
```

不会出现 `--celltype-col None` 这种没用的东西。

---

## 2. `clscore`：TSV 与 zarr 两种输入

### TSV / CSV 输入（与 v3 完全一致）

```bash
# 文件已经是 6 列标准格式 → 原样使用，不复制
rnacola clscore -i transcripts.csv -o pair.tsv

# 列顺序不同 → 指定列后重排
rnacola clscore -i raw.tsv -o pair.tsv \
    --gene-col feature_name --x-col x --y-col y --celltype-col CellType
```

Stage 1 需要的列顺序是 `gene, x, y, z, unused, cell_type`。`--gene-col` 等参数支持列名（大小写不敏感）或 1-based 序号。

### zarr 输入

```bash
rnacola clscore -i /path/to/data.zarr -o pair.tsv \
    --points-table transcripts \
    --gene-col feature_name --x-col x --y-col y \
    --celltype-col cell_type \
    --cell-id-col cell_id \
    --drop-cell-ids UNASSIGNED
```

细胞类型的三种来源，按优先级：

1. **obs 回填**（`--celltype-table` + `--celltype-obs-col`，配合 `--cell-id-col` 做 join）。这是 Xenium 最常见的情况。
2. **points 表里已有**（直接给 `--celltype-col`）。
3. **都没有**：不给 `--celltype-col`，同时用 `--permutation-mode global`。转换时会写一个常量 `cell_type=all`，因为 global 模式本来就不用细胞类型。

转换是流式分块写的，不会把整张 dask 表 compute 到内存里。dask 的 `.iloc` 不支持行切片，所以内部按 `partitions` 逐块处理。

### 关于置换次数与 p 值

`p_value` 的下限是 `1/(n_permutations+1)`。10 次置换时最小值是 0.0909，**永远小于不了 0.05**。所以：

- 想让 `community` 阶段按 `--pval-threshold 0.05` 建出网络，`--n-permutations` 至少要 20 以上。
- 只是快速跑通流程时，可以配 `--n-permutations 10 --pval-threshold 0.2`。

---

## 3. `community`

```bash
rnacola community -i pair.tsv -o ./out \
    --pval-threshold 0.05 --resolution 1.0 --random-seed 42
```

产出：

- `out/communities.tsv`（两列：`community`、`gene`）
- `out/community_summary.tsv`（`community`、`n_genes`、`n_edges`）
- `out/community/`（每个社区一张边表）

---

## 4. `go-annotate`

```bash
rnacola go-annotate -c ./out/communities.tsv \
    --email your@email.com -o ./out
```

- `--email` 是 DAVID 的注册邮箱，必填（SOAP 接口要求）。
- 基因名会先经 `--ensg-map` 转成 Ensembl ID（默认用包内的映射表）。
- 产出 `out/go/community_<id>_go.csv` 与 `community_<id>_go.png`。

`--gene-id-type` 的默认值已修正为 `ENSEMBL_GENE_ID`（v3 里错拼成 `ENSEMBLE_GENE_ID`，会让 DAVID 静默返回空结果）。

---

## 5. `local-annotate`

```bash
rnacola local-annotate -c ./out/communities.tsv \
    --gene-loc gene_loc.csv -o ./out
```

定位表要求：一列 `gene` + 若干定位区域列，取值 `1` 表示该基因属于这个区域。

```
gene,ERM,Lamina,Nucleus,OMM
SPTBN1,0,1,0,0
TLN1,1,0,0,0
```

`_read_gene_loc` 同时兼容两种写法：首列是索引的（RNAcola 内部约定）和直接从 `gene` 开始的。不会因为少一列索引就报「缺 gene 列」。

产出 `out/local_enrichment.tsv`（每行一个 社区×区域 组合）与 `out/local_heatmap.png`。

---

## 6. `run`：串起四个阶段

```bash
rnacola run -i data.zarr -o ./out \
    --points-table transcripts \
    --gene-col feature_name --x-col x --y-col y \
    --celltype-col cell_type --cell-id-col cell_id \
    --drop-cell-ids UNASSIGNED \
    --n-permutations 100 \
    --email your@email.com \
    --gene-loc gene_loc.csv
```

省略 `--email` 就跳过 GO，省略 `--gene-loc` 就跳过区域富集。任一必需阶段失败会立刻中止并返回非零退出码。

---

## 7. `lscore`（可选）

```bash
rnacola lscore -i data.zarr -o ./out \
    --points transcripts --element-name gene_loc
```

调用的是包内的 `RNAcola.compute_cell_lscore`，结果写成 `out/gene_loc.h5ad`。

---

## 8. 在 Jupyter 里单独调用函数

v4 把内部函数也导出到了包顶层，方便在 notebook 里逐步调试：

```python
from rnacola import (
    inspect_any, render_report, write_json,      # check 用的那套
    is_spatialdata, convert_tabular, convert_spatialdata,
    prepare_stage1_input,                        # 输入转换
    RNAcola, location_enrichment,                # 原有 API
)

# 只看元数据，不打印
meta = inspect_any("data.zarr")
print(meta["suggestions"])

# 只做转换，拿到统计信息
stats = convert_spatialdata(
    "data.zarr", "staged.csv",
    points_table="transcripts",
    gene_col="feature_name", x_col="x", y_col="y",
    celltype_table="table", celltype_obs_col="cell_type",
    cell_id_col="cell_id", cell_id_obs_col="cell_id",
    drop_cell_ids=("UNASSIGNED",),
)
print(stats)   # rows_in / rows_out / dropped_unassigned / unmapped_celltype

# 原来的 RNAcola 用法不变
rdata = RNAcola(
    images=sdata.images, labels=sdata.labels, points=sdata.points,
    shapes=sdata.shapes, tables=sdata.tables,
)
```

`convert_spatialdata` 在数据没有细胞类型时，`celltype_col` 传 `None` 即可，会输出常量 `all`，并在返回的 `stats["celltype_source"]` 里标成 `"constant"`。

---

## 9. 安装

```bash
cd v4
pip install -e .
```

依赖与 v3 相同。`suds` 缺失时 `__init__.py` 会注入 stub，包本身仍可导入，只有 `go-annotate` 会提示需要安装 `suds-py3`。
