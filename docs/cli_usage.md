# RNAcola v6 使用说明

v6 相对 v5 的核心变化是六件事：

1. **`rnacola-c`（C 版）只保留 `clscore` 计算。** 其余子命令全部由 Python 包提供；用 `rnacola-c` 调用旧子命令会打印对应的 `rnacola` 命令并以退出码 2 结束。
2. **`community` 与 `local-annotate` 合并成 `community`。** 建网络、检测社区仍然照旧；额外传 `--gene-loc` 就在同一个命令里接着做亚细胞区域富集，不传则跳过。
3. **`go-annotate` 改名为 `annotate`。** 行为完全不变。
4. **`run` 改名为 `autorun`。** 仍是 clscore → community → annotate 三阶段，行为不变。
5. **删除 `lscore` 子命令。** 不再通过命令行计算单细胞定位分数。
6. **`annotate` 的 `--ensg-map` 改为 `--gtf`。** 直接从 GTF 的 `gene` 行读取 `gene_name` → `gene_id` 映射，去掉版本号后作为 Ensembl id 提交 DAVID。

`clscore` 的实现选择、`check` 的输出格式与 `gui` 的用法都与 v5 一致。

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

### TSV / CSV 输入

```bash
# 文件已经是 6 列标准格式 → 原样使用，不复制
rnacola clscore -i transcripts.csv -o pair.tsv

# 列顺序不同 → 指定列后重排
rnacola clscore -i raw.tsv -o pair.tsv \
    --gene-col feature_name --x-col x --y-col y --celltype-col CellType
```

`clscore` 需要的列顺序是 `gene, x, y, z, unused, cell_type`。`--gene-col` 等参数支持列名（大小写不敏感）或 1-based 序号。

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

### 后端选择

`--backend auto`（默认）优先调用 `release/rnacola-c`，不存在或不可执行时回退到 `script/cal_clscore.py`；`--backend c` 强制 C 版（缺失即报错并给出提示）；`--backend python` 强制 Python 版。`--release-dir DIR` 用于指定 C 版二进制所在目录。

v6 的 `rnacola-c` 只做 `clscore`，因此不再需要 `libcurl`。

### 关于置换次数与 p 值

`p_value` 的下限是 `1/(n_permutations+1)`。10 次置换时最小值是 0.0909，**永远小于不了 0.05**。所以：

- 想让 `community` 阶段按 `--pval-threshold 0.05` 建出网络，`--n-permutations` 至少要 20 以上。
- 只是快速跑通流程时，可以配 `--n-permutations 10 --pval-threshold 0.2`。

---

## 3. `community`：建网络 + 检测社区（+ 可选区域富集）

`community` 永远会建网络、跑 Leiden 检测社区。区域富集**只有**在给了 `--gene-loc` 时才会执行，所以下面 3.1 与 3.2 是**二选一**，不是先后两步。

| 命令 | 建网络 + Leiden | 区域富集 | 额外产出 |
| --- | --- | --- | --- |
| 3.1（不给 `--gene-loc`） | 是 | **否**（日志提示 skipping） | 只有社区三件套 |
| 3.2（给 `--gene-loc`） | 是 | 是 | 社区三件套 + `local_enrichment.tsv` + `local_heatmap.png` |

### 3.1 只做社区检测

```bash
rnacola community -i pair.tsv -o ./out \
    --pval-threshold 0.05 --resolution 1.0 --random-seed 42
```

产出：

- `out/communities.tsv`（两列：`community`、`gene`）
- `out/community_summary.tsv`（`community`、`n_genes`、`n_edges`）
- `out/community/`（每个社区一张边表）

### 3.2 顺带做亚细胞区域富集（原 `local-annotate`）

```bash
rnacola community -i pair.tsv -o ./out \
    --gene-loc gene_loc.csv \
    --target-value 1 --alternative greater --fdr-method fdr_bh
```

不传 `--gene-loc` 就跳过这一步（日志里会说明跳过原因），行为与 3.1 完全一致；传了就在同一个命令里接着做完，不需要再单独跑一条命令。

定位表要求：一列 `gene` + 若干定位区域列，取值 `1` 表示该基因属于这个区域。

```
gene,ERM,Lamina,Nucleus,OMM
SPTBN1,0,1,0,0
TLN1,1,0,0,0
```

`_read_gene_loc` 同时兼容两种写法：首列是索引的（RNAcola 内部约定）和直接从 `gene` 开始的。不会因为少一列索引就报「缺 gene 列」。

区域富集相关选项：

| 选项 | 默认 | 作用 |
| --- | --- | --- |
| `--gene-loc` | 无 | 定位表路径；给了才做区域富集 |
| `--target-value` | `1` | 视为「命中该区域」的取值 |
| `--alternative` | `greater` | Fisher 检验的备择假设 |
| `--fdr-method` | `fdr_bh` | 多重检验校正方法 |
| `--cmap` | `Reds` | 热图配色 |
| `--figsize` | `5 6` | 热图尺寸 |
| `--dpi` | `300` | 热图分辨率 |

产出 `out/local_enrichment.tsv`（每行一个 社区×区域 组合）与 `out/local_heatmap.png`。

---

## 4. `annotate`：GO 富集（原 `go-annotate`）

```bash
rnacola annotate -c ./out/communities.tsv \
    --email your@email.com -o ./out \
    --gtf gencode.v37.annotation.gtf
```

- `--email` 是 DAVID 的注册邮箱，必填（SOAP 接口要求）。
- **`--gtf` 负责 gene name → Ensembl id 的映射**（v6 用它取代了 `--ensg-map`）。
- 产出 `out/go/community_<id>_go.csv` 与 `community_<id>_go.png`。

### 4.1 `--gtf` 如何建立映射

DAVID 需要 Ensembl gene id，而 `communities.tsv` 里是基因符号，所以 `annotate` 直接从 GTF 注释里读取对应关系：

1. 只解析第 3 列为 `gene` 的行，因此每个基因只出现一次，不受转录本/外显子数量影响。
2. 从第 9 列属性字段里取 `gene_name` 与 `gene_id`（形如 `gene_id "ENSG00000223972.5"; gene_name "DDX11L1";`）。
3. 去掉版本号（`ENSG00000223972.5` → `ENSG00000223972`），这正是 DAVID 期望的形式。
4. 用这些 Ensembl id 提交，`--gene-id-type` 默认 `ENSEMBL_GENE_ID`。

`--gtf` 支持 `.gtf` / `.gtf.gz` / `.gff` / `.gff3`（自动识别 gzip）。默认值指向分析服务器上的 GENCODE v37 注释；如果你用别的版本，显式传自己的路径即可。

```bash
rnacola annotate -c ./out/communities.tsv -o ./out \
    --email your@email.com \
    --gtf /path/to/gencode.v50.annotation.gtf
```

GTF 里找不到 `gene_name` 的基因会被算作未映射，日志里按社区报告「N genes, M mapped, K unmapped」，`go_summary.tsv` 里的 `n_genes` 与 `n_mapped` 也能看出差距。

`--gene-id-type` 的默认值是 `ENSEMBL_GENE_ID`（不要写成 `ENSEMBLE_GENE_ID`，DAVID 会静默返回空结果）。

`suds` 缺失时 `__init__.py` 会注入 stub，包本身仍可导入，只有 `annotate` 会提示需要安装 `suds-py3`。

---

## 5. `autorun`：串起三个阶段（原 `run`）

```bash
rnacola autorun -i data.zarr -o ./out \
    --points-table transcripts \
    --gene-col feature_name --x-col x --y-col y \
    --celltype-col cell_type --cell-id-col cell_id \
    --drop-cell-ids UNASSIGNED \
    --n-permutations 100 \
    --email your@email.com \
    --gene-loc gene_loc.csv \
    --gtf gencode.v37.annotation.gtf
```

三个阶段依次执行：

1. `clscore`（调用 `rnacola-c`）
2. `community`（若给了 `--gene-loc`，含区域富集）
3. `annotate`

省略 `--email` 就跳过 GO，省略 `--gene-loc` 就跳过区域富集。任一必需阶段失败会立刻中止并返回非零退出码。

`--gtf` 会透传给第三阶段的 `annotate`，用法与第 4 节相同。

---

## 6. 在 Jupyter 里单独调用函数

内部函数也导出到了包顶层，方便在 notebook 里逐步调试：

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

## 7. `gui`：网页界面（Dash）

```bash
rnacola gui                        # http://0.0.0.0:7464，工作目录 ./temp
rnacola gui --port 8000 --workdir /data/run1
rnacola gui --no-browser           # 服务器上运行，不自动打开浏览器
```

| 选项 | 默认 | 含义 |
| --- | --- | --- |
| `--host` | `0.0.0.0` | 监听地址；启动时会打印本机可访问的 IP |
| `--port` | `7464` | 端口 |
| `--workdir` | `./temp` | 工作目录，在启动位置创建；所有输出、断点、中间文件与日志都放在这里，页面上也可随时修改 |
| `--no-browser` | 关 | 不自动打开浏览器 |

页面有四个选项卡：**Check / clscore / community / annotate**，参数与命令行一一对应。`community` 选项卡里有一个「区域富集（可选）」分组，填了 `--gene-loc` 就一并执行。点击 **Start** 即以子进程执行 `python -m rnacola <子命令> ...`，日志实时回显；**Stop** 终止任务。

Pipeline 自动衔接：上一步成功后，下一个选项卡的参数会自动填好（check → clscore 的列名建议；clscore → community 的输入；community → annotate 的 `communities.tsv`），只需点 **Start**。手动改过的字段不会被覆盖，页头的 *Pipeline* 复选框可关闭该行为。

依赖：`pip install dash`（或 `pip install "RNAloc[gui]"`）。

---

## 8. 安装

```bash
cd v6
pip install -e .
```

C 版编译：

```bash
make          # 产出 bin/rnacola-c
cp bin/rnacola-c release/rnacola-c   # 让 rnacola clscore 自动找到它
```

---

## 附：v5 → v6 命令对照

| v5 | v6 |
| --- | --- |
| `rnacola-c check` | 仅 Python：`rnacola check` |
| `rnacola-c clscore` | `rnacola-c clscore`（保留） |
| `rnacola-c community` | 仅 Python：`rnacola community` |
| `rnacola-c go-annotate` | 仅 Python：`rnacola annotate` |
| `rnacola-c local-annotate` | 仅 Python：`rnacola community --gene-loc ...` |
| `rnacola-c run` | 仅 Python：`rnacola autorun` |
| `rnacola go-annotate` | `rnacola annotate` |
| `rnacola local-annotate` | `rnacola community --gene-loc ...` |
| `rnacola run` | `rnacola autorun` |
| `rnacola annotate --ensg-map ...` | `rnacola annotate --gtf ...` |
| `rnacola lscore` | **已删除**，不再提供 |
