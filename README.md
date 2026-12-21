# RNAcola v4 C 版（v4c）

v4 纯 Python 工程的 C 重写。**只做计算与表格输出，不含任何画图功能**。
与 Python 版共享同一套算法定义，输出表结构与列名完全一致，可逐行对照。

## 一、与 Python 版的差异

| 项目 | Python 版（`v4/`） | C 版（`v4c/`） |
|------|--------------------|----------------|
| 输入 | TSV / CSV / SpatialData zarr | **仅 TSV / CSV** |
| `check` | 支持 zarr 目录 | 只支持表格文件，遇到目录会提示改用 Python 版 |
| `clscore` | numpy + multiprocessing | 线程 + 均匀网格，自实现 PCG64 复刻 numpy RNG |
| `community` | leidenalg（igraph RNG） | 自实现 Leiden（PCG32） |
| `go-annotate` | DAVID SOAP（suds） | DAVID SOAP（libcurl 手拼报文），**需 libcurl** |
| `lscore` | 需要 spatialdata/zarr | **不提供** |
| 画图 | 热图、散点、GO 条形图 | **不提供** |

> **数值一致性**：`clscore`（Stage 1）与 Python 版**逐位相同**（已验证 784 个基因对、
> 8 个数值列 maxdiff = 0）。`community` 因 RNG 源不同不逐位一致，但模块度处于同一水平
> （C 版 50 个种子 Q 均值 0.334，leidenalg 60 个种子 Q 均值 0.339，社区数分布同为 4/5/6）。
> `local-annotate` 在给定同一份 `communities.tsv` 时，11 列数值差 ≤ 1e-15，`enriched` 逐行相同。
> `go-annotate` 与 Python 版同一输入下社区条数完全一致，`go/*.csv` 数值列逐位相同
> （DAVID 返回顺序在两次调用间不稳定，同 benjamini 的条目行序可能不同，内容集合相同）。
>
> **GO 默认不过滤**：C 版 `go-annotate` 的 `--pval-threshold` 默认 `1.0`、`--min-gene-count`
> 默认 `1`，即把 DAVID 该分类下所有命中项全部返回（实测 4 社区 683 条）。
> Python 版默认 `pval=0.1, minCount=2`（同一数据 63 条）。要按 Python 默认口径比对，
> 需显式传 `--pval-threshold 0.1 --min-gene-count 2`。
>
> **基因 ID 映射**：C 版用 `--gtf` 指定的 GTF 做 `gene_name → gene_id` 映射
> （**`--gtf` 必填**，GTF 里查不到的基因直接舍弃）；Python 版用 `ensg_gene` 表。
> 可用 `--ensg-map` 切回后者（此时不必给 `--gtf`）。

## 二、编译

依赖：gcc（≥ 7）、GNU Make、libm、pthread。`go-annotate` 额外需要 **libcurl**（开发头文件 + 库）。

```bash
cd v4c
make                # 产出 bin/rnacola-c（内含 Stage 1）
make DEBUG=1        # -O0 -g，便于 gdb
make info           # 查看编译器、参数与 HAVE_CURL 状态
make test           # 编译并运行统计层单元测试
make clean
```

**libcurl 探测**：Makefile 会依次尝试 `$(CURL_PREFIX)/include/curl/curl.h`
（默认 `/mnt/dfc_data1/home/linyusen/miniconda`）、`/usr/include`、`/usr/local/include`。
找到则链接真实现（`-DHAVE_CURL=1`，并加 rpath 指向该 lib 目录）；
找不到则改编 `src/go_stub.c`，`go-annotate` 会报错并提示安装方法，
**其余子命令不受影响**。可显式指定：

```bash
make CURL_PREFIX=/usr            # 用系统 libcurl
make info                        # 确认 HAVE_CURL = yes
```

**产出一个可执行文件**：

- `bin/rnacola-c` —— 统一入口，内含全部五个阶段

Stage 1 的共定位计算（`clscore.c`）**已内置进来**：编译时 `src/clscore_stage1.c`
把 `clscore.c` 的 `main()` 重命名为 `clscore_main()` 再和本工程一起链接，
因此不再单独产出 `clscore` 二进制，`run` 也不再 `fork/exec` 子进程，
`RNACOLA_CLSCORE` 环境变量随之取消。`rnacola-c` 单个文件即可分发。

> **编译参数注意**：必须保留 `-ffp-contract=off`（Makefile 已设置）。
> 否则 FMA 融合会让浮点结果与 Python 版产生细微差异。
> **不要**加 `-ffast-math`。

## 三、快速上手

### 3.1 准备测试数据

```bash
python tools/gen_mock.py test/mock_transcripts.tsv 20000
python tools/gen_gene_loc.py test/gene_loc.csv
```

`gen_mock.py` 生成 4 种细胞类型、各占一个空间象限、各带 7 个标记基因的
模拟转录本点云（`gene / x / y / cell_type` 四列，20000 行，90% 标记基因 + 10% 背景噪声）。

`gen_gene_loc.py` 生成配套的定位表（`gene` 列 + 4 个区域列，取值 1 表示属于该区域），
把 4 种细胞类型当作 4 个"亚细胞区域"。

### 3.2 先看数据里有什么列

```bash
./bin/rnacola-c check -i test/mock_transcripts.tsv
```

输出列名、推断类型、数据行数，并直接给出建议参数：

```
表头列数：4
数据行数：20000
  gene                         str    ITGAM, CD3D, CD3E
  x                            float  57.1293, 49.4113, 51.8584
  y                            float  151.1297, 39.9725, 59.3085
  cell_type                    str    Macrophage, T_cell, T_cell

== 建议
  --gene-col      gene
  --x-col         x
  --y-col         y
  --celltype-col  cell_type
```

### 3.3 一键跑完整链路

```bash
./bin/rnacola-c run \
    -i test/mock_transcripts.tsv -o test/final \
    --gene-col gene --x-col x --y-col y --celltype-col cell_type \
    --n-permutations 100 --permutation-mode cell_type --n-workers 8 \
    --pval-threshold 0.05 --min-community-size 3 \
    --gene-loc test/gene_loc.csv \
    --email you@example.com \
    --gtf /mnt/dfc_data2/project/linyusen/database/02_hg/hg38/gencode.v50.annotation.gtf \
    --clear-checkpoint
```

`run` 的四个阶段：`clscore` → `community` → `go-annotate` → `local-annotate`。

- 缺 `--email` 时跳过 GO（打 WARNING，不中断）
- 加 `--skip-go` 可显式跳过 GO
- **缺 `--gtf` 且没给 `--ensg-map` 时也跳过 GO**（打 WARNING 并提示补 `--gtf`）
- 缺 `--gene-loc` 时跳过区域富集
- **GO 失败不算致命**（依赖外网服务），会告警并继续跑阶段 4
- 阶段 3 的基因 ID 映射走 `--gtf` 指定的 GTF（**必填**），
  或用 `--ensg-map PATH` 改用旧的 symbol→ENSG 表
- 阶段 3 **默认不过滤**（`--go-pval-threshold 1.0`、`--go-min-gene-count 1`），
  GO 条目全部保留；需要筛选时显式给这两个参数
- 阶段 4 的定位表若同时有 `gene_id` 与 `gene_name`，会按 communities 的基因形态自动选列；
  自动判断不合预期时用 `--gene-loc-col NAME` 指定（注意与阶段 1 的 `--gene-col` 区分）

产出（`test/final/`）：

```
pair.result.tsv          784 行 × 10 列，基因对共定位统计
communities.tsv          社区 → 基因（两列，按 community、gene 排序）
community_summary.tsv    社区 → 基因数、内部边数
community/community_<id>.txt   每个社区的诱导子图边表
go/community_<id>_go.csv 每个社区的 GO 富集表（13 列 + neg_log10_benjamini）
local_enrichment.tsv     社区 × 区域 Fisher 富集（11 列）
```

本次模拟数据的实测结果：4 个社区、28 个基因、16 行区域富集、GO 条目
**121/116/245/201 = 683 条**（默认不过滤）。若按旧默认 `pval=0.1, minCount=2` 则只有 63 条。
不生成 `go_summary.tsv`：每个社区的基因数、映射数、舍弃基因、条目数与失败原因都打在 stderr 上。

## 四、子命令详解

### 4.1 `check`

```bash
./bin/rnacola-c check -i INPUT.tsv [--quiet]
```

只支持表格文件。分隔符按首行自动判断（含 `\t` 用 TAB，否则逗号）。
遇到 zarr 目录会明确报错并提示改用 Python 版。

### 4.2 `clscore`（Stage 1）

```bash
./bin/rnacola-c clscore -i INPUT -o OUTPUT.tsv [选项]
```

**列指定**（新增，兼容旧版 6 列位置约定）：

| 参数 | 默认（0-based） | 说明 |
|------|-----------------|------|
| `--gene-col NAME\|N` | 0 | 基因名列名或 1-based 序号 |
| `--x-col NAME\|N` | 1 | x 坐标 |
| `--y-col NAME\|N` | 2 | y 坐标 |
| `--celltype-col NAME\|N` | 5 | 细胞类型 |

> 输入列数不足 6 时必须显式指定 `--celltype-col`。
> 列名匹配大小写不敏感；也可以直接给序号（1-based）。

其余参数与 Python 版一致：`--tile-size`、`--max-radius`、`--radius-step`、
`--n-permutations`、`--permutation-mode`（`global` / `cell_type`）、`--n-workers`、
`--min-observe-count`、`--eps`、`--random-seed`、`--select-cell`、
`--pair-file`、`--no-reverse`、`--checkpoint-*`。

输出 10 列：`observe_gene, reference_gene, p_value, min_p_value, effect_area,
last_intersection, max_enrichment, max_z_score, max_enrichment_radius, max_z_radius`。

### 4.3 `community`（Stage 2-1）

```bash
./bin/rnacola-c community -i pair.result.tsv -o OUTDIR \
    [--pval-threshold 0.05] [--resolution 1.0] \
    [--random-seed 42] [--min-community-size 1]
```

建图规则与 Python 版一致：`p_value` 有限、`< pval_threshold`、且两端基因不同。
Leiden 用 RBConfiguration 质量函数：

```
Q = Σ_c [ e_c/m − γ·(K_c/(2m))² ]
```

**Leiden 实现要点**（与 leidenalg 对齐）：

1. 单例初始化 → local moving（只考虑邻接社区，不考虑空社区）
2. refinement：**纯随机合并 + 连通性判据**（子社区所有成员都须是当前节点的邻居），
   不是增益式 local moving —— 这是 Leiden 区别于 Louvain 的关键
3. 按 refined 聚合（社区内部边变自环），回到 1
4. refinement 不再切分时收敛

设 `LEIDEN_DEBUG=1` 可打印每轮的节点数、社区数、子社区数与最终 Q。

### 4.4 `go-annotate`（Stage 2-2，需 libcurl）

```bash
./bin/rnacola-c go-annotate -c communities.tsv -o OUTDIR --email you@example.com \
    --gtf /path/to/gencode.annotation.gtf \
    [--community all|1,2,3] [--categories ...] \
    [--ensg-map PATH] \
    [--pval-threshold 1.0] [--min-gene-count 1] \
    [--gene-id-type ENSEMBL_GENE_ID] [--timeout 120] [-v]
```

也可以用纯文本基因列表代替 `-c`：`--gene-list genes.txt`（一行一基因，跳过空行与 `#`）。

**基因 ID 映射（`--gtf` 必填）**：

DAVID 的 `ENSEMBL_GENE_ID` 只认 ENSG，而 `communities.tsv` 里的 `gene` 一般是基因名（如 `CD3D`），
所以提交前要先换 ID。GTF 由 `--gtf` 显式给出，例如：

```
/mnt/dfc_data2/project/linyusen/database/02_hg/hg38/gencode.v50.annotation.gtf
```

既没给 `--gtf` 也没给 `--ensg-map` 时直接报错退出（退出码 2），不会去猜任何默认路径。

规则：

1. **`gene` 已是 ENSG 形式**（`ENSG00000290825` 或 `ENSG00000290825.2`）→ 原样使用，只去掉版本号
2. **`gene` 是基因名** → 用 GTF 第 3 列为 `gene` 的行，取 `gene_name` → `gene_id` 的映射，同样去版本号
3. **GTF 里查不到 → 舍弃该基因**，不提交给 DAVID；舍弃名单与数量都打在 stderr
4. **同名多 gene_id 时优先 `protein_coding`**，否则保留 GTF 中出现的第一个
   （如 `SERHL` 同时是 lncRNA `ENSG00000293485` 与假基因 `ENSG00000172250`）

GTF 有 4.7 GB、1124 万行、7.87 万个 gene 行，用 1 MB 块 `fread` + `memchr` 切行扫描，
约 2~3 秒建完 77118 条 `gene_name → gene_id` 记录（比逐字符读快一个数量级）。

`--ensg-map PATH` 可改用旧的 `ensg_gene` 映射表（`ENSG...<TAB>SYMBOL`，60651 条），
给了它就不必再给 `--gtf`（两者都给时以 `--ensg-map` 为准）。

**流程**（与 Python 版 `run_david_go` 一致）：

1. `authenticate(email)` —— DAVID 靠 `JSESSIONID` cookie 维持会话
2. 按上面的规则把 symbol 换成 ENSG，逗号拼接后 `addList(..., ENSEMBL_GENE_ID, community_<id>, 0)`
3. `setCategories(categories)`（默认三组 `GOTERM_*_DIRECT`）
4. `getChartReport(pval_threshold, min_gene_count)`
5. 把 `simpleChartRecord` 写成 CSV

**默认不过滤**：`--pval-threshold` 默认 `1.0`、`--min-gene-count` 默认 `1`，
即 `getChartReport(1.0, 1)`，DAVID 会把该分类下所有命中项全部返回。
实测同一份 4 社区数据：不过滤 121/116/245/201 条，`pval=0.1, minCount=2` 只有 6/20/23/14 条。
需要筛选时显式给这两个参数即可。

**输出**：

- `OUTDIR/go/community_<id>_go.csv`：13 列（`categoryName, termName, listHits, percent, ease,
  geneIds, listTotals, popHits, popTotals, foldEnrichment, bonferroni, benjamini, afdr`）
  加 `neg_log10_benjamini = -log10(max(benjamini, 1e-300))`

**不生成汇总表**：每个社区的基因数、映射数、舍弃基因、条目数与失败原因全部打在 stderr，
需要汇总请自行读 `go` 目录下的 CSV。单个社区失败不中断整体；若某社区所有基因都被舍弃，
stderr 会报「没有可提交的 ENSG（全部基因未映射）」并计入失败数，退出码为 1。
结尾会打一行 `[go] GO 富集完成：N 个社区成功，M 个失败；结果在 OUTDIR/go`。

> **注意**：`--email` 必须是已在 DAVID 注册过的邮箱，否则鉴权返回
> `Failed. For user registration, ...`。C 版不画 GO 条形图。

> **耗时**：GTF 扫描约 2~3 s，DAVID 每个社区 2~4 次 SOAP 往返。4 个社区整体约 55 s，
> 其中 `user` 时间仅 1 s 出头，瓶颈在网络与 NFS I/O。

### 4.5 `local-annotate`（Stage 2-3）

```bash
./bin/rnacola-c local-annotate -c communities.tsv \
    --gene-loc gene_loc.csv -o OUTDIR \
    [--gene-col NAME] [--target-value 1] [--alternative greater|less|two-sided]
```

定位表格式：一列基因标识 + 其后每列一个区域，取值等于 `--target-value` 表示属于该区域。
`gene / gene_id / gene_name / symbol / gene_symbol / types / count / evidence_source`
视为元数据列，不参与检验。

**基因标识列的确定顺序**：

1. `--gene-col NAME` 显式指定
2. 名为 `gene` 的列
3. 按 `communities.tsv` 里基因的形态自动选：
   - 基因是 ENSG 形式 → 优先 `gene_id`
   - 基因是基因名 → 优先 `gene_name`
4. 都没有则退回第 0 列（打提示）

这样新版 `gene_loc.no_last2.csv`（`gene_id, gene_name, types, ...` 共 14 列）能直接用：
`communities.tsv` 用基因名时自动取 `gene_name` 列，用 ENSG 时自动取 `gene_id` 列。
若自动判断不合预期（比如两边命名习惯不同），用 `--gene-col` 明确指定即可。

统计定义：

- 背景 = 所有社区基因的并集
- 目标基因 = 该区域标记基因 ∩ 背景
- 2×2 表：`a` = 社区内且是目标；`b` = 社区内非目标；`c` = 社区外是目标；`d` = 社区外非目标
- Fisher 精确检验（默认 `greater`）
- **BH 校正按区域单独进行**（每个区域内部对该区域的各社区做 BH，与 Python 版 CLI 行为一致）
- `enriched = p_adjusted < 0.05 && odds_ratio > 1`

输出 11 列，按 `(community, region)` 排序。

> **注意**：C 版只实现了 `fdr_bh`。传 `--fdr-method` 其他值会告警并忽略。

## 五、验证情况

在服务器（gcc 11.2.0）上用 20000 行模拟 TSV 做的回归：

| 项目 | 结果 |
|------|------|
| `check` | 列名、类型、行数、建议参数全部正确 |
| `clscore` vs Python | 784 对 × 8 数值列，**maxdiff = 0**（逐位相同） |
| CSV vs TSV 输入 | 输出完全一致（定界符自动识别） |
| 4 列显式指定 vs 6 列默认位置 | 输出完全一致（向后兼容） |
| `community` 模块度 | C 版 50 种子 Q 均值 0.334 / leidenalg 60 种子 0.339 |
| Fisher 精确检验 | 15 张表 × 3 种 alternative，p 值 maxdiff 2.5e-14，OR 逐位相同 |
| `fdr_bh` | 与 statsmodels 对比 maxdiff 2.8e-17 |
| `local-annotate` vs Python | 同输入下 11 列 maxdiff ≤ 1e-15，`enriched` 逐行相同 |
| `local-annotate` 新版定位表 | `gene_loc.no_last2.csv`（`gene_id,gene_name,types` + 11 个区域列）可直接读：communities 用基因名时自动选 `gene_name`，用 ENSG 时自动选 `gene_id`；`--gene-col` 显式指定与错误列名报错均正确；旧 `gene_loc.csv` 结果仍逐字节一致 |
| `go-annotate` vs Python 语义 | 默认不过滤口径下 4 社区 683 条（121/116/245/201）条数完全一致；683 行 × 11 个数值列 **maxdiff = 0**；两边都只产出 `go/` 下的 CSV，均无汇总表 |
| `go-annotate` 参数分支 | `--community all` / `--community 3` / `--gene-list` 均正确；`--community 99`、缺 `--email`、`--community foo` 均正确报错 |
| GTF 映射 | gencode v50 GTF 载入 77118 条 `gene_name → gene_id`（1124 万行 / 7.87 万 gene 行）；与 `gene_loc.no_last2.csv` 的 4115 个基因交集 4010 个，其中 3962 个 gene_id 完全一致 |
| ENSG 形式输入 | `ENSG00000167286.13` 与 `ENSG00000167286` 提交后 DAVID 结果排序后逐字节一致，版本号确实被去掉 |
| 舍弃逻辑 | 含 `NOT_A_GENE` / `FAKEGENE_X` 的输入正确舍弃，stderr 打印舍弃名单与数量；全被舍弃的社区报「没有可提交的 ENSG」并计入失败数 |
| protein_coding 优先 | 合成 GTF 验证：同名 lncRNA + protein_coding 时正确选中 pc 版本（真实 GTF 中 56 个歧义基因的 pc 都在首位或整组无 pc，故实际未改变选择） |
| 默认不过滤 | 同一份 4 社区数据：默认 `pval=1.0, minCount=1` → 121/116/245/201；显式 `0.1/2` → 6/20/23/14 |
| `run` 四阶段 | `--email` + `--gtf` 全跑通；缺 `--email`、缺 `--gtf`、`--skip-go` 均正确跳过阶段 3；`--gtf` / `--ensg-map` / `--go-pval-threshold` / `--go-min-gene-count` 均正确透传 |
| `run` 结果一致性 | `communities.tsv`、`local_enrichment.tsv` 与独立调用逐字节一致；`go/*.csv` 排序后逐字节一致 |
| 内置 Stage 1 | `rnacola-c clscore` 与单独编译的 `clscore` 在同一输入下输出 `pair.result.tsv` **逐字节一致**（784 行 × 10 列）；`--n-permutations 100` 时也与改造前的 `run` 结果逐字节一致；`bin/` 下只产出 `rnacola-c` 一个文件 |
| `--gtf` 必填 | `go-annotate` 缺 `--gtf` 且无 `--ensg-map` 时报错退出（退出码 2），不再回退到任何硬编码路径；`run` 同样跳过阶段 3 并提示补 `--gtf`；两者同时给出时以 `--ensg-map` 为准 |
| 全英文提示 | 源码里已无中文字符串字面量（提取脚本计数 0），二进制 `strings` 也无中文；`check` / `community` / `go-annotate` / `local-annotate` / `clscore` / `run` 的输出与帮助文本全为英文 |
| 无 libcurl 构建 | 自动降级到 `go_stub.c`，`go-annotate` 报错并给安装指引，其余子命令正常 |
| 编译警告 | 0（`-Wall -Wextra`） |

单元测试：`make test` 输出 45 行 Fisher + 1 行 BH，可用 Python 侧脚本与 scipy/statsmodels 比对。

## 六、目录结构

```
v4c/
├── Makefile
├── clscore.c              Stage 1 计算核心（含列指定扩展），被内置进 rnacola-c
├── src/
│   ├── common.h/.c        内存、行读取、分隔符切分、字符串哈希表、路径工具
│   ├── clscore.h          Stage 1 入口声明（clscore_main）
│   ├── clscore_stage1.c   把 clscore.c 的 main 重命名为 clscore_main 后编进来
│   ├── check.h/.c         check 子命令
│   ├── leiden.h/.c        Leiden 社区划分（PCG32）
│   ├── community.h/.c     community 子命令
│   ├── stats.h/.c         Fisher 精确检验 + BH 校正
│   ├── go.h/.c            go-annotate 子命令（libcurl 发 DAVID SOAP）
│   ├── go_stub.c          无 libcurl 时的占位实现
│   ├── local.h/.c         local-annotate 子命令
│   └── main.c             统一入口与 run 编排
├── tests/
│   └── test_stats.c       统计层单元测试
└── tools/
    ├── gen_mock.py        生成模拟转录本 TSV
    ├── gen_gene_loc.py    生成配套基因定位表
    └── ref_go_annotate.py go-annotate 的 Python 参照实现（交叉核对用，
                           同样走 GTF 映射 + 不过滤，支持 --gtf/--ensg-map/--pval/--min-count）
```

## 七、踩过的坑（供维护参考）

1. **`split_delim` 返回的指针指向行缓冲**。`read_line` 会复用同一块内存，
   所以表头字段必须 `xstrdup` 深拷贝，否则下一行一读就全乱、`free` 还会崩。
2. **Leiden 的 refinement 不能用增益式 local moving**。划分若已增益局部最优，
   这种做法会原样复现划分，`n_ref == n_comms` 立刻触发收敛，聚合从未发生 ——
   等价于只做单层 Louvain，模块度明显偏低。必须按论文用随机合并 + 连通性判据。
3. **refinement 里"邻居标记"和"候选已考察"必须是两张表**。合用一张会让候选子社区
   自身的标记被覆盖，连通性检查恒失败，refinement 永远切不动。
4. **聚合后 `partition` 的下标空间是"上一轮图的节点"**，不能用原始节点编号去索引。
5. **`local-annotate` 的 BH 校正范围是"单个区域的各社区"**，不是"区域 × 社区"。
   放一起校正会把 p_adjusted 全部压到 1。
6. **最终排序是 `(community, region)` 字典序**，不是按 p_adjusted，也不是按定位表的列序。
7. **`_POSIX_C_SOURCE 200809L` 下 `S_IFMT`/`S_IFDIR` 不可见**，用 `S_ISDIR`。
8. **DAVID 的 SOAP 响应带命名空间前缀**（`<ns:return>`、`<ax21:categoryName>`），
   不能直接 `strstr("<return")`，必须按"最后一个冒号之后的 local name"匹配，
   且结束标签定位要指向 `</` 的起点（指到名字结尾会把 `</ns:return` 混进文本）。
9. **`termName` 取 `~` 之后要用 `strrchr` 而非 `strchr`**：Python 版用 `split("~")[-1]`，
   取的是最后一段；少数 term 名里自带 `~`。
10. **`n_terms` 要用实际写出的行数**，不能用提取到的记录数 —— 空记录会被跳过。
11. **系统 `curl` 在 `LD_LIBRARY_PATH` 指向 conda 时 ABI 不匹配**（7.29 vs 8.20），
    报 `curl: (4) A requested feature ... was not found built-in`。
    所以不走 `popen` 调 curl，直接链接 conda 的 libcurl 并加 rpath。
12. **GTF 用 `fgetc` 逐字符读会慢得离谱**（4.7 GB）。改成 1 MB 块 `fread` + `memchr` 切行，
    快一个数量级；`awk` 扫全表约 13.6 s，C 版 2~3 s。
13. **GTF 第 9 列属性串里 `gene_id` 也出现在 `xxx_gene_id` 里**，
    所以 `gtf_attr` 必须先检查前一个字符是空格/TAB/分号，否则会命中错字段。
14. **GTF 同名多 gene_id**：`SERHL` 既是 lncRNA `ENSG00000293485` 又是假基因
    `ENSG00000172250`。取舍规则改为优先 `protein_coding`，否则保留第一个；
    实现上要单独用一张 `pc_flags` 表记住"当前选中项是不是 pc"，
    因为 `Str2Str` 只能存一个值。
15. **`run` 阶段 3 曾经硬编码 `--pval-threshold 0.1`**，会把 `go-annotate` 新默认值 1.0 覆盖掉，
    导致 `run` 与独立调用结果不一致。改成 `go_pval_threshold = 1.0` + 新增 `--go-min-gene-count 1`。
16. **DAVID 返回顺序不稳定**：两条 `benjamini` 完全相同的记录，两次调用顺序可能不同。
    比对 C 与 Python 输出时要先 `sort` 再 `diff`，否则会误判成数值错误。
17. **把 `clscore.c` 直接编进同一个可执行文件会撞 `main`**。
    解决办法是在 `src/clscore_stage1.c` 里 `#define main clscore_main` 再
    `#include "../clscore.c"`，编译单元内的 `main` 就被改名为普通函数，
    链接期不再冲突；`clscore.c` 本身一行都不用改，仍可单独编译成独立程序。
18. **`clscore.c` 内部的 `die()` / `xmalloc()` / `read_line()` 与 `src/common.c` 同名**，
    但两边都是 `static`，各自编译单元内可见，链接期不冲突 —— 这也是走
    "包含进编译单元" 而不是 "把 clscore.c 加进 MAIN_SRCS 列表" 的原因：
    后者会让两套同名函数出现在同一个翻译单元里。
19. **Makefile 里 `CLSCORE_SRC` 的优先级要跟着 `clscore_stage1.c` 走**。
    `#include "../clscore.c"` 写死了相对路径，所以实际参与编译的永远是
    `v4c/clscore.c`（带 `--gene-col` 扩展那份），
    `CLSCORE_SRC` 的 `wildcard` 顺序也必须先列 `./clscore.c`，
    否则 `make` 会以为依赖是根目录那份、改动 `v4c/clscore.c` 时不重编。
