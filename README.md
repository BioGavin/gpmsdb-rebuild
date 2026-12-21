# gpmsdb-rebuild

复现 GPMsDB (R01-RS95) 数据库构建流程：从基因组 FASTA 出发，经 GPMsDB-dbtk、SignalP 5.0 得到理论质量，并把序列信息回填到原库注释表。支持批量处理。

## 流程

1. **基因组处理** — `GPMsDB-dbtk genome_wf` 用 Prodigal 预测基因、HMMER 找标记基因，输出 `bins/<genome>/{genes.faa,mw.txt,mw_s.txt}` 与 `peak_list_genomes.tsv`。
2. **成熟肽预测** — 对 `genes.faa` 运行 SignalP 5.0：
   - 细菌：同时运行 `gram+` 与 `gram-`；
   - 古菌：运行 `arch`。
   得到 `*_mature.fasta`，按 GPMsDB-dbtk 的 average MH+ 质量表计算成熟肽质量。
3. **注释表扩增** — 以原库注释表为基底，为每个质量匹配序列编号、`seq` 与 `type`，输出新的 TSV。

## 依赖

- Python 3.8+（脚本只用标准库；测试需要 pytest）
- [GPMsDB-dbtk](https://github.com/ysekig/GPMsDB-dbtk) 1.0.1，含 Prodigal 2.6.3、HMMER 3.4、biolib 0.1.9、Cython、matplotlib
- [SignalP 5.0b](https://services.healthtech.dtu.dk/services/SignalP-5.0/)（DTU 授权获取）
- 推荐用 conda 管理两套环境

### 环境示例

```bash
# dbtk 环境
conda create -n gpmsdb-dbtk python=3.12
conda activate gpmsdb-dbtk
pip install biolib==0.1.9 Cython matplotlib
conda install -c bioconda prodigal=2.6.3 hmmer=3.4
git clone https://github.com/ysekig/GPMsDB-dbtk
cd GPMsDB-dbtk && python -m pip install .
export GPMsDB_PATH=/path/to/GPMsDB   # 含 genomes/、hmm/、mass/ 等参考数据的目录
which prodigal hmmsearch GPMsDB_dbtk  # 确认关键工具都在当前环境

# SignalP 环境（示例名 signalp5）
conda create -n signalp5
# 按 DTU 安装说明安装 SignalP 5.0b，确保 signalp 在 PATH 中
```

> `GPMsDB-dbtk` 的 `setup.py` 有一个笔误：第二个 `setup()` 用了非标准参数 `mdclass`（标准参数是 `cmdclass`）。现代 setuptools 会打印 `Unknown distribution option: 'mdclass'` 警告并忽略它；该包没有 Cython 扩展，因此不影响安装。`setup.py install` 本身也已弃用，建议用上面的 `python -m pip install .`。

## 环境变量

| 变量 | 默认值 | 说明 |
| --- | --- | --- |
| `GPMSDB_PATH` | 无（必填） | GPMsDB 参考数据目录；dbtk 和 `mw.py` 导入都需要 |
| `DBTK_ENV` | `gpmsdb-dbtk` | 运行 dbtk 与注释脚本的 conda 环境名；设为空字符串表示使用当前环境 |
| `SIGNALP_ENV` | `signalp5` | 运行 SignalP 的 conda 环境名；设为空字符串表示使用当前环境 |
| `SIGNALP_JOBS` | `1` | SignalP/注释阶段同时处理的基因组数（并行度） |
| `THREADS` | `4` | dbtk 线程数 |
| `GENOME_EXT` | `fna` | 输入基因组扩展名 |

## 批量运行

批量输入由三部分组成：

- `data/genomes/` — 每个基因组一个 FASTA，扩展名由 `GENOME_EXT` 控制
- `data/reference/` — 每个基因组对应的原库注释 TSV
- `data/genome_metadata.tsv` — 记录每个基因组的域和参考表

输入表模板（TSV，含表头）：

```text
genome_id	domain	reference_tsv
GCA_000006155.2_ASM615v2_genomic	bacteria	GCA_000006155.2_annotation.tsv
GCA_000007185.1_genomic	archaea	GCA_000007185.1_annotation.tsv
```

- `genome_id`：`data/genomes` 下 FASTA 文件名去掉扩展名，例如 `GCA_000006155.2_ASM615v2_genomic`
- `domain`：`bacteria` 或 `archaea`
- `reference_tsv`：`data/reference` 下的注释文件名；输出命名为 `<reference_stem>_seq.tsv`，例如 `GCA_000006155.2_annotation_seq.tsv`

`run_batch.sh` 会校验：`data/genomes` 中每个 FASTA 都有且只有一条 metadata 记录，`domain` 合法，参考表存在。

```bash
export GPMSDB_PATH=/path/to/GPMsDB

bash scripts/run_batch.sh \
  data/genomes \
  data/reference \
  data/genome_metadata.tsv \
  results
```

单基因组也使用同一个入口：`genome_dir` 只放该 FASTA，metadata 只写一行。

dbtk 结束后，SignalP 与注释按基因组并行：`SIGNALP_JOBS` 指定同时处理的基因组数，默认 `1`（串行）。SignalP 单进程本身会占用多个核，建议按 `核数 / 5` 设置，例如 64 核机器用 12：

```bash
SIGNALP_JOBS=12 GPMSDB_PATH=/path/to/GPMsDB bash scripts/run_batch.sh \
  data/genomes data/reference data/genome_metadata.tsv results
```

某个基因组失败不会中断其他基因组，失败清单写入 `results/failed_genomes.txt`。

## 输出内容

```text
results/
├── dbtk/bins/<genome_id>/...              # 所有基因组的 dbtk 结果
├── <genome_id>/
│   ├── <reference_stem>_seq.tsv           # 最终注释表
│   ├── signalp/<genome_id>/...            # 该基因组的 SignalP 结果
│   └── logs/                              # 该基因组的运行日志
├── reproduction_summary.tsv               # 每个基因组的质量复现统计
└── failed_genomes.txt                     # 仅在有失败时生成：失败基因组与原因
```

`results/reproduction_summary.tsv` 汇总每个基因组的质量复现情况。每个基因组的 SignalP/注释日志在 `results/<genome_id>/logs/`；某个基因组失败时，其他基因组会继续处理并生成汇总表，但批量流程最终以非零状态退出。

注释 TSV 的列：

| 列 | 说明 |
| --- | --- |
| `mass_da` | 原库文件的 average MH+，保留原始文本 |
| `annotation` | 原库第二列（可能为空） |
| `sequence_id` | GPMsDB-dbtk 的基因/蛋白编号 |
| `seq` | `raw` 为完整序列；`met-removed` 为去掉起始 Met 的序列；`mature` 为 SignalP 成熟肽序列 |
| `type` | `raw` / `met-removed` / `mature` |

未匹配到候选的质量仍会输出：保留 `mass_da` 与 `annotation`，`sequence_id`、`seq`、`type` 三列为空。对应基因组在 `reproduction_summary.tsv` 中标记为 `partial`，不会因此中断批量流程。

## Rebuild 说明

本流程基于基因组重新预测蛋白并回填原库质量，**不能保证 100% 复现原库全部质量**：全库重建中 5,484 / 193,197 个基因组为 `partial`（共 29,310 / 163,241,506 条质量未匹配，占 0.018%）。完整度统计、未匹配成因及异常条目见 [REBUILD.md](REBUILD.md)。

