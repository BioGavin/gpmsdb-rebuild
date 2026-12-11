# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## 项目目标

复现 GPMsDB (R01-RS95) 的数据库构建流程：GPMsDB-dbtk 处理基因组 → SignalP 5.0 预测成熟肽并计算质量 → 将序列编号、`seq`、`type` 回填到原库注释表。支持单基因组和批量处理。

## 常用命令

```bash
# 批量（推荐）
GPMSDB_PATH=/path/to/GPMsDB bash scripts/run_batch.sh \
  data/genomes data/reference data/genome_metadata.tsv results

# 单基因组：metadata 只写一行，genome_dir 只放该 FASTA，仍用 run_batch.sh
GPMSDB_PATH=/path/to/GPMsDB bash scripts/run_batch.sh \
  <genome_dir> <reference_dir> <one_row_metadata.tsv> results/<name>

# 测试
python3 -m pytest
```

环境变量：`GPMSDB_PATH`（必填）、`DBTK_ENV`（默认 `gpmsdb-dbtk`）、`SIGNALP_ENV`（默认 `signalp5`）、`SIGNALP_JOBS`（默认 `1`，SignalP/注释阶段并行处理的基因组数）、`THREADS`、`GENOME_EXT`；环境名设为空字符串表示使用当前环境。README 有环境构建说明。

## 架构

`scripts/` 下平铺 shell 与 Python，不构成 Python 包：

- `run_batch.sh` — 校验 metadata；后台运行 dbtk 并由 `dbtk_progress.py` 显示进度；把 SignalP/注释阶段交给 `parallel_batch.py`；生成 `results/reproduction_summary.tsv`。
- `parallel_batch.py` — 先用 `SIGNALP_JOBS` 个 worker 并行跑所有基因组的 SignalP，再并行跑注释；每个阶段一条进度条，SignalP 失败的基因组跳过注释；失败记录到 `results/failed_genomes.txt`，不中断其他基因组。
- `progress_bar.py` — 进度条实现：以 `[dbtk]`/`[signalp]`/`[annotation]` 等阶段标签开头；TTY 下原地刷新，输出重定向时每 10% 或 60 秒打印一行；`NO_PROGRESS=1` 关闭。
- `dbtk_progress.py` — dbtk 阶段按 `bins/<genome_id>/mw_s.txt` 轮询已完成基因组数，dbtk 进程退出后做最终统计。
- `batch_metadata.py` — 解析/校验 `genome_id`/`domain`/`reference_tsv`，要求 metadata 与 `data/genomes` 中的 FASTA 一一对应；输出名为 `<reference_stem>_seq.tsv`。
- `summarize_batch.py` — 读取每个基因组的输出 TSV 与参考表，统计匹配数、`raw`/`met-removed`/`mature` 计数和状态（`ok`/`partial`/`failed`）。
- `01_dbtk.sh` — 调用 `GPMsDB_dbtk genome_wf`，输出 `bins/<genome>/{genes.faa,mw.txt,mw_s.txt}`。
- `02_signalp.sh` — 第 3 个参数是 domain；可选第 4 个参数 `genome_id` 只处理一个 bin。细菌跑 `g+`/`g-`，古菌跑 `arch`。
- `03_annotation.sh` — 解析 dbtk 与 SignalP 结果，调用 `build_annotation.py`，再跑 `verify_reproduction.py`。
- `mass.py` — 用 AST 从已安装的 `GPMsDB_dbtk/mw.py` 读取 `aawa`/`aawm`（它们在 `Mw.run()` 内），计算 average/monoisotopic MH+。
- `dbtk_masses.py` — 读 `mw.txt`/`mw_s.txt`；`mw.txt` 的质量已是“必要时去 Met”的结果，按序列前缀 `M` + `GASPVTC` 判定 `raw` / `met-removed`。另从 `genes.faa`/`genes.fna` 为 `start_type=Edge` 且首密码子是起始密码子的基因生成两种候选：按起始密码子翻译为 Met 后去 Met，或保留 Met。
- `signalp_mature.py` — 读 `*_mature.fasta`，计算成熟肽质量；严格窗口 `2000 < mass < 15000`；跨模型按 `(sequence_id, seq)` 去重。
- `build_annotation.py` — 原库质量按 6 位小数量化匹配候选；同一质量有多个候选时按序列去重（相同序列只留一个），仍有多个则按 `sequence_id` 确定性选取；主候选缺失时回退到边基因候选，仍无候选则保留质量与 annotation、其余三列留空；输出 `mass_da`、`annotation`、`sequence_id`、`seq`、`type`。
- `verify_reproduction.py` — 校验行数、质量顺序、合法 `type`，可选 `--expect` 分类计数；三列全空的未匹配行视为合法。

## 关键不变量

- 质量为 average MH+，不是 monoisotopic。
- 未匹配质量不中止基因组：对应行后三列留空，汇总状态为 `partial`。
- 质量窗口与 dbtk 一致：严格 `2000 < mass < 15000`。
- 原库第一列是质量文本，输出时保留原字符串；第二列是可选的 annotation。
- 批量输出布局：`results/dbtk/bins/<genome_id>/`、`results/<genome_id>/<reference_stem>_seq.tsv`、`results/<genome_id>/logs/`、`results/reproduction_summary.tsv`。
- metadata 的 `domain` 只能是 `bacteria` 或 `archaea`；每个 FASTA 必须有一条且仅有一条记录。
- 本 demo 的预期分布：细菌 GCA_000006155.2 为 1855 = 1221 raw + 496 met-removed + 138 mature；古菌 GCA_000007185.1 的参考表为 372 条质量。

## 数据

`data/` 提交到仓库：`genomes/` 输入、`reference/` 原库表、`genome_metadata.tsv` 批量输入表、`demo/` 参考输出（测试用，批量/单基因组流程不读取）。`results/` 忽略。
