# gpmsdb-rebuild

复现 GPMsDB (R01-RS95) 数据库构建流程：从基因组 FASTA 出发，经 GPMsDB-dbtk、SignalP 5.0 得到理论质量，并把序列信息回填到原库注释表。

## 流程

1. **基因组处理** — `GPMsDB-dbtk genome_wf` 用 Prodigal 预测基因、HMMER 找标记基因，输出 `bins/<genome>/{genes.faa,mw.txt,mw_s.txt}` 与 `peak_list_genomes.tsv`。
2. **成熟肽预测** — 对 `genes.faa` 运行 SignalP 5.0：
   - 细菌：同时运行 `gram+` 与 `gram-`；
   - 古菌：运行 `arch`。
   得到 `*_mature.fasta`，按 GPMsDB-dbtk 的 average MH+ 质量表计算成熟肽质量。
3. **注释表扩增** — 以原库文件 `GCA_000006155.2_annotation.tsv` 为基底，为每个质量匹配序列编号、`seq` 与 `type`，输出新的 TSV。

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
| `THREADS` | `4` | dbtk 线程数 |
| `GENOME_EXT` | `fna` | 输入基因组扩展名 |

## 运行

```bash
export GPMSDB_PATH=/path/to/GPMsDB

bash scripts/run_all.sh \
  data/genomes \
  data/reference/GCA_000006155.2_annotation.tsv \
  results/anthracis \
  bacteria
```

结果写入 `results/anthracis/annotation.tsv`。古菌把最后一个参数改为 `archaea`。

也可以分步运行：

```bash
bash scripts/01_dbtk.sh data/genomes results/anthracis/dbtk
bash scripts/02_signalp.sh results/anthracis/dbtk results/anthracis/signalp bacteria
bash scripts/03_annotation.sh \
  results/anthracis/dbtk results/anthracis/signalp \
  data/reference/GCA_000006155.2_annotation.tsv \
  results/anthracis/annotation.tsv bacteria
```

`03_annotation.sh` 末尾会自动运行 `verify_reproduction.py` 校验质量顺序、行数与 `type` 合法性。若要核对本 demo 的分类计数：

```bash
python3 scripts/verify_reproduction.py \
  --rebuilt results/anthracis/annotation.tsv \
  --reference data/reference/GCA_000006155.2_annotation.tsv \
  --expect raw=1221,met-removed=496,mature=138
```

## 输出列

| 列 | 说明 |
| --- | --- |
| `mass_da` | 原库文件的 average MH+，保留原始文本 |
| `annotation` | 原库第二列（可能为空） |
| `sequence_id` | GPMsDB-dbtk 的基因/蛋白编号 |
| `seq` | `raw` 为完整序列；`met-removed` 为去掉起始 Met 的序列；`mature` 为 SignalP 成熟肽序列 |
| `type` | `raw` / `met-removed` / `mature` |

## 复现规则

- dbtk 的 `mw.txt` 已按“起始 Met + `GASPVTC` 则去 Met”计算质量；`mw_s.txt` 是其 2000–15000 Da 过滤结果。`dbtk_masses.py` 通过序列前缀判定 `raw` / `met-removed`。
- SignalP 成熟肽质量用 dbtk 的 average MH+ 质量表计算；窗口为严格 `2000 < mass < 15000` Da。
- 细菌合并 `g+` 与 `g-` 的成熟肽，按 `(sequence_id, seq)` 去重；同一蛋白的不同成熟肽序列（不同切割位点）都会保留。
- 原库质量按 6 位小数量化后匹配；每个质量必须恰好命中一个候选，出现一对多会报错。
- 本 demo（GCA_000006155.2，Bacillus anthracis）的 1855 条质量由 1221 条 `raw`、496 条 `met-removed`、138 条 `mature` 组成（`g+` 独有 34、`g-` 独有 23、两者共有 81）。

## 数据

- `data/genomes/GCA_000006155.2_ASM615v2_genomic.fna` — 输入基因组（Bacillus anthracis）
- `data/reference/GCA_000006155.2_annotation.tsv` — 原库注释表（无表头）
- `data/demo/dbtk/bins/...` 与 `data/demo/signalp/...` — 参考输出，供测试与对照；`run_all.sh` 不会使用它们

`results/` 为运行产物，不提交。

## 测试

```bash
pip install pytest
python3 -m pytest
```

测试使用 `data/demo` 中的参考输出，覆盖：

- `mw.py` 质量表解析与 MH+ 计算
- dbtk `raw` / `met-removed` 分类（1221 / 496）
- SignalP 各模型候选数（`g+` 115、`g-` 104、并集 138、交集 81）
- 最终 TSV 的 1855 行与分类计数
- 复现校验脚本

## 目录

```
scripts/    # shell workflow 与 Python 解析/构建脚本
tests/      # pytest
data/       # 输入、原库表、参考输出
results/    # 运行输出（gitignore）
```
