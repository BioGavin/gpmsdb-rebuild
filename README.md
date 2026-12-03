# gpmsdb-rebuild

复现 GPMsDB (RS95) 数据库构建流程的脚本与 workflow 集合。

## 流程

1. **基因组处理** — 使用 [GPMsDB-dbtk](https://github.com/ysekig/GPMsDB-dbtk) 处理基因组输入，输出一个结果文件夹。
2. **成熟肽预测与质量计算** — 使用 SignalP 5.0 预测信号肽切割位点，得到成熟肽；细菌同时运行 gram+ 与 gram- 模型，古菌使用 arch 模型；随后计算成熟肽质量。
3. **注释表扩增** — 基于原始库文件 `GCA_000006155.2_annotation.tsv`，为每条蛋白补充序列编号、`seq` 与 `type`（`raw` / `met-removed` / `mature`）等列，重新输出一个 TSV。

## 依赖

- GPMsDB-dbtk
- SignalP 5.0
- HMMER

> 具体脚本与 workflow 命令随实现补全。
