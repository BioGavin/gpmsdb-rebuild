# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## 项目目标

本仓库用于复现 GPMsDB (RS95) 数据库的构建流程。仓库中的 Python 脚本与 shell workflow 按顺序完成基因组处理、成熟肽预测与质量计算、注释 TSV 扩增三个步骤。

## 外部工具

流程依赖以下外部程序，脚本通过环境变量或配置文件定位它们（不要硬编码个人机器路径）：

- **GPMsDB-dbtk** — <https://github.com/ysekig/GPMsDB-dbtk>，处理基因组输入并生成结果目录
- **SignalP 5.0** — 预测信号肽与成熟肽；细菌需同时运行 gram+ 与 gram- 模型，古菌使用 arch 模型
- **HMMER** — 序列搜索/注释

## 流水线架构

1. **基因组处理 (`GPMsDB-dbtk`)**：输入基因组（FASTA/GFF 等），输出包含蛋白序列与注释的结果文件夹。
2. **成熟肽与质量**：对蛋白序列运行 SignalP 5.0（按物种域选择模型；细菌双模型结果需合并），得到成熟肽序列，并计算成熟肽质量。
3. **注释表扩增**：以 `GCA_000006155.2_annotation.tsv` 为基底，为每条蛋白扩充序列编号、`seq` 与 `type` 列：
   - `raw` — 原始序列（含起始 Met）
   - `met-removed` — 去除起始 Met 的序列
   - `mature` — SignalP 预测的成熟肽序列

   最终重新输出一个 TSV。

## 待确认约定

- 原始 TSV 的列定义与合并键以实际文件为准。
- HMMER 在流程中的具体用途需对照 GPMsDB-dbtk 的文档确认。
- 命令行入口、目录布局与运行方式在实现后补充到本节。
