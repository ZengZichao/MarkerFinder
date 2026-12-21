# 基准测试工具集：外部数据复现与嵌合体阳性对照

[English version](README.EN.md)

目的：用**外部**数据支持偏差检测。本目录不会自动下载任何内容——GB 量级的下载与
生信工具都必须由用户显式触发。

## 范围

本目录提供基准测试的数据契约、溯源门禁、嵌合体真值校验、度量工具、反向消融工具与
契约测试。它不包含端到端打分流水线：`run_benchmark.py` 负责检查前置条件，并在
未配置输入的阶段打印 `NOT EXECUTED`；`make_chimeras.py` 校验真值，不执行序列替换本身。

## 目录内容

| 路径 | 作用 |
|---|---|
| `expected/accessions.yaml` | GTDB ar53 目阶元模板：30 个基因组（25 个目内 + 5 个外群）及溯源段；选取规则见[来源 / 许可证 / 引用](#来源--许可证--引用) |
| `expected/chimera_positives.yaml` | 植入型嵌合体真值模板（位置已知的 HGT 阳性） |
| `expected/taxonomy_mustpass.yaml` | “must-pass” 分类学关系模板 |
| `fetch_datasets.sh` | 从 NCBI 下载 accession 集合到 `downloads/`（不入库） |
| `make_chimeras.py` | 嵌合体真值门禁：校验 `expected/chimera_positives.yaml` 与 `downloads/manifest.sha256`；序列替换另行完成 |
| `run_benchmark.py` | 前置检查驱动：探测外部工具、下载清单、溯源记录与消融参数；对未配置输入的阶段打印 `NOT EXECUTED` |
| `metrics.py` | precision / recall / F1 + 块自助法置信区间（块 = 基因组） |
| `provenance.py` | [`expected/accessions.yaml`](expected/accessions.yaml) 的 `provenance:` 段：DOI / 许可证 / 获取日期 / 校验和记录；不完整时 `run_benchmark` 拒绝运行 |
| `ablation.py` | 反向消融（[如何运行](#如何运行由用户触发)第 4 步）：比较两个仅在**唯一一个**因子上不同的排序，否则拒绝 |
| `perf_probe.py` | 性能预算探针：在合成数据（60 个 marker x 60 个类群，种子 `20260920`）上为纯 Python 路径计时，并与 60 秒上限比较；它不读随包数据、不调用外部工具，而把“占运行总时长 5%”的分母留给用户自己的日志 |
| `test_metrics_selfcheck.py` | pytest：指标自检，含 must-fail 对照 |
| `test_provenance_contract.py` | pytest：[`provenance.py`](provenance.py) 门禁是双向的（随包模板必须 FAIL，填好的记录必须 PASS） |
| `test_ablation_contract.py` | pytest：[`ablation.py`](ablation.py) 拒绝规则、tau 对照与参数处理 |

## 如何运行（由用户触发）

```bash
# 1. 下载基因组（GB 量级，需要网络 + 至少 5 GB 磁盘余量；低于 5 GB 时脚本拒绝运行并以 2 退出）
bash tests/benchmark/fetch_datasets.sh

# 2. 校验嵌合体真值清单
python tests/benchmark/make_chimeras.py --downloads tests/benchmark/downloads

# 3. 基准前置检查（需要 mafft/trimal/FastTree/fasttree/astral 在 PATH 中；iqtree3 不在这个必需列表里）
python tests/benchmark/run_benchmark.py --downloads tests/benchmark/downloads

# 4. 反向消融——两次已完成的运行，且只声明一个改变因子。
#    该阶段不需要比对工具：它只读两个排序 TSV 并比较。
python tests/benchmark/ablation.py \
    --run-a run_with_filter/Phase5_reports/markerfinder.marker_summary.tsv \
    --run-b run_without_filter/Phase5_reports/markerfinder.marker_summary.tsv \
    --score-column marker_quality_score \
    --factor hgt_filter=on:off --out-dir ablation_out
```

[`ablation.py`](ablation.py) 规则：省略 `--factor` 会被拒绝（没有指明原因的排序差异
不构成消融）；再传一个指明不同因子的 `--factor` 同样被拒绝，因为差异将无法归因。
声明的设置完全相同也会被拒绝，因为因子没有实际变化就不构成消融。分歧以“平局校正后的
Kendall tau-b”以及逐 marker 的秩位移报告在 `<prefix>.ablation.tsv` 中；得分为 `NA`
的 marker 会被剔除并在 stderr 上点名，而不会被当作零分参与排序。`--score-column`
默认为 `overall_score`，而 `markerfinder.marker_summary.tsv` 没有这一列；针对该产物
请像上面的命令那样显式传入 `--score-column marker_quality_score`。

如果缺少 mafft/trimal/FastTree/fasttree/astral 中的任何一个，`run_benchmark` 会逐阶段
打印 `NOT EXECUTED` 并以非零退出码退出；缺少前置条件时，基准测试从不报告通过。

## 来源 / 许可证 / 引用

* 基因组：`expected/accessions.yaml` 中列出的 NCBI RefSeq accession
  （选取规则见 [`expected/accessions.yaml`](expected/accessions.yaml)：一个 GTDB ar53 目，目内 25 个代表基因组 + 目外 5 个外群代表）。
* 前置条件：下载前先配置 `expected/accessions.yaml`。把 `order` 从
  `REPLACE_WITH_ORDER_NAME` 改为具体的 GTDB ar53 目，填入 accession，并填写
  `provenance:` 下五项（`source_registry`、`doi`、`license`、`retrieved_utc`、
  `checksum_sha256`）。在此之前，`fetch_datasets.sh` 会拒绝下载并以 2 退出，
  `run_benchmark` 也会因溯源记录不完整而拒绝运行。端到端打分阶段不在本工具集范围内
  （见“范围”）。
* 分类学真值：GTDB r53（Parks 等 2021，doi:10.1038/s41587-021-00960-6）。
* 下载得到的数据**不进入版本库**；`downloads/` 已被 git 忽略，
  `fetch_datasets.sh` 会把每个文件的 SHA-256 记入 `downloads/manifest.sha256`。
  该脚本只调用 `shasum -a 256`，没有 `sha256sum` 回退；`shasum` 随 Perl 提供，
  因此在缺少它的机器上，脚本自身的 `set -euo pipefail` 会在写清单这一步中止运行。