# BMI3 Project 12 · Phylogenetic Tree-Based Clustering

项目有两个交付入口。**单树聚类**把一棵带分支长度的 Newick 树和目标簇数 `k` 转成基因家族划分。**批量 Benchmark** 在同一批树上运行 DP 和 baselines，用参考标签评价结果。主方法 M1 在每簇至少有两个基因的约束下，用精确 DP 切除 `k−1` 条边，最小化各簇的组内成对树距离和除以簇大小的总和。

[当前运行命令](#当前运行命令)对应现在可运行的代码。[目标架构](#目标架构)规定文件职责和输入输出。公式及真实数据复跑结果见[当前方法与结果](docs/methods-and-results.md)。

## 最终交付

| 交付 | 输入 | 输出 |
| --- | --- | --- |
| 单树聚类 | Newick、`k`，以及可选的目标函数和最小簇大小 | `clusters.tsv`、`cut_edges.tsv` |
| 模拟数据生成 | 固定的模拟配置、随机种子、重复数 | `data/simulated/<batch>/` 下的样本、`manifest.tsv` 和实际使用的配置 |
| 方法比较 | 模拟批次或真实数据清单，以及要运行的方法 | `results/<run_id>/results.csv`、`predictions.tsv` |
| 报告产物 | 上一步的结果表 | 按条件汇总的指标、真实数据对比表，以及难度–ARI 和规模–运行时间两张图 |

正式的模拟结果沿用现有的 `difficulty` 与 `size` 两组实验。真实数据沿用 Actin 57 和 SERPINA 36。主表展示 `M1,B1,B2,B3,B4`，消融展示 `M1,M2,A1`。同一次运行可以计算七种方法，汇总时对同一个 M1 结果分别作比较。外部建好的推断树可以作为扩展数据，沿用同一个 Benchmark 接口。

## 目标架构

```text
src/
├── simulation/                 生成模拟树、序列和参考标签
│   ├── examples/               生成三组演示样本的脚本和配置
│   └── batch_generation/       批量生成难度和规模实验的数据
├── dataset_io/                 读取树、清单和标签，准备比较输入
├── tree_clustering/            我们的精确树切割 DP
├── baselines/                  对照聚类算法
├── evaluation/                 评分和错误归因
└── benchmark/                  运行方法比较，生成评分与汇总
data/
├── examples/                   可直接运行的四叶小树与清单
├── real/                       Actin 和 SERPINA 的真实树与参考标签
└── simulated/                  模拟器产物
```

```mermaid
flowchart LR
    S[模拟配置] --> G[Simulation]
    G --> L[Dataset Loader]
    R[真实树与参考清单] --> L
    L --> P[校验样本与准备树]
    P -->|匿名 Newick 和 k| M[方法注册表调用 DP 和 baselines]
    P -->|参考标签与 ID 映射| E[Evaluation]
    M -->|预测分组和状态| E
    E --> O[评分与预测文件]
    O --> H[汇总和绘图]
    C[单树 CLI] --> D[同一个 DP 实现]
    M --> D
```

### 模拟数据生成

现有模拟器按自己的配置和种子生成样本。实验入口按批次写到 `data/simulated/`，生产 Benchmark 从这里读取。

| 文件 | 职责 | 输入 → 输出 |
| --- | --- | --- |
| `src/simulation/engine_core.py` | 基因谱系、复制和丢失、分支长度、JC69 序列演化 | 模拟参数、物种树、随机数流 → 基因树节点、事件和序列 |
| `src/simulation/random_topology_simulator.py` | 抽取物种树和家族拓扑，生成一个样本并写盘 | 单样本配置、种子、输出目录 → `true_gene_tree.nwk`、`sequences.fasta`、`labels.tsv`、`metadata.json` 及模拟辅助文件 |
| `src/simulation/batch_generation/generate_benchmark.py` | 按 `difficulty` 和 `size` 批量生成样本，记录筛选诊断 | `benchmark_config.json`、可选重复数、输出目录 → 各样本目录、`manifest.tsv`、`benchmark_config_used.json` 和批次摘要 |
| `src/simulation/batch_generation/benchmark_config.json` | 正式模拟的参数来源，记录 `k`、难度、复制率水平、种子起点和重复数 | 组内选定的实验参数 → 批量生成器配置 |
| `src/simulation/examples/generate_difficulty_set.py` | 生成 easy、medium、hard 示例，供演示和联调 | `config_random_easy.json`、`config_random_medium.json`、`config_random_topology.json` → 三个样本目录和 `simulation_summary.md` |

### 数据读取与准备

| 文件 | 职责 | 输入 → 输出 |
| --- | --- | --- |
| `src/dataset_io/tree_io.py` | Newick 解析与读取、树的基本校验、路径距离、图表示和重新定根的底层操作 | Newick、`Tree` → `Tree`、距离矩阵或重新定根后的 Newick |
| `src/dataset_io/case_manifest.py` | 定义统一的 `Case`，读取 `cases.tsv`，通过 `read_truth` 解析两种标签表 | `cases.tsv` → `Case` 列表。标签表与列名 → `{叶 ID: 家族 ID}` |
| `src/dataset_io/simulated_datasets.py` | 将模拟样本适配成 `Case`，从 `metadata.json` 取 `k`，检查清单值是否一致。为比较、改根和计时共用数据参数 | 样本目录或 `manifest.tsv`，可选外部推断树与 `--split` → 一个或多个 `Case` |
| `src/dataset_io/prepare_case.py` | 校验树叶、参考标签和 `k`，匿名化叶名，生成用于比较的规范 Newick 文本 | `Case` → `PreparedCase`，含匿名 Newick、匿名参考标签和原始 ID 映射 |

`Case` 是两种来源共用的样本记录。它保存树和标签的路径，由评测时读取，同一份记录也可用于改根和计时工具。磁盘上的模拟 `manifest.tsv` 和真实 `cases.tsv` 继续使用当前格式。清单里的相对路径以清单所在目录为基准。

| `Case` 字段 | 约定 |
| --- | --- |
| `case_id` | 在一次比较中唯一，指向一棵具体的树。模拟批次用 `folder` 区分重复，真实数据用清单中的 `case_id` |
| `base_id` | 指向同一个原始样本。提交成对的真树和推断树时，使用不同的 `case_id` 和同一个 `base_id` |
| `scenario`、`tree_kind`、`split` | 场景、树类型和划分。模拟批次保留难度或规模，例如 `difficulty/k2/easy`。模拟数据默认 `development`，可用 `--split test` 标记独立测试批次 |
| `tree_path`、`truth_path`、`k` | Newick 和参考标签路径，以及目标簇数 |
| `label_columns` | 模拟器用 `leaf/family`，`cases.tsv` 用 `gene_id/family_id`。两类样本都要满足参考家族数等于 `k` |

先对原始叶名排序，再以 `base_id` 为种子打乱顺序，依次分配 `gene_000001` 之类的中性编号。Benchmark、改根和计时都用匿名树。成对的真树和推断树共用原始叶集合、标签和 `k`。生成开发集和测试集时，使用互不重叠的起始种子。同一起始种子产生的不同条件留在同一个 split。

`prepare_case(case)` 返回 `PreparedCase`，字段为 `case`、`newick`、`reference_labels` 和 `original_id_by_leaf`。后两项用匿名叶 ID 作键。Runner 给方法的输入只取 `PreparedCase.newick` 和 `Case.k`，评价读 `PreparedCase.reference_labels`。逐叶预测导出接入后可用 `original_id_by_leaf` 恢复原始叶名。

### 单树聚类、核心方法与评价

| 文件 | 职责 | 输入 → 输出 |
| --- | --- | --- |
| `run_cluster.py` | 读取单树、调用 DP、写出分组和切边 | 树路径、`k`、输出目录、`objective`、`min_size` → `clusters.tsv`、`cut_edges.tsv` |
| `src/tree_clustering/__init__.py` | 提供公共聚类接口 | 包导入 → `solve`、`Partition`、`Tree` 和 Newick 读取接口 |
| `src/tree_clustering/dp.py` | `q` / `pd` 分支代价、DP 状态转移和回溯 | `Tree`、`k`、`objective`、`min_size` → `Partition(labels, cut_edges, cost, degenerate)`，不可行时返回明确错误 |
| `src/tree_clustering/diagnostics.py` | 计算各簇代价、划分总成本与切边可达性 | 树、分组、目标函数或最小簇大小 → 代价或可达性判断 |
| `src/baselines/tree_baselines.py` | 最长枝、Ward、TreeCluster max、UPGMA 的实现 | `predict(newick, k)` → `{叶 ID: cluster_id}`，TreeCluster 无法达到 `k` 时给出 `K_UNATTAINABLE` |
| `src/benchmark/method_registry.py` | 集中注册方法 ID 和 DP 参数，统一 Benchmark、改根和计时命令的 `--methods` 解析，转换已知失败状态 | 方法 ID、Newick、`k` → 预测分组或方法状态。DP 执行、显示名称和诊断共用同一组参数 |
| `src/evaluation/metrics.py` | 逐叶匹配、ARI、成对 precision/recall、完全恢复、树距重叠和 DP 错误归因 | 同一套叶 ID 的预测与标签，按需加树和方法参数 → 一组评价字段 |

| 方法 ID | 实现 | 用途 |
| --- | --- | --- |
| `M1` | `q`-DP，`min_size=2` | 主方法 |
| `B1`、`B2`、`B3`、`B4` | 最长枝、Ward on √d、TreeCluster max、UPGMA | 主表基线 |
| `M2` | `pd`-DP，`min_size=2` | 目标函数消融 |
| `A1` | `q`-DP，`min_size=1` | 最小簇大小消融 |

若整合涉及核心方法变更，动代码前先说明改动及影响。这里的核心方法涵盖 DP 的目标、约束、状态转移、切边和同分规则，baselines 的方法定义与阈值策略，以及模拟器的生成机制。Benchmark 的匿名化与公共定根属于输入适配。它们可能改变同分划分的选择，或影响对根敏感的基线，实施时要对照验证并说明变化。

### 批量 Benchmark 与报告

| 文件 | 职责 | 输入 → 输出 |
| --- | --- | --- |
| `src/benchmark/__init__.py` | 包入口 | 允许 `python -m src.benchmark.<模块>` 运行对应命令 |
| `src/benchmark/run_benchmark.py` | 统一 CLI 和评分文件写出。接收 `--cases`、`--simulated` 或 `--manifest`，调用 Loader 和 Runner | 数据来源、`--methods`、`--out` → 每个样本和方法的评分记录 |
| `src/benchmark/evaluate_cases.py` | `evaluate_case(case, method_ids)` 读取和校验一个样本，准备同一棵树，再逐个调用方法、计时与评分 | `Case`、方法 ID → 每个方法的评分记录。逐叶预测导出接入后由此提供 |
| `src/benchmark/summarize.py` | 按 split、场景和树类型汇总。对同一棵树上的结果计算配对 ΔARI | `results.csv` → `summary_by_scenario.tsv`、`paired_delta.tsv`、`dp_diagnostics.tsv` |
| `src/benchmark/plot_results.py` **（计划新增）** | 从现成结果画两张报告图 | `results.csv`、`summary_by_scenario.tsv` → `difficulty_ari.png`、`size_runtime.png` |
| `src/benchmark/reroot_test.py` | 给同一棵匿名树指定不同的根，比较预测分组 | 样本清单、方法列表、根数量 → `reroot.tsv`，记录参考运行状态及改变、失败次数 |
| `src/benchmark/runtime_scaling.py` | 重复运行每种方法，记录耗时中位数 | 样本清单、方法列表、重复次数 → `runtime.tsv` |

`predict_s` 记录每次方法调用的秒数。公共树准备在计时前，评分在计时后。`results.csv` 每个 `(case_id, method)` 保留一行。树或标签无效时记录 `DATA_ERROR` 并继续，方法输出叶集合或簇数不匹配时分别记录 `LABEL_MISMATCH` 或 `K_MISMATCH`，也保留 `NO_LEGAL_PARTITION`、`K_UNATTAINABLE` 等方法状态。当前 CSV 把异常原因附在 `status` 字段。清单或模拟样本元数据读取失败时，命令会在终端打印原因并停止。

最终报告目录的目标布局如下。当前批量命令写出评分表，`summarize` 写出分场景统计、配对 ΔARI 和 DP 诊断。

```text
results/<run_id>/
├── results.csv
├── predictions.tsv
├── summary/
│   ├── summary_by_scenario.tsv
│   ├── paired_delta.tsv
│   ├── dp_diagnostics.tsv
│   └── biological_comparison.tsv
└── figures/
    ├── difficulty_ari.png
    └── size_runtime.png
```

| 文件 | 字段与汇总约定 |
| --- | --- |
| `results.csv` | 样本字段 `case_id, base_id, experiment, condition, tree_kind, split, seed, N, k_target`，执行字段 `method, k_observed, status, detail, predict_s`，评分字段 `ari, pair_precision, pair_recall, exact_recovery, n_singletons, overlap_O, truth_convex, truth_reachable, cost_pred, cost_truth, error_class`。缺失指标写 `NA` |
| `predictions.tsv` | 有效预测每棵树每个方法每片叶一行。列为 `case_id, method, gene_id, cluster_id, reference_family`，`gene_id` 用原始叶 ID |
| `summary_by_scenario.tsv` | 按 `experiment, condition, tree_kind, split, k_target, method` 分组。记录总样本数、成功数、成功率、平均 ARI、平均成对指标、叶数中位数及耗时中位数。分组准确性用成功记录计算 |
| `paired_delta.tsv`、`dp_diagnostics.tsv` | 逐树配对计算 M1 相对比较方法的 ΔARI，记录共同成功的样本数。DP 表汇总不可达、目标错配、同分等诊断 |
| `biological_comparison.tsv`、两张 PNG | 真实数据逐数据集比较。难度图按 `k` 展示各方法在 easy、medium、hard 的 ARI。规模图用实际叶数 `N` 和运行时间 |

### 测试与整合验收

| 文件 | 验证内容 |
| --- | --- |
| `tests/test_tree_io.py` | Newick 合法性、分支长度和重新定根后的距离一致性 |
| `tests/test_dp.py`、`tests/treegen.py` | 随机小树与穷举参考，覆盖 `q`、`pd`、最小簇约束和不可行输入 |
| `tests/test_baselines.py` | 基线能返回正确数量的簇，并记录 TreeCluster 的不可达情况 |
| `tests/test_evaluate.py` | 标签按叶 ID 对齐、重命名不影响指标、可达性及错误归因 |
| `tests/test_pipeline.py` | 用固定小树覆盖两类清单、单树 CLI、错误记录、匿名叶名和按 split 汇总 |
| `pytest.ini`、`requirements.txt` | 测试发现规则和环境依赖 |

交付以三条路径验收。一棵树可输出分组和切边。一批固定配置的模拟树可从生成一路跑到评分、汇总和图。真实数据清单可用同一个 Benchmark 入口生成对比表。维护者按下面的命令先复现已有实现，再依据上面的接口归并代码。

## 当前运行命令

以下命令从仓库根目录运行。`requirements.txt` 中的版本来自原团队的 Windows Python 3.14 环境。

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pytest
```

单树聚类默认 `--objective q --min-size 2`。输入使用带有限非负枝长的 Newick 和唯一、无空格的未加引号叶 ID。四叶示例预期分成两组，DP 总代价为 2，M1 的 ARI 为 1。每次使用专门的输出目录。

```bash
python run_cluster.py --tree data/examples/demo.nwk --k 2 --out results/demo
python -m src.benchmark.run_benchmark --cases data/examples/cases.tsv --out results/demo/results.tsv
```

正式模拟的生成器和真实数据入口已可运行。生成器需要新的输出目录，试跑时可传 `--replicates 1`。

```bash
python src/simulation/batch_generation/generate_benchmark.py --out data/simulated/benchmark_pilot --replicates 1
python -m src.benchmark.run_benchmark --manifest data/simulated/benchmark_pilot/manifest.tsv --out results/simulated_batch.csv
python -m src.benchmark.run_benchmark --cases data/real/cases.tsv --out results/biological.tsv
python -m src.benchmark.summarize --results results/simulated_batch.csv --out results/summary
python -m src.benchmark.reroot_test --manifest data/simulated/benchmark_pilot/manifest.tsv --out results/reroot.tsv
python -m src.benchmark.runtime_scaling --manifest data/simulated/benchmark_pilot/manifest.tsv --out results/runtime.tsv
```

`summarize` 生成按 split、场景和树类型分开的统计、配对 ΔARI 和 DP 诊断三个表。单个模拟样本可用 `--simulated <样本目录>`，还可追加 `--tree <inferred.nwk>`。推断树使用模拟 FASTA 自带的原始叶名，Benchmark 会使用与真树一致的匿名映射。更多生成选项见[模拟器参数说明](src/simulation/README.md)。
