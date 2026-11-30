# BMI3 Project 12 · Phylogenetic Tree-Based Clustering

项目有两个交付入口。**单树聚类**把一棵带分支长度的 Newick 树和目标簇数 `k` 转成基因家族划分。**批量 Benchmark** 在同一批树上运行 DP 和 baselines，用参考标签评价结果。主方法 M1 在每簇至少有两个基因的约束下，用精确 DP 切除 `k−1` 条边，最小化各簇的组内成对树距离和除以簇大小的总和。

[当前运行命令](#当前运行命令)对应现在可运行的代码。[目标架构](#目标架构)规定文件职责和输入输出。公式及真实数据复跑结果见[当前方法与结果](docs/methods-and-results.md)。

## 最终交付

| 交付 | 输入 | 输出 |
| --- | --- | --- |
| 单树聚类 | `tree.nwk`、终端输入 `k` | `clusters.tsv`、`cut_edges.tsv` |
| 模拟数据生成 | 固定的模拟配置、随机种子、重复数 | `data/simulated/<batch>/` 下的样本、`manifest.tsv` 和实际使用的配置 |
| 方法比较 | 模拟批次或真实数据清单，以及要运行的方法 | `results/<run_id>/results.csv` |
| 报告产物 | 上一步的结果表 | 按条件汇总的指标、真实数据对比表，以及难度–ARI 和规模–运行时间两张图 |

正式的模拟结果沿用现有的 `difficulty` 与 `size` 两组实验。真实数据沿用 Actin 57 和 SERPINA 36。主表展示 `M1,B1,B2,B3,B4`，消融展示 `M1,M2,A1`。同一次运行可以计算七种方法，汇总时对同一个 M1 结果分别作比较。外部建好的推断树可以作为扩展数据，沿用同一个 Benchmark 接口。

## 目标架构

```text
src/
├── simulation/                 生成模拟树、序列和参考标签
│   └── batch_generation/       批量生成难度和规模实验的数据
├── input/                      读取基因树输入
│   └── gene_tree.py            单树和 Benchmark 共用的基因树操作
├── tree_clustering/            我们的精确树切割 DP
└── benchmark/                  运行方法比较，生成评分与汇总
    ├── baselines.py            四种对照聚类方法
    ├── run_benchmark.py        读取样本，逐个运行方法并写评分表
    └── summarize.py            从评分表计算实验汇总
data/
├── examples/                   可直接运行的四叶小树与清单
├── real/                       Actin 和 SERPINA 的真实树与参考标签
└── simulated/                  模拟器产物
extras/
├── real_metadata/              Actin 和 SERPINA 的来源明细
├── simulation_examples/        生成三组演示样本的脚本和配置
└── tests/                      测试和测试配置
docs/                           方法、结果和模拟器说明
```

```mermaid
flowchart LR
    S[模拟配置] --> G[Simulation]
    G --> L[读取 Benchmark 样本]
    R[真实树与参考清单] --> L
    L --> P[校验样本与准备树]
    P -->|匿名树和 k| M[运行 DP 和 baselines]
    P -->|参考标签| E[对照参考标签评分]
    M -->|预测分组和状态| E
    E --> O[评分表]
    O --> H[汇总表]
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

演示用的三组样本可以从 [extras/simulation_examples](extras/simulation_examples/) 生成。

### 数据读取与准备

| 文件 | 职责 | 输入 → 输出 |
| --- | --- | --- |
| `src/input/gene_tree.py` | 读取格式正确的 Newick，计算路径距离和重新定根 | Newick、`Tree` → `Tree`、距离矩阵或重新定根后的 Newick |

Benchmark 从 `cases.tsv` 或模拟样本读取树路径、标签路径和 `k`，用字典保存每个样本。清单中的相对路径以清单所在目录为基准。真实样本的标签列是 `gene_id` 和 `family_id`，模拟样本是 `leaf` 和 `family`，模拟样本的 `k` 取自 `metadata.json` 的 `family_count`。两类样本的参考家族数都应等于 `k`。

`case_id` 指向一棵具体的树。成对的真树和推断树使用不同的 `case_id` 和同一个 `base_id`，共用叶集合、标签和 `k`。Benchmark 先对叶名排序，再以 `base_id` 为种子打乱，给它们分配 `gene_000001` 之类的编号。各方法使用同一棵匿名树，评分时用同一套编号对照参考标签。

模拟批次按场景保留难度或规模，例如 `difficulty/k2/easy`。模拟数据默认标为 `development`，可用 `--split test` 标记独立测试批次。生成开发集和测试集时，使用互不重叠的起始种子。同一起始种子产生的不同条件留在同一个 split。

### 单树聚类与核心方法

| 文件 | 职责 | 输入 → 输出 |
| --- | --- | --- |
| `run_cluster.py` | 读取单树、按 M1 聚类并写出分组和切边 | `tree.nwk`、`k` → `clusters.tsv`、`cut_edges.tsv` |
| `src/tree_clustering/__init__.py` | 提供公共聚类接口 | 包导入 → `solve`、`Partition`、`Tree` 和 Newick 读取接口 |
| `src/tree_clustering/dp.py` | `q` / `pd` 分支代价、DP 状态转移和回溯 | `Tree`、`k`、`objective`、`min_size` → `Partition(labels, cut_edges, cost, degenerate)`，不可行时返回明确错误 |
| `src/tree_clustering/diagnostics.py` | 计算各簇代价、划分总成本与切边可达性 | 树、分组、目标函数或最小簇大小 → 代价或可达性判断 |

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
| `src/benchmark/baselines.py` | 最长枝、Ward、TreeCluster max 和 UPGMA 各一个函数 | Newick 树文本和 `k` → 一个从叶 ID 到簇号的字典。无法达到 `k` 时返回 `None`，Benchmark 记录 `K_UNATTAINABLE` |
| `src/benchmark/run_benchmark.py` | 读取样本、统一叶名，再逐个运行、计时和评分。文件开头的 `METHODS` 字典集中列出方法及 DP 参数 | `--cases`、`--simulated` 或 `--manifest` → 每个样本和方法的评分记录。默认跑全部方法，可用 `--methods M1,B1` 选其中几个 |
| `src/benchmark/summarize.py` | 按 split、场景、树类型和方法汇总分数、耗时和 DP 诊断。对同一棵树上的结果计算 M1 和其他方法的 ΔARI | CSV 或 TSV 评分表 → `summary_by_scenario.tsv`、`paired_delta.tsv`、`dp_diagnostics.tsv` |

`run_benchmark.py` 按基因 ID 对齐预测分组和参考标签，计算 ARI、成对精确率和召回率、完全恢复、树距重叠，以及 DP 的可达性和成本诊断。

`predict_s` 记录每次方法调用的秒数。公共树准备在计时前，评分在计时后。`results.csv` 每个 `(case_id, method)` 保留一行。树或标签无效时记录 `DATA_ERROR` 并继续，方法输出叶集合或簇数不匹配时分别记录 `LABEL_MISMATCH` 或 `K_MISMATCH`，也保留 `NO_LEGAL_PARTITION`、`K_UNATTAINABLE` 等方法状态。当前 CSV 把异常原因附在 `status` 字段。清单或模拟样本元数据读取失败时，命令会在终端打印原因并停止。

批量运行和汇总生成以下文件。

```text
results/<run_id>/
├── results.csv
└── summary/
    ├── summary_by_scenario.tsv
    ├── paired_delta.tsv
    └── dp_diagnostics.tsv
```

| 文件 | 字段与汇总约定 |
| --- | --- |
| `results.csv` | 包括样本 ID、场景、树类型、叶数 `N`、目标与预测簇数、方法、状态、指标和 `predict_s`。缺失指标写 `NA` |
| `summary_by_scenario.tsv` | 按 `split, scenario, tree_kind, method` 分组。记录总数、成功数、成功率、平均 ARI、平均成对指标、平均单基因簇数和叶数中位数。平均分和耗时中位数用成功记录计算 |
| `paired_delta.tsv` | 找到 M1 和比较方法都成功的样本，逐棵树计算 `M1 ARI − 比较方法 ARI`，再报告平均差值和样本数 |
| `dp_diagnostics.tsv` | 汇总 DP 成功结果的参考划分可达性，以及不可达、目标错配、同分等诊断 |

报告的真实数据对比表可以直接用真实树的评分表。[真实数据来源明细](extras/real_metadata/) 含物种和基因注释。难度图可用平均 ARI，规模图可用实际叶数 `N` 和 `predict_s`。改根验证随树和 DP 的测试运行。

### 测试与整合验收

| 文件 | 验证内容 |
| --- | --- |
| `extras/tests/test_gene_tree.py` | 读取 Newick、分支长度和重新定根后的距离一致性 |
| `extras/tests/test_dp.py`、`treegen.py` | 随机小树与穷举参考，覆盖 `q`、`pd`、最小簇约束和不可行输入 |
| `extras/tests/test_baselines.py` | 基线能返回正确数量的簇，并记录 TreeCluster 的不可达情况 |
| `extras/tests/test_evaluate.py` | 标签按叶 ID 对齐、重命名不影响指标、可达性及错误归因 |
| `extras/tests/test_pipeline.py` | 用固定小树覆盖两类清单、单树 CLI、错误记录、匿名叶名和按 split 汇总 |
| `extras/tests/pytest.ini` | 测试发现规则 |

交付以三条路径验收。一棵树可输出分组和切边。一批固定配置的模拟树可从生成一路跑到评分和汇总。真实数据清单可用同一个 Benchmark 入口生成对比表。

## 当前运行命令

以下命令从仓库根目录运行。`requirements.txt` 中的版本来自原团队的 Windows Python 3.14 环境。

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pytest extras/tests
```

单树聚类使用 M1（目标函数为 `q`，每组至少两个基因）。把输入树存为仓库根目录下的 `tree.nwk`。树的枝长应为有限非负数，叶 ID 应唯一、无空格且不带引号。运行 `python run_cluster.py` 后输入 `k` 即可。可以用 `data/examples/demo.nwk` 试跑，输入 `2` 时，两张结果表写入 `results/tree_k2/`。用相同的 `k` 重跑会覆盖对应目录的两张表。

`clusters.tsv` 每行记录一个基因及其分组。 `cut_edges.tsv` 每行记录一条切边的子节点、父节点和枝长。

```bash
python run_cluster.py
python -m src.benchmark.run_benchmark --cases data/examples/cases.tsv --out results/demo_benchmark.tsv
```

正式模拟的生成器和真实数据入口已可运行。生成器需要新的输出目录，试跑时可传 `--replicates 1`。

```bash
python src/simulation/batch_generation/generate_benchmark.py --out data/simulated/benchmark_pilot --replicates 1
python -m src.benchmark.run_benchmark --manifest data/simulated/benchmark_pilot/manifest.tsv --out results/simulated_batch.csv
python -m src.benchmark.run_benchmark --cases data/real/cases.tsv --out results/biological.tsv
python -m src.benchmark.summarize --results results/simulated_batch.csv --out results/summary
```

`summarize` 生成按 split、场景和树类型分开的统计、配对 ΔARI 和 DP 诊断三个表。单个模拟样本可用 `--simulated <样本目录>`，还可追加 `--tree <inferred.nwk>`。推断树使用模拟 FASTA 自带的原始叶名，Benchmark 会使用与真树一致的匿名映射。更多生成选项见[模拟器参数说明](docs/simulation.md)。
