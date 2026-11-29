# 当前方法与结果

## 聚类方法

输入是带分支长度的 Newick 基因树和目标簇数 `k`。每个方法输出叶 ID 到簇 ID 的映射。参考标签用于评价。

| 方法 | 定义 |
| --- | --- |
| M1 | 精确树切割 DP，最小化簇内成对树距离和除以簇大小的总和，每簇至少 2 个基因 |
| B1 | 按枝长优先切断 `k−1` 条边，每次切断仍要保留含基因的分组 |
| B2 | 对树上路径距离开平方，再做 Ward 层次聚类 |
| B3 | TreeCluster 的 `max` 模式。搜索给出 `k` 簇的阈值，无法达到时记录 `K_UNATTAINABLE` |
| B4 | 对树上路径距离做 UPGMA 平均连接聚类 |
| M2 | 使用簇最小生成子树的枝长总和作为 DP 目标，每簇至少 2 个基因 |
| A1 | 使用 M1 的 DP 目标，允许单基因簇 |

DP 的状态记录已关闭簇数、当前开放簇在子树内的基因数和该簇最终大小。对于最终含 `n` 个基因的簇，保留长度为 `w` 的边时，若其一侧有 `a` 个簇内基因，则 `q` 的边代价为 `w × a × (n−a) / n`，`pd` 在 `0 < a < n` 时计入 `w`。切边时检查簇能否以声明的大小关闭，完成后回溯输出切边与标签。 [DP 实现](../src/tree_clustering/dp.py)

## 评价与复跑

批量 Benchmark 先对树叶匿名化，再使用同一棵规范化树调用所有方法。评价按匿名叶 ID 对齐预测和参考标签。报告 ARI、成对 precision/recall、完全恢复、运行时间和状态。DP 另记录参考分组是否能通过切边实现，以及不可达、目标错配、同分等诊断。汇总按 split、场景和树类型分组，直接从结果表生成统计、配对 ΔARI 和 DP 诊断。 [运行命令](../README.md#当前运行命令)

这次复跑覆盖默认的 60 棵模拟树和 2 棵真实树，7 个方法在两批输入上分别写出 420 和 14 条成功记录。叶名编号改用固定种子打乱后，模拟数据中 B1 有 14 条、B3 有 5 条、M2 有 4 条的 ARI 变化。M1 的 ARI 和真实数据上所有方法的评分保持一致。真实数据输入为 [Actin 57 和 SERPINA 36](../data/real/)，两棵树均使用 `k=4`。

M1 在 Actin 57 上的 ARI 为 0.755277，在 SERPINA 36 上的 ARI 为 1，并完全恢复参考分组。下表保留上次真实数据复跑的原始 TSV。

```text
case_id	base_id	split	scenario	tree_kind	method	method_name	N	k_target	k_observed	status	ari	pair_precision	pair_recall	exact_recovery	n_singletons	overlap_O	truth_convex	truth_reachable	cost_pred	cost_truth	error_class	predict_s
actin57	actin57	development	real	real_inferred	M1	q-DP, min size 2 (main)	57	4	4	ok	0.755277	0.802532	0.827676	no	0	0.186489	no	no	6.1097	6.30433	unreachable	0.0110146
actin57	actin57	development	real	real_inferred	B1	longest edges	57	4	4	ok	-0.00350032	0.238579	0.859008	no	2	0.186489	no	NA	NA	NA	NA	0.000893666
actin57	actin57	development	real	real_inferred	B2	Ward on sqrt(d)	57	4	4	ok	0.755277	0.802532	0.827676	no	0	0.186489	no	NA	NA	NA	NA	0.00131221
actin57	actin57	development	real	real_inferred	B3	TreeCluster max	57	4	4	ok	0.687903	0.726636	0.81201	no	0	0.186489	no	NA	NA	NA	NA	0.0248242
actin57	actin57	development	real	real_inferred	B4	UPGMA	57	4	4	ok	0.433553	0.487055	0.785901	no	0	0.186489	no	NA	NA	NA	NA	0.00124879
actin57	actin57	development	real	real_inferred	M2	PD-DP, min size 2	57	4	4	ok	0.000595691	0.240219	0.801567	no	0	0.186489	no	no	3.74063	4.14843	unreachable	0.00849979
actin57	actin57	development	real	real_inferred	A1	q-DP, min size 1	57	4	4	ok	0.755277	0.802532	0.827676	no	0	0.186489	no	no	6.1097	6.30433	unreachable	0.0108184
serpina36	serpina36	development	real	real_inferred	M1	q-DP, min size 2 (main)	36	4	4	ok	1	1	1	yes	0	0	yes	yes	3.59593	3.59593	correct	0.00438392
serpina36	serpina36	development	real	real_inferred	B1	longest edges	36	4	4	ok	0.63184	0.612335	0.926667	no	1	0	yes	NA	NA	NA	NA	0.000473917
serpina36	serpina36	development	real	real_inferred	B2	Ward on sqrt(d)	36	4	4	ok	1	1	1	yes	0	0	yes	NA	NA	NA	NA	0.000673166
serpina36	serpina36	development	real	real_inferred	B3	TreeCluster max	36	4	4	ok	1	1	1	yes	0	0	yes	NA	NA	NA	NA	0.00363371
serpina36	serpina36	development	real	real_inferred	B4	UPGMA	36	4	4	ok	1	1	1	yes	0	0	yes	NA	NA	NA	NA	0.00057375
serpina36	serpina36	development	real	real_inferred	M2	PD-DP, min size 2	36	4	4	ok	1	1	1	yes	0	0	yes	yes	3.35738	3.35738	correct	0.00419996
serpina36	serpina36	development	real	real_inferred	A1	q-DP, min size 1	36	4	4	ok	1	1	1	yes	0	0	yes	yes	3.59593	3.59593	correct	0.00577325
```
