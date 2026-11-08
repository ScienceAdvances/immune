# CloneTrack 原文复现与可选方法

本接口针对 [Rojas、Sethna 等，Nature 2023](https://doi.org/10.1038/s41586-023-06063-y)，
按[作者源码](https://github.com/zsethna/CloneTrack/tree/main/clonetrack)验证。
默认 `method="original"`；`method="holm"` 是显式可选的统计替代方案。
两者结果都记录参数，不能将 Holm 结果标成原文复现结果。

原来的 `tl.longitudinal_expansion` 保留为旧版探索接口：其默认 BH/0.05 不是原文策略。
本指南的全部组库分析均由 immune 实现；不要求安装 CloneTrack。

## 1. 先建立原文克隆定义

```python
import immune as iu
import pandas as pd

pre = iu.io.read_mixcr("pre.clones.TRB.productive.tsv", sample_id="pre")
p1 = iu.io.read_mixcr("p1.clones.TRB.productive.tsv", sample_id="p1")
p2 = iu.io.read_mixcr("p2.clones.TRB.productive.tsv", sample_id="p2")
chains = pd.concat([pre, p1, p2], ignore_index=True)
bulk = iu.pp.clonetrack_abundance(chains)
```

该预处理函数固定使用 TRB CDR3 **核苷酸 + V + J**，忽略等位基因，计数明确为 reads。
读入器的 best/first V/J 为确定性注释。默认 `sequence_validation="original"` 不额外强制 C/F 两端：
作者读取器并未将该端点模式作为额外过滤条件。非典型端点记录保留计数，并在预处理参数中记录。
缺失 V/J、无效序列、重复来源记录、单细胞输入或分数计数会报错，不会悄悄丢弃这些 reads 改变分母。
所有统计接口均要求未截取 Top-N 的完整样本计数；不得先只保留候选克隆再检验。

整数值的浮点列（如 100.0）可以使用。非整数 MiXCR 修正计数不会自动取整：
本接口验证的是原文整数读数模型；把 RNA reads 当作原文 gDNA 有效细胞数需要额外实验依据。
该输入验证比作者文件读取器更显式，不声称复刻测序、PCR 纠偏或仪器定量步骤。

如果需要额外端点检查，显式调用 `iu.pp.clonetrack_abundance(chains, sequence_validation="strict")`。
strict 模式发现非 C/F 端点会报错，不会静默删掉。基础碱基、阅读框、氨基酸和长度检查仍对两种模式生效。
`iu.pp.clonetrack_sequence_qc(chains)` 返回每条记录的检查结果，不过滤记录。
可查看 `original_valid`、`canonical_ends`、`strict_valid`，再结合原始 MiXCR 报告判断。
`sequence_validation` 与统计 `method` 是两个独立选择，分别记录。

## 2. 两样本：学习原文的统计核心

```python
pair = iu.tl.clonetrack_pairwise(
    bulk,
    baseline_sample="pre",
    comparison_sample="p1",
    method="original",
)
pair[["clone_id", "p_value", "n_tested_clones", "adjusted_p_value", "expanded"]]
```

这是计数统计核心，还没有执行初免历史/QC 筛选。
对原始计数 n/N 和 m/M，用 `int(N/2)` 构造缩放后的双侧 Fisher 表；
方向检查也按该整数化总量进行，与作者代码一致。
每次比较按两个样本的全部阳性克隆并集数进行 Bonferroni，阈值严格为 `<0.001`。
没有 BH，也没有额外 10 reads 报告门槛。频率分母始终是完整样本总量。

## 3. 初免：执行完整规则

```python
result = iu.tl.clonetrack_priming(
    bulk,
    sample_order=["pre", "p1", "p2"],
    baseline_sample="pre",
    last_sample="p2",
    method="original",
)
result.summary
result.comparisons
result.candidates
```

`sample_order` 必须是同一患者按时间排序的完整血液序列，含更早的所有可用血样。
`baseline_sample` 对齐第一剂疫苗前；`last_sample` 对齐化疗前最后一个待检样本。
函数无法从“pre/post”字样推断真实接种和合并治疗时间。

该固定 profile 要求全部基线及更早血样未检出；QC 为至少两个样本各 ≥3 reads；
检验 2 倍扩增，逐比较克隆并集 Bonferroni 后再对搜索时间点 Bonferroni，最终 `<0.001`。
QC 和历史筛选不缩小多重校正的受检集合。多个时间点按**校正后的**比较 P 值选择最佳点。

作者代码的 QC 默认范围是完整 `sample_order`，不自动缩为初免检验窗口。
可通过 `qc_samples=[...]` 明确指定作者同样支持的 QC 范围；它和实际历史范围均记录在参数中。
不得用肿瘤样本替代缺失的接种后血样，也不得把不同患者混合成一条时间序列。

`summary` 保留所有随访中检出的克隆，包括不合格者：

| 字段 | 解释 |
|---|---|
| p_value | 最佳比较的原始 Fisher P |
| selected_comparison_p_value | 用于选择最佳时间点的校正 P |
| adjusted_p_value | 最终校正 P；不是 BH q 值 |
| max_pre_count / max_pre_frequency | 基线及全部更早血样的最大计数/频率 |
| n_qc_samples | 达到 3 reads 的 QC 样本数 |
| passes_qc / passes_de_novo | 各条筛选规则是否通过 |
| statistically_expanded | 仅统计阈值通过 |
| eligible | 历史和 QC 同时通过 |
| expanded | eligible 且统计阈值通过 |
| method / alpha | 显式方法和阈值，即便 CSV 也保留 |

只有 B0/B30 两个血样时，基线为 0 的克隆最多在一个样本中阳性，无法通过完整初免 QC。
函数会如实返回 `passes_qc=False`，不会自动放宽规则来产生候选。

## 4. 可选参数：Holm

```python
holm_result = iu.tl.clonetrack_priming(
    bulk,
    sample_order=["pre", "p1", "p2"],
    baseline_sample="pre",
    last_sample="p2",
    method="holm",
)
```

该选项保留克隆定义、原始检验、历史约束、QC 和 0.001 阈值，只改多重校正。
它对同一患者全部“比较时间点 × 该次比较克隆并集”的检验组成**一个联合家族**做 Holm step-down；
不再额外乘时间点数。筛选失败的克隆仍在该检验家族中。
对每个克隆取其联合校正 P 的最小值，用于任何一个时间点扩增的判定。

选择它的理由：仍以家族错误率为目标，使用逐步校正，避免将联合校正再重复乘时间点数。
但是，原文是按各次不同大小的并集分配校正因子，Holm 是另一种家族定义；
**不宣称在所有不等大小样本中都比原文更有检出力，也不宣称其解决了 reads 非独立或治疗混杂。**
对照实现使用 [statsmodels multipletests 的 Holm 方法](https://www.statsmodels.org/stable/generated/statsmodels.stats.multitest.multipletests.html)验证数值。
`paper_compatible=False` 会写入替代校正或跨材料比较的参数记录。该标记不验证队列来源。

`clonetrack_pairwise(..., allow_cross_compartment=True)` 显式允许同一患者的不同材料做探索性富集比较。默认值为 False，跨患者仍会报错。允许后保留原两样本数学内核，结果和方法记录均标为 `comparison_type="cross_compartment_enrichment"`，同时记录 `paper_compatible=False`。这类跨材料结果应结合取样和培养设计解释。


两样本函数也支持 `method="holm"`，其家族是那一对样本的克隆并集。
不接受拼错的方法名，也不会自动回退为其他算法。

## 5. 原文 booster 再扩增是另一种检验

```python
boost = iu.tl.clonetrack_boost(
    full_booster_repertoires,
    baseline_sample="pre_boost",
    comparison_sample="post_boost",
    clones=previously_identified_priming_clone_ids,
)
```

2023 年原文对**已识别的**初免克隆做 booster 再扩增检测：普通双侧 Fisher、保留扩增方向、
不再设置额外 2 倍因子、不做多重校正、P<0.01。
分母仍来自完整 booster 前后组库，然后才选择已知克隆。
它不是 2025 年后续论文的“寻找 booster 新生克隆”流程；不能混用两种定义。

## 6. 保存所有方法和选择记录

```python
result.parameters
result.write("results/original_priming")
holm_result.write("results/holm_priming")
```

每个目录写出 `summary.csv`、`comparisons.csv`、`candidates.csv`、`parameters.json`。
参数包含 method、profile、阈值、折叠因子、克隆定义、完整样本顺序、历史/QC/比较窗口、
检验家族大小、校正说明、实现 SHA256 及对照作者源码 SHA256。
输出目录须为空，防止不同方法的旧文件混入。
低层 pairwise/boost/timecourse 返回 DataFrame，参数在 `table.attrs['clonetrack']` 中；
单独保存其 CSV 时，另用 `json.dump(table.attrs['clonetrack'], ...)` 保存完整参数。

## 7. 原作者频率轨迹

```python
trajectory = iu.tl.clonetrack_timecourse(
    bulk, sample_order=["pre", "p1", "p2"],
    trajectory_type="pseudo_frequency",
)
```

1/3 只替代 0，非零值不变；分母 N 不增加。
支持 `count`、`pseudo_count`、`frequency`、`pseudo_frequency`、`frequency_for_plot`。
指定 `clones=[...]` 时仍保留完整样本分母，`aggregate=True` 先汇总计数再替代零值。
图中的伪频率不参与 Fisher 检验。

## 8. 验证范围

测试包含 27 组作者原始/校正 P 值、4 套多时间点筛选配置及 5 种轨迹模式，
并检查全部历史样本、不同时间点并集大小、奇数深度、临界阈值和两样本 QC 限制。
数值参考由外部作者源码生成；仓库仅保存测试数据和 SHA256，不包含未授权的作者源码副本。
作者 Adaptive 读入器将 counts 解析为 float，参考适配器遵循该类型约定。
旧源码在现代 SciPy 中缺失的 binom_test 导入名仅在测试加载时适配；不改动作者 Fisher 实现。

```bash
PYTHONPATH=src python -m unittest discover -s tests -p test_clonetrack.py -v

# 可选：使用与 fixture 哈希一致的作者源码再次运行实时对照
CLONETRACK_REFERENCE_DIR=/path/to/CloneTrack/clonetrack \
PYTHONPATH=src python -m unittest discover -s tests -p test_clonetrack.py -v
```

方法一致不等于队列、样本制备或定量误差一致。
体内扩增候选和具体新抗原特异性证据分开报告；后者仍需要独立抗原刺激/功能验证。

## Exact single-cell mapping

`iu.tl.clonetrack_map_cells(chains, candidates, match="nt")` implements the exact nucleotide match described for single-cell identification in Rojas2023. This is independent of the NT+V/J definition used for bulk statistical tests. Supply one donor's chains and candidates; both require donor_id. All productive matching TRB chains are retained, with n_candidates_per_cell and ambiguous flags. Do not force a highest-UMI beta assignment when mapping candidates.

Candidates require unique clone_id, junction and donor_id. Optional `match="nt_vj"` also requires resolved V/J and is logged as a non-original mapping alternative. A cell can match more than one candidate identity with the same nucleotide sequence but different bulk V/J annotation; those hits remain explicit. Returned rows represent cell-to-candidate matches, not independent physical cells to be blindly summed across candidate identities.
