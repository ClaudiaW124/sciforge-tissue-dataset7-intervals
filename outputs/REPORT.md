# TISSUE Dataset 7：区间、覆盖率与空间差异联合结果

甲、乙、丙三个研究角色将协议冻结、split-conformal 区间与持出验证接续起来：在 Zenodo Dataset 7 的 **645** 个空间细胞上，以种子 **20261114** 划分 **322** 校准 / **323** 验证细胞，持出 **40** 个基因；乙提交经泄漏修正后的 **25,800** 行区间；丙得到总体覆盖 **11,686 / 12,920 ≈ 90.45%**，并报告四个 FDR 显著基因。过程见[协作与交付记录](../provenance/collaboration.md)。

本说明省略账号与本地路径；配套 CSV 与图保留原始数值。原始计数矩阵与真值文件请自 Zenodo 获取，未随本目录发布。

## 甲：协议、切分与真值保管

甲释放 Dataset 7 材料，冻结书面协议与切分表，并保管校准/验证真值。切分见[01_split_ids.csv](./tables/01_split_ids.csv)（645 行：`cell_id,split`）。持出基因名单见[held_out_genes.txt](./tables/held_out_genes.txt)（与覆盖率表基因列一致，字母序）。

允许特征集合约定为：

\[
\mathcal{F}
= (\text{spatial} \cap \text{scRNA})
  \setminus
  (\text{全部 40 个持出基因}).
\]

Ridge \(\alpha=1\)，名义 90% split-conformal 区间；校准分位数下标 \(k=\lceil 0.9\cdot(322+1)\rceil=291\)。完整条款见[协议摘要](../protocol/00_protocol.md)。

## 乙：区间预测与泄漏返修

乙在无持出真值的工作区中训练模型并提交 `02_intervals.csv`（列：`cell_id,gene,yhat,q,lo,hi`）。

| 轮次 | 结果 | 说明 |
| --- | --- | --- |
| Round 1 | **退回** | 特征集合未严格限制在 \(\mathcal{F}\)（「remaining genes」被读得过宽，存在持出基因泄漏为预测变量的风险） |
| Round 2 | **采纳** | 仅用 \(\mathcal{F}\)（约 8,302 特征）重算；**25,800** 行；SHA-256 `540528103694fd232600bda69e47aa84972780e87e039130aa7df38f6be1b3c7` |

采纳后的区间表见[02_intervals.csv](./tables/02_intervals.csv)。后续覆盖与 DEG 均基于该哈希对应的文件。

## 丙：持出覆盖与空间差异

丙在区间被采纳、真值授权后计算覆盖率与左右空间对比。

### 覆盖率

| 层级 | 对数 | 覆盖数 | 覆盖率 |
| --- | ---: | ---: | ---: |
| 总体（40 基因） | 12,920 | 11,686 | 90.45% |
| 基因最低（AP4M1） | 323 | 277 | 85.76% |
| 基因最高（ACVR2A） | 323 | 306 | 94.74% |

全部 40 个基因覆盖率 ≥ 80% 审查门槛。完整表见[03_coverage.csv](./tables/03_coverage.csv)。

![持出基因覆盖率摘要](./figures/heldout_coverage_summary.svg)

### List A 显著基因（40 基因族，BH FDR < 0.05）

验证细胞按中位 \(x\) 分为左 161 / 右 162；对 \(\hat{y}\) 做双侧 Wilcoxon，BH 校正。

| 基因 | Δmedian ŷ（右−左） | BH FDR | 覆盖率 | 覆盖数 / 323 |
| --- | ---: | ---: | ---: | ---: |
| AFF2 | −0.259 | 1.45×10⁻⁴ | 88.85% | 287 |
| AMBRA1 | +0.307 | 2.02×10⁻³ | 90.71% | 293 |
| AGPAT4 | +0.337 | 6.98×10⁻³ | 90.40% | 292 |
| ACAP1 | −0.521 | 8.35×10⁻³ | 91.64% | 296 |

![List A 显著基因的 Δmedian ŷ](./figures/deg_listA_delta_median.svg)

List B 在宽度过滤（\(2q > 2\times\mathrm{median}(2q)\)，约 8.60）后剩 35 基因，同一四个基因仍显著；见[03_deg_listB.csv](./tables/03_deg_listB.csv)与[摘要 JSON](./tables/03_deg_listB_summary.json)。

## 分析范围与说明

- 本仓库发布的是**已采纳**的 Round 2 区间及相关验证表；Round 1 泄漏版本不发布，以免混淆。
- `scripts/build_intervals.py` / `make_deg_listB.py` 用于在本地持有 Dataset7 与真值时复算；公开检查请用 `scripts/verify_results.py`。
- 原始分析与平台截图保留本地；角色与公开范围见[案例入口](../README.md#案例说明)。
