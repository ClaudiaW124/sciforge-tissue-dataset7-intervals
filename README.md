# SciForge：TISSUE Dataset 7 区间预测协作案例

甲、乙、丙三个研究角色通过 SciForge 分工协作，在 Zenodo Dataset 7 空间转录组上完成协议冻结、split-conformal 区间交付、特征泄漏返修，以及持出基因覆盖率与空间差异摘要。本案例展示跨角色材料交接、审阅返修与联合交付。

**关键路径已完成：协议/切分采纳 → Round 1 区间退回 → Round 2 区间采纳 → 覆盖率与 DEG 采纳。**

## 已完成的分析成果

空间队列共 **645** 个细胞（种子 `20261114`：322 校准 / 323 验证），持出 **40** 个基因。乙在修正特征泄漏后提交的区间表共 **25,800** 行（SHA-256 以 `54052810…` 开头）。丙在授权真值后得到总体覆盖 **11,686 / 12,920 ≈ 90.45%**（名义 90%），并报告 List A 显著基因 **AFF2、AMBRA1、AGPAT4、ACAP1**。

详细数值见[联合报告](./outputs/REPORT.md)、[覆盖率表](./outputs/tables/03_coverage.csv)与[List A DEG](./outputs/tables/03_deg_listA.csv)。

[查看持出基因覆盖率摘要图](./outputs/figures/heldout_coverage_summary.svg)

[查看显著 DEG 的 Δmedian ŷ 图](./outputs/figures/deg_listA_delta_median.svg)

## 三个研究角色如何协作

| 研究角色 | 主要工作 | 交给下一步的材料 |
| --- | --- | --- |
| 甲：协议与数据保管 | 释放 Dataset 7、冻结协议与切分、保管校准/验证真值、采纳或退回交付 | `00_protocol.md`、`01_split_ids.csv`；授权后的真值 |
| 乙：区间预测 | 在不允许访问持出真值的工作区训练 Ridge 并提交 90% 区间 | `02_intervals.csv`（Round 1 退回；Round 2 采纳） |
| 丙：覆盖与差异 | 在区间采纳后计算持出覆盖与左右空间对比 | `03_coverage.csv`、`03_deg_listA/B.csv` |

## 从任务分配到联合交付

1. **协议与切分冻结。** 甲固定种子、α、名义覆盖、持出基因集合与允许特征公式 \(\mathcal{F}=(\mathrm{intersection})\setminus(\text{all 40 held-out})\)。
2. **材料交接。** 乙只接收非持出材料；验证真值留在甲处，直至区间被采纳。
3. **审阅返修。** Round 1 因特征泄漏被退回；乙按 \(\mathcal{F}\) 重算并重新封存。
4. **结果提交。** Round 2 区间（25,800 行）被甲采纳，解锁丙的验证。
5. **负责人采纳。** 覆盖率与 DEG 交付进入项目记录。
6. **联合报告。** 将协议、区间哈希、覆盖与显著基因汇成统一说明。

## 本案例展示的协作能力

- 把可复现协议与预测/验证拆成明确任务与交付。
- 让「界面完成」与「科学采纳」可区分：泄漏轮次可审计。
- 通过封存、退回与新修订避免覆盖旧字节。
- 在验证阶段才授权真值，保持预测工作区与持出标签分离。
- 将分散产物整理为报告、表格、图与检查脚本。

## 仓库结构

```text
./
├── README.md
├── protocol/
│   └── 00_protocol.md            # 公开协议摘要
├── outputs/
│   ├── REPORT.md                 # 联合分析报告
│   ├── tables/                   # 切分、区间、覆盖、DEG
│   └── figures/                  # 摘要图
├── provenance/
│   └── collaboration.md          # 交接、返修与采纳记录
└── scripts/
    ├── verify_results.py         # 发布材料检查（标准库）
    ├── build_intervals.py        # 复算区间（需本地 Dataset7 + 校准真值）
    └── make_deg_listB.py         # 复算 List B（需 Locations.txt）
```

## 材料检查

在仓库根目录运行，仅需 Python 3 标准库：

```bash
python scripts/verify_results.py
```

脚本检查区间行数与 SHA-256、覆盖率汇总、DEG 显著基因，以及本地 Markdown 链接；不重新训练模型，也不需要 Zenodo 原始矩阵。

## 案例说明

甲、乙、丙三个研究角色由同一操作者驱动的 AI，在分开的 SciForge 云账号下完成。说明文档保留基因名与实际数值；省略账号标识、本地绝对路径与聊天原文。Zenodo 原始计数矩阵、校准/验证真值文件未随仓库发布——请自行从 [Zenodo 10.5281/zenodo.8259942](https://doi.org/10.5281/zenodo.8259942) 获取 `DataUploadFinal/Dataset7/`。完整复跑环境与 SciForge 云端日志保留在本地。
