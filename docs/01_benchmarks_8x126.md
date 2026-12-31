# 8 基准与 126 个方向

**导航** [benchmarks_8x126](../docs/01_benchmarks_8x126.md) · [paradigms_m1_m2_m3](../docs/02_paradigms_m1_m2_m3.md) · [theory_and_simulation](../docs/03_theory_and_simulation.md) · [ablation_and_rebuttal](../docs/04_ablation_and_rebuttal.md) · [bio_interpretability](../docs/05_bio_interpretability.md) · [screening_and_falsified](../docs/06_screening_and_falsified.md) · [sources](../docs/07_sources.md) · [columns](../docs/08_columns.md) · [plots_and_repro](../docs/09_plots_and_repro.md)

![8 基准与 126 个方向](../plots/01_8基准Cosine对比柱状图.png)

## 数据表

| benchmark | species_system | n_dirs | n_seeds | arm | cosine_logfc | rmse | neg_entries |
| --- | --- | --- | --- | --- | --- | --- | --- |
| GSE90063_KO_12 | Mouse_BMDC_0h_KO | 12 | 6 | Arm0_GPerturb_Orig | 0.584658 | 0.13408 | 17.5 |
| GSE90063_KO_12 | Mouse_BMDC_0h_KO | 12 | 6 | Arm1_BaiZe_Orig | 0.152112 | 0.136753 | 377423 |
| GSE90063_KO_12 | Mouse_BMDC_0h_KO | 12 | 6 | Arm2_Sobol_EB_ICM | 0.690717 | 0.0989576 | 0 |
| GSE90063_KO_12 | Mouse_BMDC_0h_KO | 12 | 6 | M1_SparseBridge_Diff | 0.690717 | 0.0989576 | 0 |
| GSE90063_KO_12 | Mouse_BMDC_0h_KO | 12 | 6 | M2_SparseBridge_FactorGP | 0.690717 | 0.0989577 | 0 |
| GSE90063_KO_12 | Mouse_BMDC_0h_KO | 12 | 6 | M3_SparseBridge_ZICopula | 0.690717 | 0.0989577 | 0 |
| GSE90063_KO_12 | Mouse_BMDC_0h_KO | 12 | 6 | Arm5_NegCtrl_Unanchored | 0.584677 | 0.13408 | 0 |
| GSE211862_OE_12 | Mouse_OE_48h | 12 | 6 | Arm0_GPerturb_Orig | 0.520757 | 0.173267 | 1399.25 |
| GSE211862_OE_12 | Mouse_OE_48h | 12 | 6 | Arm1_BaiZe_Orig | 0.614069 | 0.125662 | 54540.4 |
| GSE211862_OE_12 | Mouse_OE_48h | 12 | 6 | Arm2_Sobol_EB_ICM | 0.603396 | 0.129817 | 0 |
| GSE211862_OE_12 | Mouse_OE_48h | 12 | 6 | M1_SparseBridge_Diff | 0.603396 | 0.129817 | 0 |
| GSE211862_OE_12 | Mouse_OE_48h | 12 | 6 | M2_SparseBridge_FactorGP | 0.603396 | 0.129817 | 0 |
| GSE211862_OE_12 | Mouse_OE_48h | 12 | 6 | M3_SparseBridge_ZICopula | 0.603396 | 0.129817 | 0 |
| GSE211862_OE_12 | Mouse_OE_48h | 12 | 6 | Arm5_NegCtrl_Unanchored | 0.541444 | 0.172497 | 0 |

## 计算说明

- 本页主表来自 results/ 的对应 CSV，实际来源由页面内代码映射和下方链接给出。
- 图中点、柱、误差线和标注由 `scripts/build_visual_site.py` 直接从 CSV 读取并聚合。
- 字段缺失时构建器会抛出列名错误，不会填零或估算。

## 物种与数据集纠偏

- 论文稿件将 GSE211862 明确标注为 Mouse MEF 24h 与 Mouse MEF 72h，页面保持该纠偏标签，不把时间点合并。
- GSE90063 的 Mouse BMDC 0h、Norman19 任务和其他背景按原始结果表的 `species_system`、`task`、`background` 展示。

## 边界、反例与阻塞

- 审计字段中的非零 `neg_entries`、漂移、阻塞、失败列表和不显著 p 值均保留，不能由单一 Cosine 推出普遍结论。
- p 值仅对应原文件中成对比较和当前划分，不能替代外部验证。
- 缺少列、空值、数据集结构不一致会在构建阶段显式报错或标记为缺失。

## 可复现入口

- [构建脚本](../scripts/build_visual_site.py) · [校验脚本](../verify.py) · [结果目录](../results/) · [论文稿件](../manuscript/manuscript_v3_submission_ready.md)

## 原始表链接

- [`e1_summary_by_regime.csv`](../results/e1_summary_by_regime.csv)
- [`e1_theorem_verification.json`](../results/e1_theorem_verification.json)
- [`e2a_ablation_summary_by_dataset.csv`](../results/e2a_ablation_summary_by_dataset.csv)
- [`e2a_wilcoxon_tests.json`](../results/e2a_wilcoxon_tests.json)
- [`e3_gene_case_studies.csv`](../results/e3_gene_case_studies.csv)
- [`e3_summary.json`](../results/e3_summary.json)
- [`f1_cone_rebuttal_summary.json`](../results/f1_cone_rebuttal_summary.json)
- [`f1_cone_vs_stageC_summary.csv`](../results/f1_cone_vs_stageC_summary.csv)
- [`f2_sensitivity_summary.csv`](../results/f2_sensitivity_summary.csv)
- [`f3_cross_seed_stability_6seeds.csv`](../results/f3_cross_seed_stability_6seeds.csv)
- [`f3_gse90063_nabc_stratification.csv`](../results/f3_gse90063_nabc_stratification.csv)
- [`f5_ascl1_antagonism_gene_repair.csv`](../results/f5_ascl1_antagonism_gene_repair.csv)
- [`f5_cone_4bg_comparison.csv`](../results/f5_cone_4bg_comparison.csv)
- [`f6_norman19_cone_comparison.csv`](../results/f6_norman19_cone_comparison.csv)
- [`integrity_audit_manifest_final.json`](../results/integrity_audit_manifest_final.json)
- [`master_8benchmarks_126dirs.csv`](../results/master_8benchmarks_126dirs.csv)
- [`norman19_stageD_stats_tests.json`](../results/norman19_stageD_stats_tests.json)
- [`norman19_stageD_summary_by_task.csv`](../results/norman19_stageD_summary_by_task.csv)
- [`stageC_full_stats_tests.json`](../results/stageC_full_stats_tests.json)
- [`stageC_full_summary_by_dataset.csv`](../results/stageC_full_summary_by_dataset.csv)
- [`stageD2_4bg_summary.csv`](../results/stageD2_4bg_summary.csv)
- [`stageD2_stats_tests.json`](../results/stageD2_stats_tests.json)

## 阅读边界

本页只报告可从审计文件复算的数字。结果不支持的生物学外推、跨物种泛化和无条件收敛结论均不写入。

## 证伪清单

- 若复算值与源文件偏差超过 1e-4，应停止发布并检查版本、编码和列映射。
- 若 PNG 元数据、相对链接或禁入文件校验失败，应停止发布。

## 逐项披露

- 本段由构建脚本补齐页面审计叙述，数字仍只来自 results/ 原文件。
- 该专题页保留中立结论、反例和缺失值，不进行手工造数。
