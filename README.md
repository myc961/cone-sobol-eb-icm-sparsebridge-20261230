# Cone-Sobol-EB-ICM SparseBridge 发布门户

本页面由 `scripts/build_visual_site.py` 从 `results/` 内真实审计文件生成。门户保留 `manuscript/`、`figures/`、`repro_code/`、`results/` 与 `advisor_briefing/` 原目录，新增中文专题页和可复核图件。

## 快速入口

- [01 01_项目概览.md](docs/01_项目概览.md)
- [02 02_数据与审计.md](docs/02_数据与审计.md)
- [03 03_理论验证.md](docs/03_理论验证.md)
- [04 04_消融与统计检验.md](docs/04_消融与统计检验.md)
- [05 05_基因案例.md](docs/05_基因案例.md)
- [06 06_跨种子稳定性.md](docs/06_跨种子稳定性.md)
- [07 07_敏感性与跨任务.md](docs/07_敏感性与跨任务.md)
- [08 08_边界与证伪.md](docs/08_边界与证伪.md)
- [09 09_复现与校验.md](docs/09_复现与校验.md)

- [图件 01_理论误差_vs余弦.png](plots/01_理论误差_vs余弦.png)
- [图件 02_消融余弦_vs_RMSE.png](plots/02_消融余弦_vs_RMSE.png)
- [图件 03_锥约束余弦_vs_MMD.png](plots/03_锥约束余弦_vs_MMD.png)
- [图件 04_敏感性RMSE_vs余弦.png](plots/04_敏感性RMSE_vs余弦.png)
- [图件 05_跨种子稳定性.png](plots/05_跨种子稳定性.png)
- [图件 06_Norman19任务对照.png](plots/06_Norman19任务对照.png)

## 数据清单（脚本读取）

共读取 **22** 份 CSV/JSON。文件大小和链接由脚本计算。

| 文件 | 类型 | 字节数 |
| --- | --- | ---: |
| [`e1_summary_by_regime.csv`](results/e1_summary_by_regime.csv) | CSV | 7024 |
| [`e1_theorem_verification.json`](results/e1_theorem_verification.json) | JSON | 2182 |
| [`e2a_ablation_summary_by_dataset.csv`](results/e2a_ablation_summary_by_dataset.csv) | CSV | 4858 |
| [`e2a_wilcoxon_tests.json`](results/e2a_wilcoxon_tests.json) | JSON | 25064 |
| [`e3_gene_case_studies.csv`](results/e3_gene_case_studies.csv) | CSV | 35333 |
| [`e3_summary.json`](results/e3_summary.json) | JSON | 3499 |
| [`f1_cone_rebuttal_summary.json`](results/f1_cone_rebuttal_summary.json) | JSON | 18915 |
| [`f1_cone_vs_stageC_summary.csv`](results/f1_cone_vs_stageC_summary.csv) | CSV | 3051 |
| [`f2_sensitivity_summary.csv`](results/f2_sensitivity_summary.csv) | CSV | 3863 |
| [`f3_cross_seed_stability_6seeds.csv`](results/f3_cross_seed_stability_6seeds.csv) | CSV | 2341 |
| [`f3_gse90063_nabc_stratification.csv`](results/f3_gse90063_nabc_stratification.csv) | CSV | 8754 |
| [`f5_ascl1_antagonism_gene_repair.csv`](results/f5_ascl1_antagonism_gene_repair.csv) | CSV | 1079 |
| [`f5_cone_4bg_comparison.csv`](results/f5_cone_4bg_comparison.csv) | CSV | 903 |
| [`f6_norman19_cone_comparison.csv`](results/f6_norman19_cone_comparison.csv) | CSV | 439 |
| [`integrity_audit_manifest_final.json`](results/integrity_audit_manifest_final.json) | JSON | 7618 |
| [`master_8benchmarks_126dirs.csv`](results/master_8benchmarks_126dirs.csv) | CSV | 7846 |
| [`norman19_stageD_stats_tests.json`](results/norman19_stageD_stats_tests.json) | JSON | 54839 |
| [`norman19_stageD_summary_by_task.csv`](results/norman19_stageD_summary_by_task.csv) | CSV | 6292 |
| [`stageC_full_stats_tests.json`](results/stageC_full_stats_tests.json) | JSON | 46053 |
| [`stageC_full_summary_by_dataset.csv`](results/stageC_full_summary_by_dataset.csv) | CSV | 793 |
| [`stageD2_4bg_summary.csv`](results/stageD2_4bg_summary.csv) | CSV | 6243 |
| [`stageD2_stats_tests.json`](results/stageD2_stats_tests.json) | JSON | 9426 |

## 结果边界与中立披露

- 数字、样本量、统计检验状态和失败记录均来自 `results/` 原文件，页面不手工补数，不把缺失字段解释为零。
- 本门户展示审计结果的可追溯性和可复算入口。跨数据集、跨任务的泛化仍受真实数据范围、划分和评价口径约束。
- 中立项包括消融退步、跨种子波动、敏感性变化、统计不显著或文件中标记的失败。页面保留这些项，不将单一指标写成普遍结论。
- 证伪项包括 `audit_denied_count`、`blocked`、`failures`、负值条目与均值漂移等审计字段。若原文件报告异常，专题页会原样披露。

## 复现与校验

```powershell
python scripts/build_visual_site.py
python verify.py
```

`verify.py` 会检查 22 份结果文件、9 个专题页、6 张 PNG、相对链接、PNG 300 DPI 元数据、禁入扩展名和 25 MB 单文件上限。

## 既有材料与安全排除

`manuscript/`、`figures/`、`repro_code/`、`results/`、`advisor_briefing/` 均保留原样。仓库继续排除 `.pt`、`.npz`、`.h5ad`、`__pycache__`、锁文件、日志、密钥、缓存和大于 25 MB 的文件。Stage 1–Stage 6 源目录、Stage 7 原件目录和旧仓库不在本工作树内写入。
