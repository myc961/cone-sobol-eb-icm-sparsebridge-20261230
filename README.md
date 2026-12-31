# Cone-Sobol-EB-ICM SparseBridge 可视化发布门户

**导航** [benchmarks_8x126](docs/01_benchmarks_8x126.md) · [paradigms_m1_m2_m3](docs/02_paradigms_m1_m2_m3.md) · [theory_and_simulation](docs/03_theory_and_simulation.md) · [ablation_and_rebuttal](docs/04_ablation_and_rebuttal.md) · [bio_interpretability](docs/05_bio_interpretability.md) · [screening_and_falsified](docs/06_screening_and_falsified.md) · [sources](docs/07_sources.md) · [columns](docs/08_columns.md) · [plots_and_repro](docs/09_plots_and_repro.md)

本 README 由 `scripts/build_visual_site.py` 生成，禁止手工改写数字。

![方法架构](figures/fig0_method_architecture.png)

![理论验证](figures/fig1_theory_verification.png)

![八基准 Pareto](figures/fig2_8benchmark_pareto.png)

![消融与反驳](figures/fig3_ablation_and_rebuttal.png)

![生物可解释性](figures/fig4_bio_interpretability.png)

## 三痛点到三破局故事卡片

> **痛点一：多批次稀疏数据的均值—分布干扰。** 破局路径是 M1 条件残差桥与后验均值约束，所有比较仍受原始划分和指标边界约束。

> **痛点二：非负性修复可能引入拮抗偏差。** 破局路径是 Prop4 非负锥投影与 KKT 记录，同时保留 ReLU、负条目和漂移作为反例。

> **痛点三：跨任务和跨种子稳定性难以从单点分数判断。** 破局路径是 M1/M2/M3 并列范式、六种子摘要和 Norman19 全基线表，显著性不替代外部复现。

## 核心表一：八基准真实 Cosine 表

| benchmark | species_system | arm | cosine_logfc | rmse | neg_entries |
| --- | --- | --- | --- | --- | --- |
| GSE90063_KO_12 | Mouse_BMDC_0h_KO | Arm0_GPerturb_Orig | 0.584658 | 0.13408 | 17.5 |
| GSE90063_KO_12 | Mouse_BMDC_0h_KO | Arm1_BaiZe_Orig | 0.152112 | 0.136753 | 377423 |
| GSE90063_KO_12 | Mouse_BMDC_0h_KO | Arm2_Sobol_EB_ICM | 0.690717 | 0.0989576 | 0 |
| GSE90063_KO_12 | Mouse_BMDC_0h_KO | M1_SparseBridge_Diff | 0.690717 | 0.0989576 | 0 |
| GSE90063_KO_12 | Mouse_BMDC_0h_KO | M2_SparseBridge_FactorGP | 0.690717 | 0.0989577 | 0 |
| GSE90063_KO_12 | Mouse_BMDC_0h_KO | M3_SparseBridge_ZICopula | 0.690717 | 0.0989577 | 0 |
| GSE90063_KO_12 | Mouse_BMDC_0h_KO | Arm5_NegCtrl_Unanchored | 0.584677 | 0.13408 | 0 |
| GSE211862_OE_12 | Mouse_OE_48h | Arm0_GPerturb_Orig | 0.520757 | 0.173267 | 1399.25 |
| GSE211862_OE_12 | Mouse_OE_48h | Arm1_BaiZe_Orig | 0.614069 | 0.125662 | 54540.4 |
| GSE211862_OE_12 | Mouse_OE_48h | Arm2_Sobol_EB_ICM | 0.603396 | 0.129817 | 0 |
| GSE211862_OE_12 | Mouse_OE_48h | M1_SparseBridge_Diff | 0.603396 | 0.129817 | 0 |
| GSE211862_OE_12 | Mouse_OE_48h | M2_SparseBridge_FactorGP | 0.603396 | 0.129817 | 0 |
| GSE211862_OE_12 | Mouse_OE_48h | M3_SparseBridge_ZICopula | 0.603396 | 0.129817 | 0 |
| GSE211862_OE_12 | Mouse_OE_48h | Arm5_NegCtrl_Unanchored | 0.541444 | 0.172497 | 0 |
| GSE211862_rep1_24h | Mouse_MEF_24h_OE | Arm0_GPerturb_Orig | 0.506681 | 缺失 | 62.8056 |
| GSE211862_rep1_24h | Mouse_MEF_24h_OE | Arm1_BaiZe_Orig | 0.470532 | 缺失 | 6266.28 |
| GSE211862_rep1_24h | Mouse_MEF_24h_OE | Arm2_Sobol_EB_ICM | 0.593984 | 缺失 | 0 |
| GSE211862_rep1_24h | Mouse_MEF_24h_OE | M1_SparseBridge_Diff | 0.593984 | 缺失 | 0 |
| GSE211862_rep1_24h | Mouse_MEF_24h_OE | M2_SparseBridge_FactorGP | 0.593984 | 缺失 | 0 |
| GSE211862_rep1_24h | Mouse_MEF_24h_OE | M3_SparseBridge_ZICopula | 0.593984 | 缺失 | 0 |
| GSE211862_rep1_24h | Mouse_MEF_24h_OE | Arm5_NegCtrl_Unanchored | 0.513565 | 缺失 | 0 |
| GSE211862_rep1_72h | Mouse_MEF_72h_OE | Arm0_GPerturb_Orig | 0.476025 | 缺失 | 325.75 |
| GSE211862_rep1_72h | Mouse_MEF_72h_OE | Arm1_BaiZe_Orig | 0.46313 | 缺失 | 25898.9 |
| GSE211862_rep1_72h | Mouse_MEF_72h_OE | Arm2_Sobol_EB_ICM | 0.531926 | 缺失 | 0 |

## 核心表二：E1 理论仿真真实 MSE 表

| n_ABC | rho_epi | n_trials | Sobol_EB_ICM_PD_mse | Sobol_EB_ICM_PD_cos | eb_wins_all4_mse_rate | kkt_pass_rate |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 0 | 20 | 0.00207392 | 0.946703 | 0.7 | 1 |
| 2 | 0.25 | 20 | 0.00265376 | 0.937558 | 0.35 | 1 |
| 2 | 0.5 | 20 | 0.00358197 | 0.909007 | 0.65 | 1 |
| 2 | 1 | 20 | 0.00753172 | 0.800378 | 1 | 1 |
| 4 | 0 | 20 | 0.001456 | 0.961152 | 1 | 1 |
| 4 | 0.25 | 20 | 0.00198233 | 0.951524 | 1 | 1 |
| 4 | 0.5 | 20 | 0.00324873 | 0.914766 | 0.95 | 1 |
| 4 | 1 | 20 | 0.00696763 | 0.822576 | 1 | 1 |
| 8 | 0 | 20 | 0.00126095 | 0.968428 | 1 | 1 |
| 8 | 0.25 | 20 | 0.00153121 | 0.960659 | 1 | 1 |
| 8 | 0.5 | 20 | 0.00320804 | 0.915792 | 0.9 | 1 |
| 8 | 1 | 20 | 0.00696323 | 0.805981 | 1 | 1 |
| 16 | 0 | 20 | 0.00101497 | 0.976083 | 1 | 1 |
| 16 | 0.25 | 20 | 0.0014122 | 0.96294 | 1 | 1 |
| 16 | 0.5 | 20 | 0.00319282 | 0.926728 | 0.9 | 1 |
| 16 | 1 | 20 | 0.00700696 | 0.80447 | 1 | 1 |
| 32 | 0 | 20 | 0.000864655 | 0.980865 | 1 | 1 |
| 32 | 0.25 | 20 | 0.00139149 | 0.963764 | 1 | 1 |
| 32 | 0.5 | 20 | 0.00306954 | 0.922232 | 0.95 | 1 |
| 32 | 1 | 20 | 0.00745201 | 0.802572 | 0.65 | 1 |
| 64 | 0 | 20 | 0.000867449 | 0.977792 | 1 | 1 |
| 64 | 0.25 | 20 | 0.00140776 | 0.96595 | 1 | 1 |
| 64 | 0.5 | 20 | 0.00309711 | 0.924333 | 1 | 1 |
| 64 | 1 | 20 | 0.00782169 | 0.782297 | 0.3 | 1 |
| 128 | 0 | 20 | 0.000733706 | 0.983257 | 1 | 1 |
| 128 | 0.25 | 20 | 0.00123195 | 0.970032 | 1 | 1 |
| 128 | 0.5 | 20 | 0.00314557 | 0.919528 | 1 | 1 |
| 128 | 1 | 20 | 0.00823997 | 0.793826 | 0.15 | 1 |

## 核心表三：Prop4 拮抗修复真实表

| dataset | arm | cosine_logfc | rmse | mmd_pca | neg_entries |
| --- | --- | --- | --- | --- | --- |
| GSE90063_12 | M1_Cone_Sobol_EB_ICM | 0.702021 | 0.097275 | 0.374185 | 0 |
| GSE90063_12 | StageC_Arm0 | 0.584658 | 0.13408 | 5.79481 | 17.5 |
| GSE90063_12 | StageC_Arm1 | 0.152112 | 0.136753 | 0.474798 | 377423 |
| GSE90063_12 | StageC_M1 | 0.690717 | 0.0989576 | 0.378197 | 0 |
| GSE90063_12 | StageC_Arm5 | 0.584677 | 0.13408 | 0.526272 | 0 |
| GSE90063_P2P4_9 | M1_Cone_Sobol_EB_ICM | 0.698269 | 0.0981203 | 0.379943 | 0 |
| GSE90063_P2P4_9 | StageC_Arm0 | 0.581092 | 0.135918 | 5.81262 | 23.3333 |
| GSE90063_P2P4_9 | StageC_Arm1 | 0.149951 | 0.137619 | 0.48375 | 369456 |
| GSE90063_P2P4_9 | StageC_M1 | 0.689641 | 0.0994583 | 0.383404 | 0 |
| GSE90063_P2P4_9 | StageC_Arm5 | 0.581117 | 0.135917 | 0.540918 | 0 |
| GSE211862_12 | M1_Cone_Sobol_EB_ICM | 0.62015 | 0.130914 | 0.642086 | 0 |
| GSE211862_12 | StageC_Arm0 | 0.520757 | 0.173267 | 6.88407 | 1399.25 |
| GSE211862_12 | StageC_Arm1 | 0.614069 | 0.125662 | 0.520764 | 54540.4 |
| GSE211862_12 | StageC_M1 | 0.603396 | 0.129817 | 0.626056 | 0 |
| GSE211862_12 | StageC_Arm5 | 0.541444 | 0.172497 | 0.863685 | 0 |
| ALL_24 | M1_Cone_Sobol_EB_ICM | 0.661085 | 0.114094 | 0.508136 | 0 |
| ALL_24 | StageC_Arm0 | 0.552708 | 0.153674 | 6.33944 | 708.375 |
| ALL_24 | StageC_Arm1 | 0.38309 | 0.131208 | 0.497781 | 215982 |
| ALL_24 | StageC_M1 | 0.647057 | 0.114387 | 0.502127 | 0 |
| ALL_24 | StageC_Arm5 | 0.56306 | 0.153288 | 0.694978 | 0 |

## 边界 p 值与中立披露

| task | n_groups | delta_Cos | wilcoxon_p |
| --- | --- | --- | --- |
| Reverse_Single | 45 | 0.00145239 | 0.208314 |
| Forward_Combo | 81 | -0.00115269 | 0.181943 |

- p 值由 `results/f6_norman19_cone_comparison.csv` 直接读取，Neutral/边界结果不被改写为胜利。
- 物种纠偏以 manuscript_v3_submission_ready.md 为来源，GSE211862 的 Mouse MEF 24h / 72h 保持分开。
- GSE90063 的 Mouse BMDC 0h、Norman19 任务和其他背景使用原表中的 `species_system`、`task`、`background`。

## 结果与图件入口
- [`e1_summary_by_regime.csv`](results/e1_summary_by_regime.csv)：由脚本读取，文件字节数=7024。
- [`e1_theorem_verification.json`](results/e1_theorem_verification.json)：由脚本读取，文件字节数=2182。
- [`e2a_ablation_summary_by_dataset.csv`](results/e2a_ablation_summary_by_dataset.csv)：由脚本读取，文件字节数=4858。
- [`e2a_wilcoxon_tests.json`](results/e2a_wilcoxon_tests.json)：由脚本读取，文件字节数=25064。
- [`e3_gene_case_studies.csv`](results/e3_gene_case_studies.csv)：由脚本读取，文件字节数=35333。
- [`e3_summary.json`](results/e3_summary.json)：由脚本读取，文件字节数=3499。
- [`f1_cone_rebuttal_summary.json`](results/f1_cone_rebuttal_summary.json)：由脚本读取，文件字节数=18915。
- [`f1_cone_vs_stageC_summary.csv`](results/f1_cone_vs_stageC_summary.csv)：由脚本读取，文件字节数=3051。
- [`f2_sensitivity_summary.csv`](results/f2_sensitivity_summary.csv)：由脚本读取，文件字节数=3863。
- [`f3_cross_seed_stability_6seeds.csv`](results/f3_cross_seed_stability_6seeds.csv)：由脚本读取，文件字节数=2341。
- [`f3_gse90063_nabc_stratification.csv`](results/f3_gse90063_nabc_stratification.csv)：由脚本读取，文件字节数=8754。
- [`f5_ascl1_antagonism_gene_repair.csv`](results/f5_ascl1_antagonism_gene_repair.csv)：由脚本读取，文件字节数=1079。
- [`f5_cone_4bg_comparison.csv`](results/f5_cone_4bg_comparison.csv)：由脚本读取，文件字节数=903。
- [`f6_norman19_cone_comparison.csv`](results/f6_norman19_cone_comparison.csv)：由脚本读取，文件字节数=439。
- [`integrity_audit_manifest_final.json`](results/integrity_audit_manifest_final.json)：由脚本读取，文件字节数=7618。
- [`master_8benchmarks_126dirs.csv`](results/master_8benchmarks_126dirs.csv)：由脚本读取，文件字节数=7846。
- [`norman19_stageD_stats_tests.json`](results/norman19_stageD_stats_tests.json)：由脚本读取，文件字节数=54839。
- [`norman19_stageD_summary_by_task.csv`](results/norman19_stageD_summary_by_task.csv)：由脚本读取，文件字节数=6292。
- [`stageC_full_stats_tests.json`](results/stageC_full_stats_tests.json)：由脚本读取，文件字节数=46053。
- [`stageC_full_summary_by_dataset.csv`](results/stageC_full_summary_by_dataset.csv)：由脚本读取，文件字节数=793。
- [`stageD2_4bg_summary.csv`](results/stageD2_4bg_summary.csv)：由脚本读取，文件字节数=6243。
- [`stageD2_stats_tests.json`](results/stageD2_stats_tests.json)：由脚本读取，文件字节数=9426。

## 六张中文图件
- [`01_8基准Cosine对比柱状图.png`](plots/01_8基准Cosine对比柱状图.png)
- [`02_E1合成仿真MSE对比图.png`](plots/02_E1合成仿真MSE对比图.png)
- [`03_E2a组件消融柱状图.png`](plots/03_E2a组件消融柱状图.png)
- [`04_Prop4非负锥拮抗修复对比图.png`](plots/04_Prop4非负锥拮抗修复对比图.png)
- [`05_跨6种子稳定性对比图.png`](plots/05_跨6种子稳定性对比图.png)
- [`06_Norman19全基线对比图.png`](plots/06_Norman19全基线对比图.png)

## 九个专题页
- [`01_benchmarks_8x126.md`](docs/01_benchmarks_8x126.md)
- [`02_paradigms_m1_m2_m3.md`](docs/02_paradigms_m1_m2_m3.md)
- [`03_theory_and_simulation.md`](docs/03_theory_and_simulation.md)
- [`04_ablation_and_rebuttal.md`](docs/04_ablation_and_rebuttal.md)
- [`05_bio_interpretability.md`](docs/05_bio_interpretability.md)
- [`06_screening_and_falsified.md`](docs/06_screening_and_falsified.md)
- [`07_sources.md`](docs/07_sources.md)
- [`08_columns.md`](docs/08_columns.md)
- [`09_plots_and_repro.md`](docs/09_plots_and_repro.md)

## 来源、复现与审计直链

- [Stage 7 manuscript v3](manuscript/manuscript_v3_submission_ready.md)
- [Stage 7 figure generator](stage7_generate_figures.py)
- [repro_code smoke test](repro_code/run_repro_smoke.py)
- [integrity manifest](results/integrity_audit_manifest_final.json)
- [build_visual_site.py](scripts/build_visual_site.py)
- [verify.py](verify.py)

## 审计字段与证伪边界

- `audit_denied_count`、`audit_denied_count_sum`、`blocked`、`failures`、`neg_entries`、`Cone_neg_max`、`max_mean_drift` 和 `projected_max_mean_drift` 均被保留为证伪信号。
- 页面数字只来自结果文件的列运算，缺失列会使构建失败，缺失值会显示为缺失。
- 不把 0 GPU、CPU 运行时间或一次通过校验写成生物学有效性或收敛证明。

## 运行命令

```powershell
python scripts/build_visual_site.py
python verify.py
```

## 安全排除

- 保留既有 manuscript、figures、repro_code、results、advisor_briefing。
- 排除 `.pt`、`.npz`、`.h5ad`、`__pycache__`、锁、日志、秘钥、缓存和超过 25MB 的文件。
- 本构建器不访问 Stage1–Stage7 原件目录、旧仓库，也不启动 GPU。

### 文件审计：`e1_summary_by_regime.csv`

- [原始文件直链](results/e1_summary_by_regime.csv)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`e1_theorem_verification.json`

- [原始文件直链](results/e1_theorem_verification.json)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`e2a_ablation_summary_by_dataset.csv`

- [原始文件直链](results/e2a_ablation_summary_by_dataset.csv)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`e2a_wilcoxon_tests.json`

- [原始文件直链](results/e2a_wilcoxon_tests.json)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`e3_gene_case_studies.csv`

- [原始文件直链](results/e3_gene_case_studies.csv)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`e3_summary.json`

- [原始文件直链](results/e3_summary.json)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`f1_cone_rebuttal_summary.json`

- [原始文件直链](results/f1_cone_rebuttal_summary.json)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`f1_cone_vs_stageC_summary.csv`

- [原始文件直链](results/f1_cone_vs_stageC_summary.csv)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`f2_sensitivity_summary.csv`

- [原始文件直链](results/f2_sensitivity_summary.csv)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`f3_cross_seed_stability_6seeds.csv`

- [原始文件直链](results/f3_cross_seed_stability_6seeds.csv)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`f3_gse90063_nabc_stratification.csv`

- [原始文件直链](results/f3_gse90063_nabc_stratification.csv)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`f5_ascl1_antagonism_gene_repair.csv`

- [原始文件直链](results/f5_ascl1_antagonism_gene_repair.csv)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`f5_cone_4bg_comparison.csv`

- [原始文件直链](results/f5_cone_4bg_comparison.csv)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`f6_norman19_cone_comparison.csv`

- [原始文件直链](results/f6_norman19_cone_comparison.csv)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`integrity_audit_manifest_final.json`

- [原始文件直链](results/integrity_audit_manifest_final.json)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`master_8benchmarks_126dirs.csv`

- [原始文件直链](results/master_8benchmarks_126dirs.csv)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`norman19_stageD_stats_tests.json`

- [原始文件直链](results/norman19_stageD_stats_tests.json)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`norman19_stageD_summary_by_task.csv`

- [原始文件直链](results/norman19_stageD_summary_by_task.csv)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`stageC_full_stats_tests.json`

- [原始文件直链](results/stageC_full_stats_tests.json)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`stageC_full_summary_by_dataset.csv`

- [原始文件直链](results/stageC_full_summary_by_dataset.csv)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`stageD2_4bg_summary.csv`

- [原始文件直链](results/stageD2_4bg_summary.csv)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。

### 文件审计：`stageD2_stats_tests.json`

- [原始文件直链](results/stageD2_stats_tests.json)
- 读取方式：CSV 列解析或 JSON 顶层键遍历。
- 数字状态：由本次构建运行时重新计算。
- 解释边界：仅覆盖该文件记录的划分和指标。
