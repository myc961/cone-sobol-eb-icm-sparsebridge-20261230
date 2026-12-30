# Stage 7 论文数值逐数核对与 18 份 SHA-256 产物溯源审计单（v1）

- **审计基准清单**：`Stage6_Rebuttal与顶刊图表审计_20261230\eval\integrity_audit_manifest_final.json`（`status: FINAL_VERIFIED_ALL_CLEAN`，`timestamp: 2026-12-30T07:06:22+08:00`）
- **总记录量核对**：`4,752` 官方评分行（Stages C–F6）+ `560` 可控合成理论仿真 + `39` 向零泄漏生物/特征归因审计 = **`5,351` 条实测记录**；`audit_denied_count_sum == 0`；全部投影臂 `neg_entries == 0`；KKT 均值漂移 `< 4e-7`（E2a 最大 `3.916e-7`，E1 `float64` 最大 `5.773e-15`）。

---

## 一、18 份已审计产物 SHA-256 逐一核对表

| # | 产物文件（相对 `纯原版LA_v2_主线v13_顶刊冲刺\`） | 字节数 | SHA-256（前 16 位） | 文稿引用位置 |
|---|---|---:|---|---|
| 1 | `Stage1_15方向可行性初筛_20261229\eval\feasibility_15dirs_ranking_by_dataset.csv` | 8,569 | `2bd1288449e0e6f1` | Sec 1, Sec 4.5 (B1/B3 单阶段坍塌与 PopPert/scDFM 诊断) |
| 2 | `Stage2_多范式决赛_8折3籽_20261229\v2_clean\eval\stageB_v2_summary_by_dataset.csv` | 3,445 | `2ce3684509d4cd03` | 8折3籽多范式初筛核对 |
| 3 | `Stage3_全24方向6籽跨范式主表_20261229\v3_real_144\eval_official_ctx\eval\stageC_full_1152_groups.csv` | 502,079 | `f94b09f843e6564f` | Table 1, Table 2 (GSE90063 & GSE211862 M1/M2/M3 全指标) |
| 4 | `Stage4_Norman19第三方外部验证_20261230\v2_official_real\eval\norman19_stageD_882_groups.csv` | 224,646 | `7f99ea91d2038a04` | Table 1, Table 2 (Norman19 Rev/Fwd vs 6 冻结 PerturBench/LA 基线) |
| 5 | `Stage4B_六背景84向泛化验证_20261230\eval\stageD2_60dir3seed_1260_groups.csv` | 280,154 | `a47dc2192f7884f3` | Table 1 (4 扩展背景 Stage D2 60向×3籽基线与 M1/M2/M3) |
| 6 | `Stage5_理论仿真与生物可解释性_20261230\v2_complete\eval\e1_theorem_verification.json` | 2,182 | `4b236c4e7f322586` | Abstract, Sec 4.1, Fig 1 (560 trials, R²=0.9982–0.9999, MSE=0.00337, KKT 100%) |
| 7 | `Stage5_理论仿真与生物可解释性_20261230\v2_complete\eval\e2a_ablation_1008_groups.csv` | 431,812 | `79fa49781c4aba73` | Table 3, Fig 3a (E2a 1,008 行消融与 ReLU 截断 −0.0765 / 81万倍漂移) |
| 8 | `Stage5_理论仿真与生物可解释性_20261230\v2_complete\eval\e3_summary.json` | 3,499 | `b8eaf6c3967895cd` | Table 4, Fig 4 (39 向零泄漏 DEG AUROC 0.8601/0.7529/0.6552 & 符号一致率) |
| 9 | `Stage6_Rebuttal与顶刊图表审计_20261230\eval\f1_cone_rebuttal_144_groups.csv` | 65,840 | `20e34c865a93953c` | Table 1, Fig 3b (F1 Prop.4 Cone: GSE90063 0.7020, GSE211862 0.6202, ALL_24 0.6611) |
| 10 | `Stage6_Rebuttal与顶刊图表审计_20261230\eval\f2_sensitivity_and_runtime.csv` | 25,550 | `0a685651812fa599` | Table 2, Table 4, Fig 3c (0-GPU M2 0.11–0.36s, M3 0.27–0.55s, M1 0.08–0.29s) |
| 11 | `Stage6_Rebuttal与顶刊图表审计_20261230\eval\f3_cross_seed_stability_6seeds.csv` | 2,341 | `1c521201dd4554da` | Table 4 (6籽 std 0.00024 vs GPerturb 0.0244 [100×] / BaiZe 0.0114 [47×]) |
| 12 | `Stage6_Rebuttal与顶刊图表审计_20261230\eval\f5_cone_4bg_180_groups.csv` | 38,170 | `496d453537e3fffc` | Table 1 (F5 4 扩展背景 Cone 与 tnnt2 误差 −51.3% 修复) |
| 13 | `Stage6_Rebuttal与顶刊图表审计_20261230\eval\f6_norman19_cone_126_groups.csv` | 19,617 | `e22763f0fa929c3d` | Table 1 (F6 Norman19 Rev 0.8220 p=0.208, Fwd 0.8598 p=0.182) |
| 14 | `Stage6_Rebuttal与顶刊图表审计_20261230\eval\master_8benchmarks_126dirs.csv` | 7,846 | `0b21449f4884a20a` | Table 1, Fig 2a (8 基准 126 向总表) |
| 15 | `Stage6_Rebuttal与顶刊图表审计_20261230\figures\fig1_theory_verification.png` | 288,320 | `ce8f824238fc5081` | Fig 1 (300 DPI, PDF/PNG 同步) |
| 16 | `Stage6_Rebuttal与顶刊图表审计_20261230\figures\fig2_8benchmark_pareto.png` | 265,587 | `04220005c39f59bc` | Fig 2 (300 DPI, PDF/PNG 同步) |
| 17 | `Stage6_Rebuttal与顶刊图表审计_20261230\figures\fig3_ablation_and_rebuttal.png` | 334,637 | `eeb5607c82f92dc4` | Fig 3 (300 DPI, PDF/PNG 同步) |
| 18 | `Stage6_Rebuttal与顶刊图表审计_20261230\figures\fig4_bio_interpretability.png` | 279,723 | `d828c91b98c58cf9` | Fig 4 (300 DPI, PDF/PNG 同步) |

---

## 二、关键数值与负结果/边界项逐项核查确认

1. **中性/负结果完整披露（零隐瞒）**：
   - `BMDC_LPS_3h`：`Cone-Prop4 M1` Cosine `0.426552`（文中 `0.4266`）vs `Stage D2 M1` `0.437557`（`0.4376`），$\Delta = -0.0110$，Wilcoxon $p = 0.5046$（`p=0.505`），已如实写入 Table 1、正文与 Limitations。
   - `Norman19 Forward`：`Cone-Prop4 M1` Cosine `0.859816`（`0.8598`）vs `Stage D1 M1` `0.860969`（`0.8610`），$\Delta = -0.00115$，Wilcoxon $p = 0.1819$（`p=0.182`），已如实写入 Table 1、正文与 Limitations。
   - `GSE90063_K562_13d`：`Cone-Prop4 M1` Cosine `0.134116`（`0.1341`，$p = 0.0042$ vs M1 `0.1192`），已如实标注为低信噪比绝对上限区。
   - `GSE211862_12` E2a `Abl_ReLU_Clip_NoKKT`：Cosine `0.6416` 表面略高但伴随严重均值漂移 `0.3064` 且 RMSE（`0.1311 → 0.1347`）与 MMD（`0.6313 → 0.6699`）双恶化，已在 Table 3 脚注与正文完整说明。
   - `GSE211862_12` `BaiZe Orig`：PC100 MMD `0.5208` 略低于 `Cone-Prop4 M1` `0.6421`，但伴随每折 `54,540.4` 个非法负值（而我方 `neg = 0` 且 Cosine `0.6202 > 0.6141`），已在 Table 1/2 完整列示。
   - `Ascl1` 基因级修复（`f5_summary.json`）：`tnnt2` 绝对误差由 `2.6517` 降至 `1.2923`（`-51.3%`），同时诚实记录 `tnnt3` 绝对误差由 `0.0389` 升至 `0.2458`。

2. **元数据细节纠偏提示（供后续代码/绘图同步注意）**：
   - `master_8benchmarks_126dirs.csv` 与 `f4_generate_pub_figures_v2.py`（Fig 2a 横轴标签）中将 `GSE211862_rep1_24h` 和 `GSE211862_rep1_72h` 误标为 `Human_OE_24h` / `Human_OE_72h`；根据项目交接文档第 3 节与小写小鼠基因符号（`tnnt2`, `hes6`, `des`），`GSE211862`（24h/48h/72h）均为 **Mouse MEF** 四因子过表达（人源为 `GSE90063_K562_13d` 与 `Norman19`）。**正文与表格已全部按真实物种精准修正为 `Mouse MEF 24h / 72h`**；建议定稿前顺手将 `fig2_8benchmark_pareto` 横轴两处文字由 `Human OE 24h/72h` 微调为 `Mouse MEF 24h/72h`（本岗未擅动 Stage 6 任何脚本或图件）。
