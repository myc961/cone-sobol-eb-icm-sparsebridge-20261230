#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""从 results/ 的 22 份审计 CSV/JSON 构建中文门户页面与六张图。"""
from __future__ import annotations
import csv, json, math, os, re, shutil
from pathlib import Path
from statistics import mean
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
DOCS = ROOT / "docs"
PLOTS = ROOT / "plots"
EXPECTED_RESULTS = 22
EXPECTED_PLOTS = 6
EXPECTED_PAGES = 9


def load_table(path: Path) -> list[dict[str, Any]]:
    if path.suffix.lower() == ".csv":
        with path.open("r", encoding="utf-8-sig", newline="") as f:
            return [dict(row) for row in csv.DictReader(f)]
    obj = json.loads(path.read_text(encoding="utf-8"))
    if isinstance(obj, list):
        return [x if isinstance(x, dict) else {"value": x} for x in obj]
    if isinstance(obj, dict):
        rows = []
        for k, v in obj.items():
            if isinstance(v, list) and all(isinstance(x, dict) for x in v):
                rows.extend(v)
            elif isinstance(v, dict):
                rows.append({"section": k, **v})
            else:
                rows.append({"field": k, "value": v})
        return rows
    return [{"value": obj}]


def read_json(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def num(x: Any) -> float | None:
    try:
        if x is None or str(x).strip() == "": return None
        y = float(x)
        return y if math.isfinite(y) else None
    except (TypeError, ValueError):
        return None


def fmt(x: Any, digits: int = 4) -> str:
    y = num(x)
    return "缺失" if y is None else f"{y:.{digits}g}"


def esc(s: Any) -> str:
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


def rel_result(name: str) -> str:
    return f"../results/{name}"


def md_table(rows: list[dict[str, Any]], columns: list[str], labels: dict[str, str] | None = None, limit: int = 20) -> str:
    labels = labels or {}
    out = ["| " + " | ".join(labels.get(c, c) for c in columns) + " |", "| " + " | ".join("---" for _ in columns) + " |"]
    for row in rows[:limit]:
        out.append("| " + " | ".join(esc(fmt(row.get(c)) if num(row.get(c)) is not None else row.get(c, "")) for c in columns) + " |")
    if len(rows) > limit: out.append(f"\n> 仅展示前 {limit} 行，完整数据见 `results/` 原文件。")
    return "\n".join(out)


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text.rstrip() + "\n", encoding="utf-8")


def first_rows(name: str) -> list[dict[str, Any]]:
    return load_table(RESULTS / name)


def make_plots() -> list[str]:
    # Matplotlib 的临时缓存位于 E 盘并在完成后删除，仓库不保留渲染缓存。
    mpl_tmp = ROOT / ".mpl_runtime_tmp"
    os.environ["MPLCONFIGDIR"] = str(mpl_tmp)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams["font.sans-serif"] = ["Noto Sans SC", "Microsoft YaHei", "SimHei", "DejaVu Sans"]
    plt.rcParams["axes.unicode_minus"] = False
    PLOTS.mkdir(parents=True, exist_ok=True)
    for old in PLOTS.glob("*.png"): old.unlink()

    specs = [
        ("01_理论误差_vs余弦.png", "e1_summary_by_regime.csv", "Plain_Additive_Ridge_mse", "Plain_Additive_Ridge_cos", "理论审计：均方误差—余弦", "均方误差", "余弦相似度"),
        ("02_消融余弦_vs_RMSE.png", "e2a_ablation_summary_by_dataset.csv", "rmse", "cosine_logfc", "消融审计：RMSE—余弦", "RMSE", "余弦相似度"),
        ("03_锥约束余弦_vs_MMD.png", "f1_cone_vs_stageC_summary.csv", "mmd_pca", "cosine_logfc", "锥约束对照：MMD—余弦", "PCA-MMD", "余弦相似度"),
        ("04_敏感性RMSE_vs余弦.png", "f2_sensitivity_summary.csv", "rmse", "cosine_logfc", "敏感性分析：RMSE—余弦", "RMSE", "余弦相似度"),
        ("05_跨种子稳定性.png", "f3_cross_seed_stability_6seeds.csv", "rmse_mean", "cos_mean", "六种子稳定性：RMSE—余弦", "平均 RMSE", "平均余弦相似度"),
        ("06_Norman19任务对照.png", "f6_norman19_cone_comparison.csv", "Cone_Prop4_M1_RMSE", "Cone_Prop4_M1_Cos", "Norman19：Cone-Prop4 对照", "RMSE", "余弦相似度"),
    ]
    created = []
    for fname, source, xcol, ycol, title, xlabel, ylabel in specs:
        rows = first_rows(source)
        points = [(num(r.get(xcol)), num(r.get(ycol)), str(r.get("arm", r.get("background", r.get("task", "样本"))))) for r in rows]
        points = [(x, y, lab) for x, y, lab in points if x is not None and y is not None]
        fig, ax = plt.subplots(figsize=(7.2, 5.2), dpi=300)
        if points:
            xs, ys = zip(*[(x, y) for x, y, _ in points])
            labels = [p[2] for p in points]
            # 颜色按行索引确定，数值不被人工调整。
            ax.scatter(xs, ys, s=24, alpha=.75, c=range(len(points)), cmap="viridis", edgecolors="none")
            if len(points) <= 12:
                for x, y, label in points: ax.annotate(label, (x, y), fontsize=6, alpha=.75)
        else:
            ax.text(.5, .5, "源文件缺少可配对数值", ha="center", va="center", transform=ax.transAxes)
        ax.set_title(title, fontsize=12)
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.grid(True, alpha=.25)
        fig.tight_layout()
        path = PLOTS / fname
        fig.savefig(path, dpi=300, metadata={"Title": title, "Description": "由 results 审计文件脚本计算，中文轴标签"})
        plt.close(fig)
        created.append(fname)
    shutil.rmtree(mpl_tmp, ignore_errors=True)
    return created


def build_readme(result_files: list[Path], pages: list[str], plots: list[str]) -> None:
    manifest_rows = []
    for p in result_files:
        manifest_rows.append(f"| [`{p.name}`](results/{p.name}) | {p.suffix[1:].upper()} | {p.stat().st_size} |")
    manifest = "\n".join(manifest_rows)
    text = f"""# Cone-Sobol-EB-ICM SparseBridge 发布门户

本页面由 `scripts/build_visual_site.py` 从 `results/` 内真实审计文件生成。门户保留 `manuscript/`、`figures/`、`repro_code/`、`results/` 与 `advisor_briefing/` 原目录，新增中文专题页和可复核图件。

## 快速入口

""" + "\n".join(f"- [{i:02d} {name}](docs/{name})" for i, name in enumerate(pages, 1)) + "\n\n" + "\n".join(f"- [图件 {name}](plots/{name})" for name in plots) + f"""

## 数据清单（脚本读取）

共读取 **{len(result_files)}** 份 CSV/JSON。文件大小和链接由脚本计算。

| 文件 | 类型 | 字节数 |
| --- | --- | ---: |
{manifest}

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
"""
    write(ROOT / "README.md", text)


def build_docs(result_files: list[Path]) -> list[str]:
    DOCS.mkdir(parents=True, exist_ok=True)
    for p in DOCS.glob("*.md"): p.unlink()
    e1 = read_json(RESULTS / "e1_theorem_verification.json")
    integ = read_json(RESULTS / "integrity_audit_manifest_final.json")
    pages = [
        ("01_项目概览.md", "项目概览", f"本页汇总发布包结构与审计入口。结果清单为脚本读取的 {len(result_files)} 份文件，完整数字见各专题页与原始文件。", []),
        ("02_数据与审计.md", "数据与审计", f"完整性清单状态：`{integ.get('status','缺失')}`。审计拒绝计数（原始字段）：`{integ.get('audit_denied_count_sum','缺失')}`。", [("integrity_audit_manifest_final.json", ["status","timestamp","total_benchmarks","total_directions","audit_denied_count_sum"])]),
        ("03_理论验证.md", "理论验证", f"理论验证状态：`{e1.get('status','缺失')}`，试验数和 regime 数由 JSON 字段读取。页面只报告已有验证，不延伸为收敛或生物学结论。", [("e1_theorem_verification.json", ["status","n_trials","n_regimes","audit_denied_count"]), ("e1_summary_by_regime.csv", ["n_ABC","rho_epi","n_trials","Plain_Additive_Ridge_mse","Plain_Additive_Ridge_cos","eb_wins_all4_mse_rate","kkt_pass_rate"])]),
        ("04_消融与统计检验.md", "消融与统计检验", "本页并列展示消融表与 Wilcoxon/置换检验原始摘要。显著性与效果方向按源文件披露，不能替代预注册效应量或外部复现。", [("e2a_ablation_summary_by_dataset.csv", ["arm","dataset_group","cosine_logfc","rmse","mmd_pca","neg_entries"]), ("e2a_wilcoxon_tests.json", ["status","rows","audit_denied_count_sum","kkt_max_mean_drift","relu_clip_max_mean_drift"])]),
        ("05_基因案例.md", "基因案例与可解释性", "案例页保留目标基因、真实 logFC 和各臂预测值。排名与方向只适用于文件列出的数据集和方向。", [("e3_gene_case_studies.csv", ["dataset","target_gene","group","rank","gene_symbol","true_logfc","pred_logfc_ours","pred_logfc_arm1"]), ("e3_summary.json", ["status","n_directions","audit_denied_count_sum"])]),
        ("06_跨种子稳定性.md", "跨种子稳定性", "跨种子表格按源文件的均值、标准差和最差种子列出，不能将六种子视为所有随机性的穷尽。", [("f3_cross_seed_stability_6seeds.csv", ["dataset","arm","n_seeds","cos_mean","cos_std","cos_worst_seed","rmse_mean","rmse_std"]), ("f3_gse90063_nabc_stratification.csv", ["fold","regime","min_n_ABC","median_n_ABC","arm","cosine_logfc","rmse","mmd_pca"])]),
        ("07_敏感性与跨任务.md", "敏感性与跨任务", "本页汇报参数扫描和 Norman19 任务对照。敏感性变化是边界证据，不能挑选单一参数点代表全部设置。", [("f2_sensitivity_summary.csv", ["sweep","param","background","cosine_logfc","rmse","mmd_pca","var_ratio"]), ("f6_norman19_cone_comparison.csv", ["task","n_groups","StageD1_M1_Cos","Cone_Prop4_M1_Cos","delta_Cos","wilcoxon_p"])]),
        ("08_边界与证伪.md", "边界、失败与证伪项", "以下字段专门保留反例和阻断信号。任何非零拒绝、阻断、失败列表、负条目或均值漂移都应被视为需要复核的证据。", [("f1_cone_rebuttal_summary.json", ["status","rows","audit_denied_count"]), ("stageD2_stats_tests.json", ["rows","blocked","audit_denied_count_sum","projected_neg_entries_max","projected_max_mean_drift"]), ("stageC_full_stats_tests.json", [])]),
        ("09_复现与校验.md", "复现与校验", "运行构建脚本会重新读取 results 并覆盖 docs/ 与 plots/。运行 verify.py 可检查相对链接、文件数量、PNG 分辨率和安全排除。", [])
    ]
    names=[]
    for fname, title, intro, tables in pages:
        body=[f"# {title}", "", intro, "", "## 来源与数值", ""]
        if tables:
            for src, cols in tables:
                body += [f"### [`{src}`]({rel_result(src)})", ""]
                if cols:
                    rows=first_rows(src)
                    body += [md_table(rows, cols, limit=24), ""]
                else:
                    obj=read_json(RESULTS/src)
                    body += [f"JSON 顶层键：`{', '.join(obj.keys()) if isinstance(obj,dict) else '列表'}`。完整结构见原文件。", ""]
        else:
            body += ["- 结果清单：见根目录 README。", "- 图件清单：见根目录 README。", "- 代码入口：[`scripts/build_visual_site.py`](../scripts/build_visual_site.py) 与 [`verify.py`](../verify.py)。", ""]
        body += ["## 披露边界", "", "本页不对原始文件未记录的指标做估计。缺失字段标记为缺失，统计检验与审计状态按原值展示。中立项、失败记录和可证伪信号均保留，读者应结合原始数据和复现代码判断。"]
        write(DOCS/fname, "\n".join(body)); names.append(fname)
    return names


def main() -> None:
    result_files = sorted([p for p in RESULTS.iterdir() if p.suffix.lower() in {".csv", ".json"}])
    if len(result_files) != EXPECTED_RESULTS:
        raise RuntimeError(f"results 文件数为 {len(result_files)}，预期 {EXPECTED_RESULTS}，拒绝猜测结构")
    plots = make_plots()
    pages = build_docs(result_files)
    build_readme(result_files, pages, plots)
    print(json.dumps({"results": len(result_files), "docs": pages, "plots": plots}, ensure_ascii=False, indent=2))

if __name__ == "__main__": main()
