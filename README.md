# Cone-Sobol-EB-ICM SparseBridge

Stage 7 release package for the manuscript, figures, and reproducibility code of the Cone-Sobol-EB-ICM SparseBridge project.

本仓库是 Cone-Sobol-EB-ICM SparseBridge 项目的 Stage 7 发布包，包含论文稿件、图件和可复现实验代码。

## Contents

- `manuscript/` contains the available Stage 7 manuscript drafts and audit notes.
- `figures/` contains the available figures in PDF, PNG, and SVG formats.
- `repro_code/` contains the reproducibility implementation and smoke-test report.
- `stage7_generate_figures.py` is the Stage 7 figure-generation script.
- `results/` records the status of the Stage 7 results package.
- `advisor_briefing/` records the status of the advisor briefing package.

## Contents 目录

- `manuscript/` 收录当前可用的 Stage 7 论文稿件与核验记录。
- `figures/` 收录当前可用的 PDF、PNG 和 SVG 图件。
- `repro_code/` 收录复现代码与 smoke-test 报告。
- `stage7_generate_figures.py` 是 Stage 7 图件生成脚本。
- `results/` 记录 Stage 7 结果包的实际状态。
- `advisor_briefing/` 记录导师简报包的实际状态。

## Reproducibility

The code package includes `repro_code/run_repro_smoke.py` and its recorded `smoke_report.json`. Run the smoke test from the repository root with Python 3.

复现实验入口是 `repro_code/run_repro_smoke.py`，对应的记录文件是 `repro_code/smoke_report.json`。请在仓库根目录使用 Python 3 运行 smoke test。

## Availability and omissions

The Stage 7 source directory contains manuscript and figures. The source `results/` directory is absent, so no results files were invented or copied from earlier stages. The source `advisor_briefing/` directory exists but contains no usable files, so no advisor briefing was included.

Stage 7 源目录中存在 manuscript 和 figures。源目录没有 `results/`，因此没有臆造结果，也没有从历史阶段复制结果。源目录中的 `advisor_briefing/` 为空，没有可用导师简报可供发布。

## Scope and provenance

This repository was assembled only from `Stage7_顶刊论文成稿与代码整理_20261230` into the sibling `github_repo_release/` directory. Stage 1–Stage 6 source directories and any previous GitHub repository were left unchanged.

本仓库仅从 `Stage7_顶刊论文成稿与代码整理_20261230` 组织到其下的 `github_repo_release/` 目录。Stage 1–Stage 6 源目录和旧 GitHub 仓库均未修改。

## Safety and exclusions

The repository excludes Python caches, model checkpoints, array and AnnData files, lock and log files, credentials, secret files, and local caches. Files larger than 25 MB were checked before publication and none were found in the package.

仓库排除了 Python 缓存、模型检查点、数组与 AnnData 文件、锁文件和日志文件、凭据与密钥文件以及本地缓存。发布前已检查单文件大小，未发现超过 25 MB 的文件。

## License and citation

No license was supplied with the Stage 7 source package. Please add the project license and citation metadata before a formal archival release.
