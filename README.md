# Cone-Sobol-EB-ICM SparseBridge

Stage 7 release package for the Cone-Sobol-EB-ICM SparseBridge manuscript, figures, reproducibility code, audited results, and advisor briefing materials.

本仓库是 Cone-Sobol-EB-ICM SparseBridge 项目的 Stage 7 发布包，包含论文稿件、图件、复现代码、审计结果和导师简报材料。

## Contents

- `manuscript/` contains the available Stage 7 manuscript drafts and audit notes.
- `figures/` contains the available figures in PDF, PNG, and SVG formats.
- `repro_code/` contains the reproducibility implementation and smoke-test report.
- `results/` contains the specified 22 CSV and JSON result files from Stages 3–6.
- `advisor_briefing/` contains the final DOCX briefing and PPTX presentation. Temporary rendering directories are excluded.
- `stage7_generate_figures.py` is the Stage 7 figure-generation script.

## Contents 目录

- `manuscript/` 收录当前可用的 Stage 7 论文稿件与核验记录。
- `figures/` 收录当前可用的 PDF、PNG 和 SVG 图件。
- `repro_code/` 收录复现代码与 smoke-test 报告。
- `results/` 收录指定的 22 份 Stage 3–6 CSV 和 JSON 结果文件。
- `advisor_briefing/` 收录最终 DOCX 汇报和 PPTX 路演文件，临时渲染目录未纳入。
- `stage7_generate_figures.py` 是 Stage 7 图件生成脚本。

## Reproducibility

The code package includes `repro_code/run_repro_smoke.py` and its recorded `smoke_report.json`. Run the smoke test from the repository root with Python 3.

复现实验入口是 `repro_code/run_repro_smoke.py`，对应的记录文件是 `repro_code/smoke_report.json`。请在仓库根目录使用 Python 3 运行 smoke test。

## Results provenance

The 22 files in `results/` were copied with their original filenames from the explicitly specified Stage 3, Stage 4, Stage 4B, Stage 5, and Stage 6 source paths. The two files in `advisor_briefing/` were copied from the Stage 7 source directory. No files were synthesized or taken from an unspecified historical directory.

`results/` 中的 22 个文件按明确指定的 Stage 3、Stage 4、Stage 4B、Stage 5 和 Stage 6 源路径复制，并保留原文件名。`advisor_briefing/` 中的两个文件来自 Stage 7 源目录。没有合成文件，也没有从未指定的历史目录取文件。

## Scope and provenance

The release working tree is `github_repo_release/`. Stage 1–Stage 6 source files and any previous GitHub repository were left unchanged. Only the specified result files were read from Stages 3–6 for this release package.

本发布工作树是 `github_repo_release/`。Stage 1–Stage 6 源文件和旧 GitHub 仓库均未修改。本次发布只读取明确指定的 Stage 3–6 结果文件。

## Safety and exclusions

The repository excludes Python caches, model checkpoints, array and AnnData files, lock and log files, credentials, secret files, local caches, and temporary advisor rendering directories. Files larger than 25 MB were checked before publication.

仓库排除了 Python 缓存、模型检查点、数组与 AnnData 文件、锁文件和日志文件、凭据与密钥文件、本地缓存以及导师简报临时渲染目录。发布前已检查单文件大小限制。

## License and citation

No license was supplied with the Stage 7 source package. Please add the project license and citation metadata before a formal archival release.
