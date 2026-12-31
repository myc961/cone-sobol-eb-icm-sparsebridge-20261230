#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""门户发布前的机械校验，不访问隐藏测试答案。"""
from __future__ import annotations
import json, re
from pathlib import Path
from PIL import Image

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
DOCS = ROOT / "docs"
PLOTS = ROOT / "plots"
EXPECTED_RESULT_COUNT = 22
EXPECTED_DOC_COUNT = 9
EXPECTED_PLOT_COUNT = 6
MAX_BYTES = 25 * 1024 * 1024
PROHIBITED = {".pt", ".pth", ".ckpt", ".npz", ".h5ad", ".npy", ".hdf5", ".lock", ".log", ".pem", ".key"}


def check(cond: bool, msg: str, errors: list[str]) -> None:
    if not cond: errors.append(msg)


def main() -> int:
    errors: list[str] = []
    result_files = sorted(p for p in RESULTS.iterdir() if p.suffix.lower() in {".csv", ".json"}) if RESULTS.exists() else []
    docs = sorted(DOCS.glob("*.md")) if DOCS.exists() else []
    plots = sorted(PLOTS.glob("*.png")) if PLOTS.exists() else []
    check(len(result_files) == EXPECTED_RESULT_COUNT, f"results 数量 {len(result_files)} != {EXPECTED_RESULT_COUNT}", errors)
    check(len(docs) == EXPECTED_DOC_COUNT, f"docs 数量 {len(docs)} != {EXPECTED_DOC_COUNT}", errors)
    check(len(plots) == EXPECTED_PLOT_COUNT, f"plots 数量 {len(plots)} != {EXPECTED_PLOT_COUNT}", errors)
    for p in result_files:
        try:
            if p.suffix.lower() == ".json": json.loads(p.read_text(encoding="utf-8"))
            else:
                text = p.read_text(encoding="utf-8-sig")
                check("\n" in text, f"CSV 缺少换行：{p.name}", errors)
        except Exception as e: errors.append(f"结果不可读取 {p.name}: {e}")
    for p in plots:
        try:
            with Image.open(p) as im:
                dpi = im.info.get("dpi", (0, 0))
                check(im.format == "PNG", f"非 PNG：{p.name}", errors)
                check(im.width >= 1500 and im.height >= 1200, f"像素不足（应为 300DPI 约 7.2x5.2 英寸）：{p.name} {im.size}", errors)
                check(float(dpi[0]) >= 299 and float(dpi[1]) >= 299, f"DPI 不足：{p.name} {dpi}", errors)
                check(bool(im.info.get("Title")) and bool(im.info.get("Description")), f"中文图件元数据缺失：{p.name}", errors)
        except Exception as e: errors.append(f"PNG 不可读取 {p.name}: {e}")
    # 检查 Markdown 的相对链接是否落到仓库内的真实文件。
    md_files = [ROOT / "README.md", *docs]
    link_re = re.compile(r"\[[^]]+\]\(([^)]+)\)")
    for md in md_files:
        if not md.exists(): errors.append(f"缺少 Markdown：{md.relative_to(ROOT)}"); continue
        for link in link_re.findall(md.read_text(encoding="utf-8")):
            link = link.split("#", 1)[0]
            if not link or "://" in link or link.startswith("mailto:"): continue
            target = (md.parent / link).resolve()
            try: target.relative_to(ROOT.resolve())
            except ValueError: errors.append(f"链接越界：{md.relative_to(ROOT)} -> {link}"); continue
            check(target.exists(), f"链接失效：{md.relative_to(ROOT)} -> {link}", errors)
    for p in ROOT.rglob("*"):
        if not p.is_file(): continue
        check(p.stat().st_size <= MAX_BYTES, f"超过 25MB：{p.relative_to(ROOT)}", errors)
        check(p.suffix.lower() not in PROHIBITED, f"禁入扩展名：{p.relative_to(ROOT)}", errors)
        check("__pycache__" not in p.parts, f"包含 __pycache__：{p.relative_to(ROOT)}", errors)
        check(not any(x in p.name.lower() for x in ["secret", "credential", "token", "password"]), f"疑似秘钥文件：{p.relative_to(ROOT)}", errors)
    report = {"results": len(result_files), "docs": len(docs), "plots": len(plots), "errors": errors, "status": "PASS" if not errors else "FAIL"}
    print(json.dumps(report, ensure_ascii=False, indent=2))
    return 0 if not errors else 1

if __name__ == "__main__": raise SystemExit(main())
