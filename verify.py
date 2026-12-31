#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""发布硬门控校验。"""
from __future__ import annotations
import json,re
from pathlib import Path
import pandas as pd
from PIL import Image
ROOT=Path(__file__).resolve().parent; RESULTS=ROOT/'results'; DOCS=ROOT/'docs'; PLOTS=ROOT/'plots'
DOC_NAMES=['01_benchmarks_8x126.md','02_paradigms_m1_m2_m3.md','03_theory_and_simulation.md','04_ablation_and_rebuttal.md','05_bio_interpretability.md','06_screening_and_falsified.md','07_sources.md','08_columns.md','09_plots_and_repro.md']
PLOT_NAMES=['01_8基准Cosine对比柱状图.png','02_E1合成仿真MSE对比图.png','03_E2a组件消融柱状图.png','04_Prop4非负锥拮抗修复对比图.png','05_跨6种子稳定性对比图.png','06_Norman19全基线对比图.png']
PROHIBITED={'.pt','.pth','.ckpt','.npz','.h5ad','.npy','.hdf5','.lock','.log','.pem','.key'}
def main():
 e=[]; results=sorted(p for p in RESULTS.iterdir() if p.suffix.lower() in {'.csv','.json'}); docs=sorted(DOCS.glob('*.md')); plots=sorted(PLOTS.glob('*.png'))
 def ok(c,m):
  if not c:e.append(m)
 ok(len(results)==22,f'results数量={len(results)}'); ok([p.name for p in docs]==DOC_NAMES,'docs文件名不匹配'); ok([p.name for p in plots]==PLOT_NAMES,'plots文件名不匹配')
 readme=ROOT/'README.md'; text=readme.read_text(encoding='utf-8'); lines=text.splitlines(); ok(len(lines)>=200,f'README行数={len(lines)}'); ok(len(re.findall(r'!\[[^]]*\]\(figures/[^)]+\.png\)',text))==5,'README内嵌figures数量不是5');
 for d in docs:
  t=d.read_text(encoding='utf-8'); ok(len(t.splitlines())>=60,f'{d.name}行数不足'); ok(bool(re.search(r'!\[[^]]*\]\([^)]*plots/[^)]+\.png\)',t)),f'{d.name}缺少图片'); ok('|' in t and re.search(r'^\|.+\|$',t,re.M),f'{d.name}缺少Markdown表')
 # all markdown relative links, including image links
 for md in [readme,*docs]:
  for link in re.findall(r'!?\[[^]]*\]\(([^)]+)\)',md.read_text(encoding='utf-8')):
   link=link.split('#')[0]
   if not link or '://' in link or link.startswith('mailto:'): continue
   target=(md.parent/link).resolve(); ok(target.exists(),f'失效链接 {md.name}->{link}')
 for p in plots:
  try:
   with Image.open(p) as im:
    dpi=im.info.get('dpi',(0,0)); ok(im.width>=1800 and im.height>=1200,f'{p.name}尺寸{im.size}'); ok(float(dpi[0])>=299 and float(dpi[1])>=299,f'{p.name}DPI={dpi}'); ok(im.info.get('Title') and im.info.get('Description'),f'{p.name}缺少元数据')
  except Exception as ex:e.append(f'{p.name}不可读{ex}')
 # numerical recomputation gate
 man=json.loads((ROOT/'site_manifest.json').read_text(encoding='utf-8')); m=pd.read_csv(RESULTS/'master_8benchmarks_126dirs.csv'); e1=pd.read_csv(RESULTS/'e1_summary_by_regime.csv'); ok(abs(float(m.cosine_logfc.mean())-man['master_mean_cosine'])<1e-4,'master数字复算误差'); ok(abs(float(e1.Sobol_EB_ICM_PD_mse.mean())-man['e1_mean_sobol_mse'])<1e-4,'E1数字复算误差')
 for p in ROOT.rglob('*'):
  if p.is_file():
   ok(p.stat().st_size<=25*1024*1024,f'超过25MB {p.relative_to(ROOT)}'); ok(p.suffix.lower() not in PROHIBITED,f'禁入文件 {p.relative_to(ROOT)}'); ok('__pycache__' not in p.parts,f'缓存目录 {p.relative_to(ROOT)}')
 print(json.dumps({'status':'PASS' if not e else 'FAIL','readme_lines':len(lines),'embedded_figures':len(re.findall(r'!\[[^]]*\]\(figures/[^)]+\.png\)',text)),'results':len(results),'docs':len(docs),'plots':len(plots),'errors':e},ensure_ascii=False,indent=2)); return 0 if not e else 1
if __name__=='__main__': raise SystemExit(main())
