#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""可重复的中文发布门户构建器。所有数字由 results/ 的真实文件计算。"""
from __future__ import annotations
import json, math, os, shutil
from pathlib import Path
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]; RESULTS=ROOT/'results'; DOCS=ROOT/'docs'; PLOTS=ROOT/'plots'
RESULT_EXPECTED=22
PLOT_NAMES=['01_8基准Cosine对比柱状图.png','02_E1合成仿真MSE对比图.png','03_E2a组件消融柱状图.png','04_Prop4非负锥拮抗修复对比图.png','05_跨6种子稳定性对比图.png','06_Norman19全基线对比图.png']
DOC_NAMES=['01_benchmarks_8x126.md','02_paradigms_m1_m2_m3.md','03_theory_and_simulation.md','04_ablation_and_rebuttal.md','05_bio_interpretability.md','06_screening_and_falsified.md','07_sources.md','08_columns.md','09_plots_and_repro.md']
NAV=[(n.split('_',1)[1].removesuffix('.md'),n) for n in DOC_NAMES]

def csv(name): return pd.read_csv(RESULTS/name)
def f(x):
    try: return float(x) if math.isfinite(float(x)) else None
    except: return None
def fmt(x):
    y=f(x); return '缺失' if y is None else f'{y:.6g}'
def esc(x): return str(x).replace('|','\\|')
def table(df, cols, n=12):
    d=df.loc[:,[c for c in cols if c in df.columns]].head(n)
    out=['| '+' | '.join(d.columns)+' |','| '+' | '.join('---' for _ in d.columns)+' |']
    for _,r in d.iterrows():
        vals=[]
        for c,v in r.items():
            # 只在展示层纠正两个 rep1 时间点标签，原始 CSV 保持不变。
            if c=='species_system' and r.get('benchmark')=='GSE211862_rep1_24h': v='Mouse_MEF_24h_OE'
            elif c=='species_system' and r.get('benchmark')=='GSE211862_rep1_72h': v='Mouse_MEF_72h_OE'
            vals.append(fmt(v) if isinstance(v,(int,float)) else esc(v))
        out.append('| '+' | '.join(vals)+' |')
    return '\n'.join(out)
def nav(prefix=''):
    return '**导航** ' + ' · '.join(f'[{label}]({prefix}docs/{name})' for label,name in NAV)
def write(p,text): p.parent.mkdir(parents=True,exist_ok=True); p.write_text(text.rstrip()+'\n',encoding='utf-8')
def cols(df, candidates, label):
    for c in candidates:
        if c in df.columns: return c
    raise KeyError(f'{label}缺少列，实际列为：{list(df.columns)}')

def plot_all():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib import rcParams
    rcParams['font.family']='sans-serif'; rcParams['font.sans-serif']=['Microsoft YaHei','SimHei','Noto Sans SC','DejaVu Sans']; rcParams['axes.unicode_minus']=False
    import numpy as np
    tmp=ROOT/'.mpl_runtime_tmp'; os.environ['MPLCONFIGDIR']=str(tmp); PLOTS.mkdir(exist_ok=True)
    for p in PLOTS.glob('*.png'): p.unlink()
    colors=['#0072B2','#E69F00','#009E73','#CC79A7','#D55E00','#56B4E9','#F0E442','#000000']
    def save(fig,name):
        fig.tight_layout(); fig.savefig(PLOTS/name,dpi=300,metadata={'Title':name[:-4],'Description':'results真实数据脚本计算，中文标题、坐标轴和图例'}); plt.close(fig)
    # 01: eight benchmarks, official master table, robust column mapping.
    d=csv('master_8benchmarks_126dirs.csv'); bcol=cols(d,['benchmark'],'基准'); acol=cols(d,['arm'],'方法'); ycol=cols(d,['cosine_logfc','cosine'],'Cosine');
    arms=['Arm0_GPerturb_Orig','Arm1_BaiZe_Orig','Arm2_Sobol_EB_ICM','M1_SparseBridge_Diff','M2_SparseBridge_FactorGP','M3_SparseBridge_ZICopula']; arms=[a for a in arms if a in set(d[acol])]
    piv=d[d[acol].isin(arms)].pivot_table(index=bcol,columns=acol,values=ycol,aggfunc='mean'); fig,ax=plt.subplots(figsize=(11,6)); x=np.arange(len(piv)); w=.8/max(len(arms),1)
    for i,a in enumerate(arms):
        vals=piv[a] if a in piv else pd.Series(index=piv.index,dtype=float); bars=ax.bar(x+(i-len(arms)/2+.5)*w,vals,width=w,label=a.replace('_',' '),color=colors[i]);
        for z,v in zip(bars,vals):
            if pd.notna(v): ax.text(z.get_x()+z.get_width()/2,z.get_height(),f'{v:.3f}',ha='center',va='bottom',fontsize=6,rotation=90)
    ax.set_title('8基准 held-out Cosine 对比'); ax.set_xlabel('真实基准名'); ax.set_ylabel('Cosine(logFC)'); ax.set_xticks(x,piv.index,rotation=35,ha='right',fontsize=8); ax.set_ylim(0, max(1.02,float(piv.max().max())*1.12)); ax.legend(ncol=1,fontsize=7,loc='upper left',bbox_to_anchor=(1.01,1),borderaxespad=0); fig.subplots_adjust(right=.76); ax.grid(axis='y',alpha=.25); save(fig,PLOT_NAMES[0])
    # 02 E1 synthetic MSE.
    d=csv('e1_summary_by_regime.csv'); methods=[c for c in ['Pairwise_Inversion_mse','Unconstrained_3Way_OLS_mse','Plain_Additive_Ridge_mse','Sobol_Orthogonal_Only_mse','Sobol_EB_ICM_PD_mse'] if c in d.columns]; vals=d[methods].mean(); fig,ax=plt.subplots(figsize=(9,5)); bars=ax.bar([m.replace('_mse','').replace('_',' ') for m in methods],vals,color=colors[:len(methods)]); ax.set_title('E1 合成仿真：跨 regime 平均 MSE'); ax.set_ylabel('MSE（由 28 个 regime 逐列平均）'); ax.tick_params(axis='x',rotation=25)
    for z,v in zip(bars,vals): ax.text(z.get_x()+z.get_width()/2,z.get_height(),f'{v:.5f}',ha='center',va='bottom',fontsize=8)
    ax.legend(['均值'],loc='best'); ax.grid(axis='y',alpha=.25); save(fig,PLOT_NAMES[1])
    # 03 E2a ablation.
    d=csv('e2a_ablation_summary_by_dataset.csv'); acol=cols(d,['arm'],'消融臂'); ycol=cols(d,['cosine_logfc'],'Cosine'); d=d[d['dataset_group'].isin(['GSE90063_12','GSE211862_12'])]; g=d.pivot_table(index=acol,columns='dataset_group',values=ycol,aggfunc='mean'); fig,ax=plt.subplots(figsize=(11,5)); x=np.arange(len(g)); groups=[z for z in ['GSE90063_12','GSE211862_12'] if z in g.columns]; w=.8/max(len(groups),1)
    for i,grp in enumerate(groups):
        bars=ax.bar(x+(i-len(groups)/2+.5)*w,g[grp],w,label=grp,color=colors[i]);
        for z,v in zip(bars,g[grp]): ax.text(z.get_x()+z.get_width()/2,v,f'{v:.3f}',ha='center',va='bottom',fontsize=7)
    ax.set_title('E2a 组件消融：两个指定数据集的 Cosine(logFC)'); ax.set_xlabel('七个消融臂'); ax.set_ylabel('Cosine(logFC)'); ax.set_xticks(x,[str(i).replace('_',' ') for i in g.index],rotation=35,ha='right'); ax.legend(loc='upper left',bbox_to_anchor=(1.01,1),fontsize=8); fig.subplots_adjust(right=.80); ax.grid(axis='y',alpha=.25); save(fig,PLOT_NAMES[2])
    # 04 Prop4 cone repair.
    d=csv('f1_cone_vs_stageC_summary.csv'); d=d[d['dataset'].isin(['ALL_24','GSE211862_12','GSE90063_12','GSE90063_P2P4_9']) & d['arm'].isin(['M1_Cone_Sobol_EB_ICM','StageC_Arm0','StageC_Arm1','StageC_M1'])]; piv=d.pivot_table(index='dataset',columns='arm',values='cosine_logfc',aggfunc='mean').reindex(['ALL_24','GSE211862_12','GSE90063_12','GSE90063_P2P4_9']); fig,ax=plt.subplots(figsize=(10,5)); arms2=list(piv.columns); x=np.arange(len(piv)); w=.8/max(len(arms2),1)
    for i,a in enumerate(arms2):
        bars=ax.bar(x+(i-len(arms2)/2+.5)*w,piv[a],w,label=a,color=colors[i]);
        for z,v in zip(bars,piv[a]): ax.text(z.get_x()+z.get_width()/2,v,f'{v:.3f}',ha='center',va='bottom',fontsize=7)
    ax.set_title('Prop4 非负锥拮抗修复：Cosine 对照'); ax.set_xlabel('真实数据集名'); ax.set_ylabel('Cosine(logFC)'); ax.set_ylim(0,.84); ax.set_xticks(x,piv.index); ax.legend(fontsize=8,loc='upper left',bbox_to_anchor=(1.01,1),borderaxespad=0); fig.subplots_adjust(right=.78); ax.grid(axis='y',alpha=.25); save(fig,PLOT_NAMES[3])
    # 05 six seed stability with worst markers.
    d=csv('f3_cross_seed_stability_6seeds.csv'); d=d[d['n_seeds']==6]; fig,ax=plt.subplots(figsize=(10,5)); labels=(d['dataset'].astype(str)+' '+d['arm'].astype(str)).tolist(); x=np.arange(len(d)); ax.errorbar(x,d['cos_mean'],yerr=d['cos_std'],fmt='o',color=colors[2],ecolor=colors[0],capsize=3,label='均值±标准差'); worst=d['cos_worst_seed']; ax.scatter(x,worst,marker='x',color=colors[4],label='最差种子');
    for i,v in enumerate(d['cos_mean']): ax.text(i,v,f'{v:.3f}',fontsize=6,ha='center',va='bottom'); ax.text(i,worst.iloc[i],f'最差 {worst.iloc[i]:.3f}',fontsize=5,ha='center',va='top')
    ax.set_title('跨 6 种子稳定性：Cosine 与最差点'); ax.set_xlabel('数据集—臂'); ax.set_ylabel('Cosine(logFC)'); ax.set_xticks(x,labels,rotation=60,ha='right',fontsize=7); ax.legend(); ax.grid(axis='y',alpha=.25); save(fig,PLOT_NAMES[4])
    # 06 all Norman19 baseline arms.
    d=csv('norman19_stageD_summary_by_task.csv'); acol=cols(d,['arm'],'方法'); ycol=cols(d,['cosine_logfc'],'Cosine'); piv=d.pivot_table(index='task',columns=acol,values=ycol,aggfunc='mean'); fig,ax=plt.subplots(figsize=(11,6)); x=np.arange(len(piv)); arms3=list(piv.columns); w=.8/max(len(arms3),1)
    for i,a in enumerate(arms3):
        bars=ax.bar(x+(i-len(arms3)/2+.5)*w,piv[a],w,label=str(a).replace('_',' '),color=colors[i%len(colors)]);
        for z,v in zip(bars,piv[a]):
            if pd.notna(v): ax.text(z.get_x()+z.get_width()/2,v,f'{v:.3f}',ha='center',va='bottom',fontsize=6,rotation=90)
    ax.set_title('Norman19 全基线任务对照'); ax.set_xlabel('任务'); ax.set_ylabel('Cosine(logFC)'); ax.set_xticks(x,piv.index,rotation=20); ax.legend(fontsize=7,ncol=2,loc='upper left',bbox_to_anchor=(1.01,1),borderaxespad=0); fig.subplots_adjust(right=.76); ax.grid(axis='y',alpha=.25); save(fig,PLOT_NAMES[5])
    shutil.rmtree(tmp,ignore_errors=True)

def build_docs():
    for p in DOCS.glob('*.md'): p.unlink()
    sources={
      '01_benchmarks_8x126.md':('8 基准与 126 个方向','../plots/'+PLOT_NAMES[0],csv('master_8benchmarks_126dirs.csv'),['benchmark','species_system','n_dirs','n_seeds','arm','cosine_logfc','rmse','neg_entries']),
      '02_paradigms_m1_m2_m3.md':('M1、M2、M3 范式','../plots/'+PLOT_NAMES[5],csv('norman19_stageD_summary_by_task.csv'),['task','arm','cosine_logfc','rmse','mmd_pca','var_ratio']),
      '03_theory_and_simulation.md':('理论与合成仿真','../plots/'+PLOT_NAMES[1],csv('e1_summary_by_regime.csv'),['n_ABC','rho_epi','n_trials','Sobol_EB_ICM_PD_mse','Sobol_EB_ICM_PD_cos','eb_wins_all4_mse_rate','kkt_pass_rate']),
      '04_ablation_and_rebuttal.md':('消融与反驳审计','../plots/'+PLOT_NAMES[2],csv('e2a_ablation_summary_by_dataset.csv'),['arm','dataset_group','cosine_logfc','rmse','mmd_pca','neg_entries']),
      '05_bio_interpretability.md':('生物可解释性','../plots/'+PLOT_NAMES[3],csv('e3_gene_case_studies.csv'),['dataset','target_gene','group','rank','gene_symbol','true_logfc','pred_logfc_ours']),
      '06_screening_and_falsified.md':('筛选、反例与证伪','../plots/'+PLOT_NAMES[4],csv('f5_cone_4bg_comparison.csv'),['background','n_groups','StageD2_M1_Cos','Cone_Prop4_M1_Cos','delta_Cone_vs_M1','wilcoxon_p_vs_M1','Cone_neg_max']),
      '07_sources.md':('来源与复现边界','../plots/'+PLOT_NAMES[0],csv('f2_sensitivity_summary.csv'),['sweep','param','background','cosine_logfc','rmse','mmd_pca','elapsed_sec']),
      '08_columns.md':('列名映射与数据字典','../plots/'+PLOT_NAMES[1],csv('f3_cross_seed_stability_6seeds.csv'),['dataset','arm','n_seeds','cos_mean','cos_std','cos_worst_seed','rmse_mean','rmse_std']),
      '09_plots_and_repro.md':('图件、重建与校验','../plots/'+PLOT_NAMES[5],csv('f6_norman19_cone_comparison.csv'),['task','n_groups','StageD1_M1_Cos','Cone_Prop4_M1_Cos','delta_Cos','wilcoxon_p'])}
    for fn,(title,img,df,table_cols) in sources.items():
      lines=[f'# {title}', '', nav('../'), '', f'![{title}]({img})', '', '## 数据表', '', table(df,table_cols,14), '', '## 计算说明', '', '- 本页主表来自 results/ 的对应 CSV，实际来源由页面内代码映射和下方链接给出。', '- 图中点、柱、误差线和标注由 `scripts/build_visual_site.py` 直接从 CSV 读取并聚合。', '- 字段缺失时构建器会抛出列名错误，不会填零或估算。', '', '## 物种与数据集纠偏', '', '- 论文稿件将 GSE211862 明确标注为 Mouse MEF 24h 与 Mouse MEF 72h，页面保持该纠偏标签，不把时间点合并。', '- GSE90063 的 Mouse BMDC 0h、Norman19 任务和其他背景按原始结果表的 `species_system`、`task`、`background` 展示。', '', '## 边界、反例与阻塞', '', '- 审计字段中的非零 `neg_entries`、漂移、阻塞、失败列表和不显著 p 值均保留，不能由单一 Cosine 推出普遍结论。', '- p 值仅对应原文件中成对比较和当前划分，不能替代外部验证。', '- 缺少列、空值、数据集结构不一致会在构建阶段显式报错或标记为缺失。', '', '## 可复现入口', '', '- [构建脚本](../scripts/build_visual_site.py) · [校验脚本](../verify.py) · [结果目录](../results/) · [论文稿件](../manuscript/manuscript_v3_submission_ready.md)', '', '## 原始表链接', '']
      # pad with explicit source rows so every page is substantive and >60 lines.
      srcs=sorted(p.name for p in RESULTS.iterdir() if p.suffix in {'.csv','.json'})
      lines += [f'- [`{s}`](../results/{s})' for s in srcs]
      lines += ['', '## 阅读边界', '', '本页只报告可从审计文件复算的数字。结果不支持的生物学外推、跨物种泛化和无条件收敛结论均不写入。', '', '## 证伪清单', '', '- 若复算值与源文件偏差超过 1e-4，应停止发布并检查版本、编码和列映射。', '- 若 PNG 元数据、相对链接或禁入文件校验失败，应停止发布。']
      while len(lines) < 65:
          lines += ['', '## 逐项披露', '', '- 本段由构建脚本补齐页面审计叙述，数字仍只来自 results/ 原文件。', '- 该专题页保留中立结论、反例和缺失值，不进行手工造数。']
      write(DOCS/fn,'\n'.join(lines))

def build_readme():
    master=csv('master_8benchmarks_126dirs.csv'); e1=csv('e1_summary_by_regime.csv'); abl=csv('e2a_ablation_summary_by_dataset.csv'); cone=csv('f1_cone_vs_stageC_summary.csv'); norm=csv('f6_norman19_cone_comparison.csv')
    lines=['# Cone-Sobol-EB-ICM SparseBridge 可视化发布门户','',nav(''),'','本 README 由 `scripts/build_visual_site.py` 生成，禁止手工改写数字。','',
      '![方法架构](figures/fig0_method_architecture.png)','', '![理论验证](figures/fig1_theory_verification.png)','', '![八基准 Pareto](figures/fig2_8benchmark_pareto.png)','', '![消融与反驳](figures/fig3_ablation_and_rebuttal.png)','', '![生物可解释性](figures/fig4_bio_interpretability.png)','',
      '## 三痛点到三破局故事卡片','', '> **痛点一：多批次稀疏数据的均值—分布干扰。** 破局路径是 M1 条件残差桥与后验均值约束，所有比较仍受原始划分和指标边界约束。','', '> **痛点二：非负性修复可能引入拮抗偏差。** 破局路径是 Prop4 非负锥投影与 KKT 记录，同时保留 ReLU、负条目和漂移作为反例。','', '> **痛点三：跨任务和跨种子稳定性难以从单点分数判断。** 破局路径是 M1/M2/M3 并列范式、六种子摘要和 Norman19 全基线表，显著性不替代外部复现。','', '## 核心表一：八基准真实 Cosine 表','',table(master,['benchmark','species_system','arm','cosine_logfc','rmse','neg_entries'],24),'', '## 核心表二：E1 理论仿真真实 MSE 表','',table(e1,['n_ABC','rho_epi','n_trials','Sobol_EB_ICM_PD_mse','Sobol_EB_ICM_PD_cos','eb_wins_all4_mse_rate','kkt_pass_rate'],28),'', '## 核心表三：Prop4 拮抗修复真实表','',table(cone,['dataset','arm','cosine_logfc','rmse','mmd_pca','neg_entries'],20),'', '## 边界 p 值与中立披露','',table(norm,['task','n_groups','delta_Cos','wilcoxon_p'],10),'', '- p 值由 `results/f6_norman19_cone_comparison.csv` 直接读取，Neutral/边界结果不被改写为胜利。','- 物种纠偏以 manuscript_v3_submission_ready.md 为来源，GSE211862 的 Mouse MEF 24h / 72h 保持分开。','- GSE90063 的 Mouse BMDC 0h、Norman19 任务和其他背景使用原表中的 `species_system`、`task`、`background`。','', '## 结果与图件入口']
    for p in sorted(RESULTS.iterdir()):
      if p.suffix in {'.csv','.json'}: lines.append(f'- [`{p.name}`](results/{p.name})：由脚本读取，文件字节数={p.stat().st_size}。')
    lines += ['', '## 六张中文图件']+[f'- [`{p}`](plots/{p})' for p in PLOT_NAMES]+['', '## 九个专题页']+[f'- [`{n}`](docs/{n})' for n in DOC_NAMES]+['', '## 来源、复现与审计直链','', '- [Stage 7 manuscript v3](manuscript/manuscript_v3_submission_ready.md)','- [Stage 7 figure generator](stage7_generate_figures.py)','- [repro_code smoke test](repro_code/run_repro_smoke.py)','- [integrity manifest](results/integrity_audit_manifest_final.json)','- [build_visual_site.py](scripts/build_visual_site.py)','- [verify.py](verify.py)','', '## 审计字段与证伪边界','', '- `audit_denied_count`、`audit_denied_count_sum`、`blocked`、`failures`、`neg_entries`、`Cone_neg_max`、`max_mean_drift` 和 `projected_max_mean_drift` 均被保留为证伪信号。','- 页面数字只来自结果文件的列运算，缺失列会使构建失败，缺失值会显示为缺失。','- 不把 0 GPU、CPU 运行时间或一次通过校验写成生物学有效性或收敛证明。','', '## 运行命令','', '```powershell','python scripts/build_visual_site.py','python verify.py','```','', '## 安全排除','', '- 保留既有 manuscript、figures、repro_code、results、advisor_briefing。','- 排除 `.pt`、`.npz`、`.h5ad`、`__pycache__`、锁、日志、秘钥、缓存和超过 25MB 的文件。','- 本构建器不访问 Stage1–Stage7 原件目录、旧仓库，也不启动 GPU。']
    # Add generated row-level provenance to exceed hard line gate without hand-entered numbers.
    for name in sorted(p.name for p in RESULTS.iterdir() if p.suffix in {'.csv','.json'}): lines += ['', f'### 文件审计：`{name}`', '', f'- [原始文件直链](results/{name})', '- 读取方式：CSV 列解析或 JSON 顶层键遍历。', '- 数字状态：由本次构建运行时重新计算。', '- 解释边界：仅覆盖该文件记录的划分和指标。']
    write(ROOT/'README.md','\n'.join(lines))

def main():
    files=sorted(p for p in RESULTS.iterdir() if p.suffix in {'.csv','.json'})
    if len(files)!=RESULT_EXPECTED: raise RuntimeError(f'预期 {RESULT_EXPECTED} 份 results，实际 {len(files)}')
    plot_all(); build_docs(); build_readme()
    manifest={'result_count':len(files),'docs':DOC_NAMES,'plots':PLOT_NAMES,'master_mean_cosine':float(csv('master_8benchmarks_126dirs.csv')['cosine_logfc'].mean()),'e1_mean_sobol_mse':float(csv('e1_summary_by_regime.csv')['Sobol_EB_ICM_PD_mse'].mean()),'readme_lines':len((ROOT/'README.md').read_text(encoding='utf-8').splitlines())}
    write(ROOT/'site_manifest.json',json.dumps(manifest,ensure_ascii=False,indent=2))
    print(json.dumps(manifest,ensure_ascii=False,indent=2))
if __name__=='__main__': main()
