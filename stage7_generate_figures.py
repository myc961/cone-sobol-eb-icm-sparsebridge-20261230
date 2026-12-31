# -*- coding: utf-8 -*-
"""Stage7 publication figure export. Reads Stage5/Stage6 summaries only."""
from __future__ import annotations
import json, os
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Polygon, Circle, Ellipse, Patch
import numpy as np
import pandas as pd

ROOT = Path(os.environ.get("PROJECT_ROOT", Path(__file__).resolve().parents[1]))
STAGE6 = next(p for p in ROOT.iterdir() if p.is_dir() and p.name.startswith("Stage6_Rebuttal"))
STAGE5 = next(p for p in ROOT.iterdir() if p.is_dir() and p.name.startswith("Stage5_"))
STAGE4 = next(p for p in ROOT.iterdir() if p.is_dir() and p.name.startswith("Stage4_Norman19"))
S6E = STAGE6 / "eval"
S5E = STAGE5 / "v2_complete" / "eval"
S4E = STAGE4 / "v2_official_real" / "eval" / "norman19_stageD_summary_by_task.csv"
if not S4E.exists():
    raise FileNotFoundError(f"official Norman19 source missing: {S4E}")
OUT = Path(__file__).resolve().parent / "figures"
OUT.mkdir(parents=True, exist_ok=True)
PAL = {"blue":"#0072B2","sky":"#56B4E9","orange":"#E69F00","vermilion":"#D55E00",
       "green":"#009E73","purple":"#CC79A7","grey":"#666666","black":"#111111","yellow":"#E9AD26"}
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9.2,"axes.titlesize":10.2,
    "axes.titleweight":"bold","axes.labelsize":9.0,"axes.linewidth":0.8,
    "xtick.labelsize":8.1,"ytick.labelsize":8.1,"axes.spines.top":False,
    "axes.spines.right":False,"legend.frameon":False,"svg.fonttype":"none",
    "pdf.fonttype":42,"ps.fonttype":42})

def target(stem, suffix):
    p = OUT / f"{stem}.{suffix}"
    if p.exists(): raise FileExistsError(f"Refusing to overwrite existing output: {p}")
    return p

def save_figure(fig, stem, svg=False):
    fig.savefig(target(stem,"png"), dpi=300, facecolor="white", bbox_inches=None)
    fig.savefig(target(stem,"pdf"), facecolor="white", bbox_inches=None)
    if svg: fig.savefig(target(stem,"svg"), facecolor="white", bbox_inches=None)
    plt.close(fig)

def panel_label(ax, label):
    ax.text(-0.10,1.03,label,transform=ax.transAxes,ha="left",va="bottom",
            fontsize=12,fontweight="bold",color=PAL["black"])

def fig0_method_architecture():
    fig, ax = plt.subplots(figsize=(15.0,7.4))
    ax.set_xlim(0,15); ax.set_ylim(0,8); ax.axis("off")
    fig.subplots_adjust(left=.015,right=.985,bottom=.02,top=.96)
    def box(x,y,w,h,text,fc="#F8FAFC",ec=PAL["blue"],lw=1.2,fontsize=9.0,weight="normal",radius=.12):
        patch=FancyBboxPatch((x,y),w,h,boxstyle=f"round,pad=0.08,rounding_size={radius}",
            facecolor=fc,edgecolor=ec,linewidth=lw); ax.add_patch(patch)
        ax.text(x+w/2,y+h/2,text,ha="center",va="center",fontsize=fontsize,
                fontweight=weight,color=PAL["black"],linespacing=1.15); return patch
    def arrow(x1,y1,x2,y2,color=PAL["grey"],lw=1.3,rad=0.0):
        a=FancyArrowPatch((x1,y1),(x2,y2),arrowstyle="-|>",mutation_scale=11,
            linewidth=lw,color=color,connectionstyle=f"arc3,rad={rad}"); ax.add_patch(a); return a
    ax.text(.35,7.72,"a | Boolean hypercube and cone projection",fontsize=10.6,fontweight="bold",va="top")
    ax.text(5.15,7.72,"b | First-moment decoupling + EB-ICM",fontsize=10.6,fontweight="bold",va="top")
    ax.text(10.15,7.72,"c | W2^2 + KKT to M1 / M2 / M3",fontsize=10.6,fontweight="bold",va="top")
    box(.30,6.88,4.35,.48,"Theorem 1  +  Proposition 4",fc="#EEF6FB",ec=PAL["blue"],fontsize=9.4,weight="bold")
    nodes={"0":(.65,4.72),"A":(.65,3.80),"B":(1.55,4.72),"C":(.65,5.64),
           "AB":(2.45,3.80),"AC":(2.45,5.64),"BC":(3.35,4.72),"ABC":(3.35,5.64)}
    sets={"0":set(),"A":{"A"},"B":{"B"},"C":{"C"},"AB":{"A","B"},"AC":{"A","C"},"BC":{"B","C"},"ABC":{"A","B","C"}}
    for n1,p1 in nodes.items():
        for n2,p2 in nodes.items():
            if len(sets[n1]^sets[n2])==1 and n1<n2: ax.plot([p1[0],p2[0]],[p1[1],p2[1]],color="#A7B5C4",lw=.9,zorder=1)
    for n,(x,y) in nodes.items():
        if n == "A":
            ax.add_patch(Circle((x,y),.18,facecolor="#FFF5F0",edgecolor=PAL["vermilion"],linewidth=1.8,linestyle="--",zorder=3))
            ax.text(x,y,n,ha="center",va="center",color=PAL["vermilion"],fontsize=8.3,fontweight="bold",zorder=4)
        else:
            c=PAL["sky"] if n in {"B","C"} else PAL["blue"]
            ax.add_patch(Circle((x,y),.18,facecolor=c,edgecolor="white",linewidth=1,zorder=3))
            ax.text(x,y,n,ha="center",va="center",color="white",fontsize=8.3,fontweight="bold",zorder=4)
    ax.text(.40,3.05,"8 combinations\n0 / A / B / C / AB / AC / BC / ABC",fontsize=8.4,color=PAL["grey"],va="top")
    ax.add_patch(Ellipse((1.10,2.15),1.30,.48,facecolor="#FFF5F0",edgecolor=PAL["vermilion"],linewidth=1,linestyle="--"))
    ax.text(1.10,2.15,"hidden\nsingle-target",ha="center",va="center",fontsize=7.5,color=PAL["vermilion"])
    arrow(1.10,2.40,.85,3.55,PAL["vermilion"],1.1,.12)
    ax.text(1.98,2.28,"negative antagonistic\nvector",fontsize=8.0,color=PAL["vermilion"],va="center")
    ax.add_patch(Polygon([[2.55,1.00],[4.40,1.00],[4.40,3.18]],closed=True,facecolor="#EEF6FB",edgecolor=PAL["blue"],linewidth=1,alpha=.85))
    ax.text(3.44,2.02,"non-negative\nphysical cone C(mu+)",ha="center",va="center",fontsize=8.0,color=PAL["blue"])
    arrow(2.15,2.15,3.08,2.15,PAL["vermilion"],1.4); arrow(3.08,2.15,3.62,1.72,PAL["green"],1.4)
    ax.text(2.30,2.52,"project into cone",fontsize=7.8,color=PAL["green"])
    box(5.15,6.88,4.35,.48,"M W_M + E_perp W_E",fc="#EEF8F3",ec=PAL["green"],fontsize=9.0,weight="bold")
    box(5.25,5.62,1.62,.78,"main effects\ntheta_A, theta_B, theta_C",fc="#F5FAFD",ec=PAL["sky"],fontsize=8.2)
    box(7.02,5.62,1.85,.78,"upper-order\nE_perp W_E",fc="#FFF9ED",ec=PAL["orange"],fontsize=8.2)
    arrow(6.06,5.62,6.80,4.88,PAL["grey"],1.3); arrow(7.95,5.62,7.30,4.88,PAL["grey"],1.3)
    box(6.05,3.92,2.42,.98,"EB-ICM shrinkage\ns_g = tau_g^2 / (tau_g^2 + gamma*sigma_g^2/n_bar)",fc="#F4F1F8",ec=PAL["purple"],fontsize=7.5)
    box(5.22,2.18,4.10,.72,"Theorem 2: V-LOSO + Prop. 4 convex-cone FISTA\nmu_0 + theta_j >= 0, with separated moment blocks",fc="#F8FAFC",ec=PAL["grey"],fontsize=7.8)
    arrow(7.26,3.92,7.26,2.92,PAL["purple"],1.3)
    ax.text(5.35,1.45,"constraints remain explicit during fitting",fontsize=8.5,color=PAL["grey"])
    box(10.15,6.88,4.40,.48,"Theorem 3: exact non-expansive KKT projection",fc="#EEF6FB",ec=PAL["blue"],fontsize=9.0,weight="bold")
    box(10.25,5.72,1.72,.72,"W2^2 orthogonal\ntransport",fc="#F5FAFD",ec=PAL["blue"],fontsize=8.6)
    box(12.22,5.72,2.08,.72,"KKT projection\n||Pi(x)-x*|| <= ||x-x*||",fc="#F4F1F8",ec=PAL["purple"],fontsize=8.3)
    arrow(11.97,6.08,12.20,6.08,PAL["blue"],1.5); ax.text(10.34,5.42,"shared geometry and residual certificate",fontsize=8.0,color=PAL["grey"])
    arrow(13.25,5.72,13.25,5.25,PAL["grey"],1.3)
    ax.plot([13.25,10.05],[5.25,5.25],color=PAL["grey"],lw=1.3)
    ax.plot([10.05,10.05],[5.25,1.55],color=PAL["grey"],lw=1.3)
    branch_y=[3.65,2.42,1.19]; branch=[("M1","condition-residual\ndiffusion bridge",PAL["blue"]),("M2","0-GPU factor\ncovariance GP",PAL["green"]),("M3","0-GPU zero-inflated\nHurdle Copula",PAL["orange"])]
    for (name,label,col),y in zip(branch,branch_y):
        box(10.30,y,.65,.72,name,fc=col,ec=col,fontsize=10.0,weight="bold"); box(11.12,y,3.15,.72,label,fc="#F8FAFC",ec=col,fontsize=8.8)
        arrow(10.05,y+.36,10.30,y+.36,col,1.2)
    ax.text(10.35,.58,"M1, M2 and M3 inherit the same cone-constrained residual geometry",fontsize=8.2,color=PAL["grey"])
    save_figure(fig,"fig0_method_architecture",svg=True)

def fig1_theory():
    e1_reg=pd.read_csv(S5E/"e1_summary_by_regime.csv"); e1_560=pd.read_csv(S5E/"e1_synthetic_theory_560.csv")
    e1_ver=json.loads((S5E/"e1_theorem_verification.json").read_text(encoding="utf-8"))
    fig,axes=plt.subplots(1,3,figsize=(14.0,4.2),gridspec_kw={"wspace":.34}); fig.subplots_adjust(left=.065,right=.985,bottom=.22,top=.80)
    ax=axes[0]; sub=e1_reg[e1_reg["rho_epi"]==.5].sort_values("n_ABC")
    styles=[("Pairwise ($d_1+d_2-d_3$)","Pairwise_Inversion_mse",PAL["vermilion"],"o","-"),("Unconstrained 3-way OLS","Unconstrained_3Way_OLS_mse",PAL["orange"],"s","--"),("Plain additive ridge","Plain_Additive_Ridge_mse",PAL["grey"],"^",":"),("Cone-Sobol-EB-ICM","Sobol_EB_ICM_PD_mse",PAL["blue"],"D","-")]
    handles=[]
    for label,col,color,marker,ls in styles:
        (line,)=ax.loglog(sub["n_ABC"],sub[col],marker=marker,linestyle=ls,color=color,lw=1.7,markersize=5,markeredgecolor="white",markeredgewidth=.4,label=label); handles.append(line)
    fit=e1_ver["theorem1_pairwise_excess_inv_n_fit"]["0.5"]
    ax.text(.04,.05,f"excess variance ~ n_ABC^({fit['loglog_slope']:.2f})\nR^2 = {fit['r2_vs_inv_n']:.4f}",transform=ax.transAxes,fontsize=8,bbox=dict(boxstyle="round,pad=.3",fc="#FFF5F0",ec=PAL["vermilion"],lw=.8))
    ax.set_xlabel("Triple-perturbation sample size n_ABC (log scale)"); ax.set_ylabel("Held-out single-target MSE (log scale)"); ax.set_title("Theorem 1 and 2 | sample-size scaling",loc="left"); panel_label(ax,"a")
    ax=axes[1]; methods=["Pairwise_Inversion","Unconstrained_3Way_OLS","Sobol_Orthogonal_Only","Plain_Additive_Ridge","Sobol_EB_ICM_PD"]; labels=["Pairwise\ninversion","Unconstr.\n3-way OLS","Sobol\north only","Plain add.\nridge","Cone-Sobol\nEB-ICM"]; vals=[e1_ver["theorem2_eb_icm_pd_dominance"]["mean_mse_by_method"][m] for m in methods]; cols=[PAL["vermilion"],PAL["orange"],PAL["sky"],PAL["grey"],PAL["blue"]]
    bars=ax.bar(np.arange(len(vals)),vals,color=cols,width=.64,edgecolor="white",linewidth=.6)
    for b,v in zip(bars,vals): ax.text(b.get_x()+b.get_width()/2,v*1.18,f"{v:.4f}",ha="center",va="bottom",fontsize=7.4)
    ax.set_yscale("log"); ax.set_ylim(.002,.22); ax.set_xticks(np.arange(len(vals)),labels); ax.set_ylabel("Mean MSE across 560 trials (log)"); ax.set_title("Minimax risk dominance | 25/28 regimes won",loc="left"); panel_label(ax,"b")
    ax=axes[2]; ratios=e1_560["kkt_contraction_ratio"].to_numpy(); ax.hist(ratios,bins=24,color=PAL["green"],alpha=.85,edgecolor="white",linewidth=.45,label="KKT trials"); ax.axvline(1,color=PAL["vermilion"],ls="--",lw=1.5,label="non-expansive bound 1.0"); ax.axvline(float(np.mean(ratios)),color=PAL["black"],ls="-",lw=1.4,label=f"mean {np.mean(ratios):.3f}"); ax.set_xlabel("Contraction ratio (Frobenius norm)"); ax.set_ylabel("Trial count (n = 560)"); ax.set_title("Theorem 3 | exact KKT contraction",loc="left"); ax.legend(fontsize=7.3,loc="upper left"); panel_label(ax,"c")
    fig.legend(handles=handles,labels=[h.get_label() for h in handles],loc="lower center",bbox_to_anchor=(.50,.04),ncol=4,fontsize=7.7,handlelength=2.4,columnspacing=1.4); save_figure(fig,"fig1_theory_verification")

def fig2_benchmarks_and_pareto():
    df_m=pd.read_csv(S6E/"master_8benchmarks_126dirs.csv"); df_f1=pd.read_csv(S6E/"f1_cone_vs_stageC_summary.csv"); df_f5=pd.read_csv(S6E/"f5_cone_4bg_comparison.csv"); df_n=pd.read_csv(S4E)
    expected={"M2_SparseBridge_FactorGP":(0.1576,2.987,0.821),"M3_SparseBridge_ZICopula":(0.1795,3.111,0.821),"M1_SparseBridge_Diff":(0.1877,5.914,0.821),"Arm1_BaiZe_Orig":(0.2433,4.632,0.673),"N09+CondFlowRes":(0.1787,3.779,0.782),"Base_LA_Official":(0.5220,5.313,0.725),"Arm0_GPerturb_Orig":(0.5284,5.313,0.644)}
    rev_check=df_n[df_n["task"]=="Reverse_Single"].set_index("arm")
    for arm,(w1,cov,cos) in expected.items():
        row=rev_check.loc[arm]; got=np.array([row["w1_top50"],row["cov_fro_top50"],row["cosine_logfc"]],dtype=float)
        if not np.allclose(got,np.array([w1,cov,cos],dtype=float),atol=5e-4,rtol=0): raise ValueError(f"official Reverse_Single coordinate mismatch for {arm}: {got}")
    print("OFFICIAL_REVERSE_COORDS_OK",S4E)
    fig,axes=plt.subplots(1,2,figsize=(14.4,4.8),gridspec_kw={"width_ratios":[1.62,1.0],"wspace":.30}); fig.subplots_adjust(left=.065,right=.80,bottom=.24,top=.80)
    ax=axes[0]; bms=["GSE90063_KO_12","GSE211862_OE_12","GSE211862_rep1_24h","GSE211862_rep1_72h","GSE90063_BMDC_LPS_3h","GSE90063_K562_13d","Norman19_Reverse_Single","Norman19_Forward_Combo"]; short=["GSE90063\nKO (12)","GSE211862\nOE (12)","Mouse MEF\n24h (12)","Mouse MEF\n72h (12)","BMDC LPS\n3h (18)","K562 13d\nKO (18)","Norman19\nreverse\n(15)","Norman19\nforward\n(27)"]; x=np.arange(len(bms),dtype=float); x[-2:]+=np.array([-.18,.18]); width=.19
    def get_ours(b):
        if b=="GSE90063_KO_12": return float(df_f1[(df_f1["dataset"]=="GSE90063_12")&(df_f1["arm"]=="M1_Cone_Sobol_EB_ICM")]["cosine_logfc"].iloc[0])
        if b=="GSE211862_OE_12": return float(df_f1[(df_f1["dataset"]=="GSE211862_12")&(df_f1["arm"]=="M1_Cone_Sobol_EB_ICM")]["cosine_logfc"].iloc[0])
        if b in set(df_f5["background"]): return float(df_f5[df_f5["background"]==b]["Cone_Prop4_M1_Cos"].iloc[0])
        return float(df_m[(df_m["benchmark"]==b)&(df_m["arm"]=="M1_SparseBridge_Diff")]["cosine_logfc"].iloc[0])
    arm_specs=[("Arm0_GPerturb_Orig","GPerturb",PAL["grey"],""),("Arm1_BaiZe_Orig","BaiZe",PAL["orange"],"//"),("Arm5_NegCtrl_Unanchored","unanchored negative control",PAL["sky"],"..")]; handles=[]
    for i,(arm,label,color,hatch) in enumerate(arm_specs):
        vals=[float(df_m[(df_m["benchmark"]==b)&(df_m["arm"]==arm)]["cosine_logfc"].iloc[0]) for b in bms]; bars=ax.bar(x+(i-1.5)*width,vals,width=width,color=color,edgecolor="#333333",linewidth=.35,hatch=hatch,label=label); handles.append(Patch(facecolor=color,hatch=hatch,edgecolor="#333333",label=label))
    vals=[get_ours(b) for b in bms]; bars=ax.bar(x+1.5*width,vals,width=width,color=PAL["blue"],edgecolor="#333333",linewidth=.35,hatch="xx",label="ours: Cone-Sobol-EB-ICM"); handles.append(Patch(facecolor=PAL["blue"],hatch="xx",edgecolor="#333333",label="ours: Cone-Sobol-EB-ICM")); ax.axhline(0,color="#333333",lw=.7); ax.set_ylim(-.10,.96); ax.set_xticks(x,short); ax.set_ylabel("Held-out logFC cosine similarity (higher is better)"); ax.set_title("Universal 8-benchmark sweep | 126 directions",loc="left"); ax.text(-.04,1.08,"a",transform=ax.transAxes,ha="left",va="bottom",fontsize=12,fontweight="bold")
    ax=axes[1]; rev=df_n[df_n["task"]=="Reverse_Single"].set_index("arm"); pts=[("Arm0_GPerturb_Orig","GPerturb",PAL["grey"],"o"),("Arm1_BaiZe_Orig","BaiZe",PAL["orange"],"s"),("Base_LA_Official","LA official","#999999","^"),("N09+CondFlowRes","GeoLA-Flow",PAL["purple"],"v"),("M1_SparseBridge_Diff","M1 diffusion",PAL["blue"],"D"),("M2_SparseBridge_FactorGP","M2 FactorGP",PAL["green"],"*"),("M3_SparseBridge_ZICopula","M3 ZI Copula",PAL["vermilion"],"P")]; xv=[]; yv=[]
    for key,label,color,marker in pts:
        if key not in rev.index: continue
        row=rev.loc[key]; xval=float(row["w1_top50"]); yval=float(row["cov_fro_top50"]); xv.append(xval); yv.append(yval); ax.scatter(xval,yval,s=130 if marker=="*" else 70,color=color,marker=marker,edgecolor="black",linewidth=.55,label=label,zorder=4)
    ax.set_xlim(min(xv)-.03,max(xv)+.03); ax.set_ylim(min(yv)-.30,max(yv)+.30); ax.set_xlabel("Top-50 marginal Wasserstein-1 (W1), lower"); ax.set_ylabel("Top-50 covariance Frobenius error, lower"); ax.set_title("Norman19 reverse | 3-paradigm Pareto frontier",loc="left"); ax.legend(fontsize=7.2,loc="upper left",bbox_to_anchor=(1.02,1.02),borderaxespad=0,frameon=True,facecolor="white",framealpha=.95,edgecolor="#DDDDDD"); panel_label(ax,"b")
    fig.legend(handles=handles,labels=[h.get_label() for h in handles],loc="lower center",bbox_to_anchor=(.38,.045),ncol=4,fontsize=7.5,handlelength=1.7,columnspacing=1.1); save_figure(fig,"fig2_8benchmark_pareto")

def fig3_ablation_and_rebuttal():
    e2a=pd.read_csv(S5E/"e2a_ablation_summary_by_dataset.csv"); f1=pd.read_csv(S6E/"f1_cone_vs_stageC_summary.csv"); f2=pd.read_csv(S6E/"f2_sensitivity_summary.csv")
    fig=plt.figure(figsize=(14.4,4.5)); gs=fig.add_gridspec(1,4,width_ratios=[1.0,1.0,.62,.62],wspace=.42); axes=[fig.add_subplot(gs[0,i]) for i in range(4)]; fig.subplots_adjust(left=.065,right=.985,bottom=.25,top=.80)
    ax=axes[0]; sub=e2a[e2a["dataset_group"]=="GSE90063_12"].set_index("arm"); order=["Full_v6_Singular_M1","Full_PD_ICM_M1","Abl_No_ICM","Abl_Naive_IID_Val","Abl_No_EB_SNR","Abl_ReLU_Clip_NoKKT"]; labels=["Full\n(v6)","Full\n(PD)","- ICM","- V-LOSO\n(i.i.d.)","- EB-SNR","- KKT\n(ReLU)"]; vals=[float(sub.loc[a,"cosine_logfc"]) for a in order]; cols=[PAL["blue"],PAL["sky"],PAL["green"],PAL["orange"],PAL["purple"],PAL["vermilion"]]; bars=ax.bar(np.arange(len(vals)),vals,color=cols,edgecolor="#333333",linewidth=.35,width=.56)
    for b,v in zip(bars,vals): ax.text(b.get_x()+b.get_width()/2,v+.003,f"{v:.4f}",ha="center",va="bottom",fontsize=7.1)
    ax.set_ylim(.55,.745); ax.set_xticks(np.arange(len(vals)),labels); ax.tick_params(axis="x",labelsize=7.0); ax.set_ylabel("GSE90063 cosine similarity"); ax.set_title("Component pruning and KKT necessity",loc="left"); panel_label(ax,"a")
    ax=axes[1]; ds=["GSE90063_12","GSE211862_12","ALL_24"]; x=np.arange(3); width=.24; specs=[("StageC_Arm1","BaiZe original",PAL["orange"],"//"),("StageC_M1","Stage C M1",PAL["sky"],".."),("M1_Cone_Sobol_EB_ICM","Cone-Sobol M1",PAL["blue"],"xx")]
    for i,(arm,label,color,hatch) in enumerate(specs):
        vals=[float(f1[(f1["dataset"]==d)&(f1["arm"]==arm)]["cosine_logfc"].iloc[0]) for d in ds]; bars=ax.bar(x+(i-1)*width,vals,width=width,color=color,edgecolor="#333333",linewidth=.35,hatch=hatch,label=label)
        for b,v in zip(bars,vals): ax.text(b.get_x()+b.get_width()/2,v+.012,f"{v:.3f}",ha="center",va="bottom",fontsize=7)
    ax.set_ylim(0,.90); ax.set_xticks(x,["GSE90063\n12 dirs","GSE211862\n12 dirs","combined\n24 dirs"]); ax.set_ylabel("Official PC100 cosine similarity"); ax.set_title("Proposition 4 cone deconvolution",loc="left"); ax.legend(fontsize=7,loc="upper left",bbox_to_anchor=(0,1.02)); panel_label(ax,"b")
    fgp=f2[f2["sweep"]=="factor_gp_rank"].groupby("param",as_index=False)[["mmd_pca","elapsed_sec"]].mean(); ax=axes[2]; ax.plot(fgp["param"],fgp["mmd_pca"],marker="o",color=PAL["green"],lw=1.8,markersize=4.5); ax.set_xlabel("rank k"); ax.set_ylabel("PC100 MMD",color=PAL["green"]); ax.tick_params(axis="y",labelcolor=PAL["green"]); ax.set_ylim(1.48,1.75); ax.set_title("MMD",loc="left"); panel_label(ax,"c")
    ax=axes[3]; ax.plot(fgp["param"],fgp["elapsed_sec"],marker="s",color=PAL["blue"],lw=1.8,ls="--",markersize=4.5); ax.set_xlabel("rank k"); ax.set_ylabel("runtime (s/fold)",color=PAL["blue"]); ax.tick_params(axis="y",labelcolor=PAL["blue"]); ax.set_ylim(.16,.32); ax.set_title("CPU wall-clock",loc="left"); fig.text(.735,.955,"c | Rank sensitivity and sub-second 0-GPU runtime",ha="center",va="top",fontsize=10.2,fontweight="bold"); save_figure(fig,"fig3_ablation_and_rebuttal")

def fig4_bio_interpretability():
    e3_sum=json.loads((S5E/"e3_summary.json").read_text(encoding="utf-8")); e3_case=pd.read_csv(S5E/"e3_gene_case_studies.csv")
    fig,axes=plt.subplots(1,2,figsize=(14.0,4.8),gridspec_kw={"width_ratios":[.9,1.5],"wspace":.34}); fig.subplots_adjust(left=.075,right=.78,bottom=.23,top=.80)
    ax=axes[0]; eb=pd.DataFrame(e3_sum["eb_snr_validation_by_dataset"]).set_index("dataset"); ds=["GSE211862","Norman19_Reverse","GSE90063"]; labels=["GSE211862\nmouse OE","Norman19\nhuman K562","GSE90063\nmouse KO"]; x=np.arange(3); width=.32; b1=ax.bar(x-width/2,[eb.loc[d,"auroc_top50_deg"] for d in ds],width=width,color=PAL["blue"],edgecolor="#333333",linewidth=.35,hatch="xx",label="top-50 DEG AUROC"); b2=ax.bar(x+width/2,[eb.loc[d,"auroc_top100_deg"] for d in ds],width=width,color=PAL["sky"],edgecolor="#333333",linewidth=.35,hatch="..",label="top-100 DEG AUROC"); ax.axhline(.5,color=PAL["grey"],ls="--",lw=1,label="random chance 0.50")
    for b in list(b1)+list(b2): ax.text(b.get_x()+b.get_width()/2,b.get_height()+.012,f"{b.get_height():.3f}",ha="center",va="bottom",fontsize=7.6)
    ax.set_ylim(.4,.98); ax.set_xticks(x,labels); ax.set_ylabel("DEG detection AUROC"); ax.set_title("Visible-only EB-SNR predicts held-out DEGs",loc="left"); ax.legend(fontsize=7.2,loc="upper left",bbox_to_anchor=(0,1.02)); panel_label(ax,"a")
    ax=axes[1]; myo=e3_case[e3_case["target_gene"]=="Myod1"]; hi=myo[myo["group"]=="Top20_Preserved_HighSNR"].head(8); lo=myo[myo["group"]=="Top20_Suppressed_LowSNR"].head(4); comb=pd.concat([hi,lo],ignore_index=True); y=np.arange(len(comb)); h=.25; ax.axhspan(-.5,7.5,color="#EEF6FB",alpha=.45,zorder=0); ax.axhspan(7.5,len(comb)-.5,color="#FFF5F0",alpha=.45,zorder=0); ax.barh(y-h,comb["true_logfc"],height=h,color=PAL["black"],alpha=.85,edgecolor="white",label="true held-out logFC"); ax.barh(y,comb["pred_logfc_ours"],height=h,color=PAL["blue"],hatch="xx",edgecolor="#333333",linewidth=.35,label="ours, Sobol-EB-ICM"); ax.barh(y+h,comb["pred_logfc_arm1"],height=h,color=PAL["yellow"],hatch="//",edgecolor="#333333",linewidth=.35,label="BaiZe original"); ax.axhline(7.5,color=PAL["vermilion"],ls=":",lw=1.3); ax.axvline(0,color="#444444",lw=.7); ax.set_xlim(-1.95,3.25); ax.set_yticks(y,[f"{r['gene_symbol']} (s_g={r['eb_snr_weight_sg']:.2f})" for _,r in comb.iterrows()]); ax.invert_yaxis(); ax.set_xlabel("Perturbation log2 fold change | Myod1 held-out target"); ax.set_title("Myod1 | preserved program versus suppressed noise",loc="left"); ax.text(.02,.78,"preserved high-SNR\nmuscle markers\n(s_g > 0.99)",transform=ax.transAxes,fontsize=7.3,color=PAL["blue"],fontweight="bold",bbox=dict(boxstyle="round,pad=.25",fc="#F0F7FC",ec=PAL["blue"],lw=.7)); ax.text(.02,.08,"suppressed low-SNR\ntechnical noise\n(s_g < 0.18)",transform=ax.transAxes,fontsize=7.3,color=PAL["vermilion"],fontweight="bold",bbox=dict(boxstyle="round,pad=.25",fc="#FFF5F0",ec=PAL["vermilion"],lw=.7)); ax.legend(fontsize=7,loc="upper left",bbox_to_anchor=(1.02,.95),frameon=True,facecolor="white",framealpha=.95,edgecolor="#DDDDDD"); panel_label(ax,"b"); save_figure(fig,"fig4_bio_interpretability")

if __name__=="__main__":
    fig0_method_architecture(); fig2_benchmarks_and_pareto(); fig3_ablation_and_rebuttal()
    print("WROTE", sorted(p.name for p in OUT.iterdir() if p.is_file()))










