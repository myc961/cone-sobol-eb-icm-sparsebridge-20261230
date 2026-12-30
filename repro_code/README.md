# Stage7 reproducibility code

该目录是 Stage7 的独立 CPU 复现入口。代码只读取 `zero10_20261208/data`
中的冻结折叠，以及 Stage6 的 `integrity_audit_manifest_final.json`，不会修改
Stage1–Stage6 历史目录，也不会启动 GPU 训练。

## 文件映射

| 文件 | 内容 |
| --- | --- |
| `cone_sobol_eb_icm.py` | Theorem 2 的 Sobol 主效应/交互设计、联合 FISTA、EB-SNR、ICM 和非负锥输运 |
| `kkt_transport.py` | Theorem 3 的 50 步 float64 精确 KKT 投影 |
| `paradigms.py` | M1 残差扩散桥、M2 因子协方差 GP、M3 零膨胀 Hurdle Copula 的 CPU 参考实现 |
| `run_repro_smoke.py` | 每个数据集一个折叠的纯 CPU 烟测、断言和 Stage6 SHA256 核验 |
| `smoke_report.json` | 烟测生成的报告，运行后出现 |

## 依赖

Python 3.10 或更高版本、NumPy。解释器使用
`E:\virtual organ\工作文件_20260927\GPerturb_GSE261283_20261017\.venv_gpu\Scripts\python.exe`。
脚本自身将 `CUDA_VISIBLE_DEVICES=-1` 写入进程环境。烟测不会读取隐藏测试答案，
也不会写入历史阶段目录。

## 一键命令

在本目录执行 PowerShell 命令

```powershell
$env:CUDA_VISIBLE_DEVICES='-1'
& 'E:\virtual organ\工作文件_20260927\GPerturb_GSE261283_20261017\.venv_gpu\Scripts\python.exe' .\run_repro_smoke.py
```

也可以显式指定折叠

```powershell
& 'E:\virtual organ\工作文件_20260927\GPerturb_GSE261283_20261017\.venv_gpu\Scripts\python.exe' .\run_repro_smoke.py `
  --fold panel1__GSE90063_Stat3 --fold panel1__GSE211862_Myod1
```

烟测会断言 `switch_off_max_diff < 1e-6`、`neg_entries == 0`、
`max_mean_drift < 1e-6` 和 `audit_denied_count == 0`。SHA256 核验逐项报告
manifest 中的 18 份产物。若冻结产物的当前字节或哈希与 manifest 不同，报告会将其
列入 `mismatches`，不会填补或重写结果。

## 证据边界

这里的三个范式是可审计的 NumPy 参考实现，用于代码路径和不变量烟测。烟测不等于
重新训练，也不产生新的性能结论。Stage6 manifest 中已存在的哈希不匹配会原样保留，
需由项目负责人决定是否重新生成 manifest。
