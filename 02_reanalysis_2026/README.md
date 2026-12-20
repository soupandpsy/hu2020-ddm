# 第二部分 · 刺激编码再分析

Hu 等人（2020）正式实验的 Matching 任务中，好／坏 × 自我／他人这四种形状条件是否具有不同的决策起点？条件起点能否提高对同一批被试新试次的预测精度？

## 当前模型与数据

[第二部分 Notebook](scripts/02_static_v_dc.ipynb) 读取[第一部分的建模表](../01_reproduction_2020/data/derived/matching_hddm.csv)。正确选项 stim 与实际按键 response 均用 1 表示 Match，0 表示 Mismatch。保留有效的正确与错误作答。每人按八种试次条件分层留出约 20%，随机种子为 2026。

| 每人参数 | M1 | M2 |
| --- | --- | --- |
| 漂移系数 | 8，匹配状态 × 形状 | 8，匹配状态 × 形状 |
| 起点 z | 1 | 4，按形状 |
| 非决策时间 t | 4，按形状 | 4，按形状 |
| 边界间距 a | 1 | 1 |

朝 Match 为正。以 v_match 和 v_mismatch_signed 表示两种实际刺激的有符号漂移率，二者之差的一半为 v_sensitivity，之和的一半为 dc。自我条件的差值满足 delta_v_match = delta_v_sensitivity + delta_dc。两种刺激的难度差也影响 dc。参数表同时给出 Self、Other 各自的效价差及其交互，t 的比较以毫秒计。

## 实测行为与预测

[四面板图](outputs/ndt_by_shape/observed_crf_caf.pdf) · [平衡 CRF 和 CAF](outputs/ndt_by_shape/observed_crf_caf.csv) · [分刺激比例](outputs/ndt_by_shape/observed_crf_caf_by_stimulus.csv) · [差值和区间](outputs/ndt_by_shape/observed_crf_caf_contrasts.csv)

42 人的 19,599 个拟合试次在被试、形状和刺激内分四组。最快一组中，Good-self 相对 Bad-self 的命中率高 16.70 个百分点，误报率高 8.35 个百分点。两类刺激等权时，选择 Match 的比例高 12.52 个百分点，逐点 95% 配对 Bootstrap 区间为 [8.04, 16.81]。重抽 10,000 次，未校正多重比较。这些差值不能单独识别偏差来源。

- 第 5.1 节设 run_recovery = True 可单独检验五种已知效应情境。先运行第 1 至 3 节的定义，再运行第 5.1 节。默认关闭，每种情境 20 次独立重复合计 200 次四链拟合，适合初步检查。模型恢复按 DIC 比较起点结构，另报诊断合格数、参数偏差、绝对误差、覆盖率及零效应误报率。
- 第 5.5 节在同一组 M2 个人后验内逐项改变参数，显示相对共同参考曲线的差值。第 6 节用完整模型预测其余 4,929 个试次。
- 两个模型各 4 条链，每链 10,000 次，舍弃前 1,000 次。按模型和链保存到 outputs/ndt_by_shape/chains/4t_v1。复算时在原容器路径设置 reuse_chains = True。检查参数与差值的秩标准化分链 R̂、主体和尾部 ESS、MCSE 及轨迹。逐链 DIC 报告均值和范围，每链 125 组抽样共同计算节点级 PPC-MSE。

## 运行

从**仓库根目录**在 PowerShell 运行以下命令。容器会同时读到第一部分的 [Matching 试次表](../01_reproduction_2020/data/derived/matching_hddm.csv)，并将结果写入本部分的 [outputs/ndt_by_shape/](outputs/ndt_by_shape/)。

```powershell
docker run --rm --mount "type=bind,source=$($PWD.Path),target=/work" `
  --workdir /work/02_reanalysis_2026/scripts --env CUDA_VISIBLE_DEVICES=-1 `
  hcp4715/hddm:1.0.1 jupyter nbconvert --to notebook --execute --inplace `
  --ExecutePreprocessor.kernel_name=python3 --ExecutePreprocessor.timeout=-1 02_static_v_dc.ipynb
```

## 历史结果 · 每人 8 个 t

以下数值和输出来自[早期执行版本](https://github.com/soupandpsy/hu2020-ddm/blob/322942d515d3f36b537da56b26cffe193b3e6c4b/02_reanalysis_2026/scripts/02_static_v_dc.ipynb)。四个 t 的新版尚未正式拟合。

M2 中，Good-self 和 Bad-self 的组层起点均值分别为 0.5845 和 0.5390，二者的后验差值为 0.0455，95% 可信区间为 [0.0201, 0.0710]。Good-self 的起点更靠近 Match 边界。[四条件起点图](outputs/z_by_condition.pdf) · [自我条件差值图](outputs/z_self_contrast.pdf) · [后验表](outputs/z_posterior.csv)

| 指标（越低越好） | M1 | M2 |
| --- | ---: | ---: |
| 拟合试次 DIC | −2821.88 | −3040.34 |
| 拟合试次 PPC-MSE | 0.004987 | 0.005074 |
| 留出选择比例平均绝对误差（百分点） | 3.24 | 3.34 |
| 留出反应时分位数平均绝对误差（ms） | 87.68 | 89.04 |

DIC 支持 M2。就这次留出预测而言，M1 的两项误差均略低。DIC 和 PPC-MSE 使用各模型的第一条拟合链。PPC-MSE 在同一被试、同一试次条件内比较模拟与实测的 Match 选择率，再对模拟抽样及观测节点取平均。[拟合比较表](outputs/fit_model_comparison.csv) · [留出比较表](outputs/heldout_prediction.csv)

| 检查 | 图表 |
| --- | --- |
| 参数恢复与采样 | [模拟起点恢复](outputs/z_recovery.csv) · [链轨迹](outputs/trace_diagnostics.pdf) · [R̂](outputs/rhat.csv) |
| 漂移率与留出预测 | [漂移率后验](outputs/matching_drift_posterior.pdf) · [观测与预测反应时密度](outputs/heldout_rt_density.pdf) · [各条件预测区间](outputs/heldout_ppc.csv) · [选择比例](outputs/heldout_choice_proportions.csv) · [反应时分位数](outputs/heldout_rt_quantiles.csv) |
