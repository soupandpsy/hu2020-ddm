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

[平衡 CRF 和 CAF](outputs/ndt_by_shape/observed_crf_caf.csv) · [分刺激比例](outputs/ndt_by_shape/observed_crf_caf_by_stimulus.csv) · [差值和区间](outputs/ndt_by_shape/observed_crf_caf_contrasts.csv)

42 人的 19,599 个拟合试次在被试、形状和刺激内分四组。最快一组中，Good-self 相对 Bad-self 的命中率高 16.70 个百分点，误报率高 8.35 个百分点。两类刺激等权时，选择 Match 的比例高 12.52 个百分点，逐点 95% 配对 Bootstrap 区间为 [8.04, 16.81]。重抽 10,000 次，未校正多重比较。这些差值不能单独识别偏差来源。

## 正式拟合结果 · 每人 4 个 t

M1 与 M2 各运行 4 条独立链，每链抽样 10,000 次，舍弃前 1,000 次。每个模型保留 36,000 次后验抽样。两模型最高 R̂ 分别为 1.00071 和 1.00071，全部诊断项的主体 ESS 最低为 6,308，尾部 ESS 最低为 11,426。[采样诊断](outputs/ndt_by_shape/mcmc_diagnostics.csv) · [链轨迹](outputs/ndt_by_shape/trace_diagnostics.pdf)

### M2 参数差异

表中为组层差值的后验均值和 95% 等尾可信区间。交互项为自我条件的效价差减去他人条件的效价差。

| 参数 | Good-self − Bad-self | 身份 × 效价 |
| --- | ---: | ---: |
| 相对起点 z | 0.0398 [0.0145, 0.0652] | 0.0076 [−0.0281, 0.0432] |
| 刺激敏感度 v | 0.405 [0.189, 0.619] | 0.584 [0.280, 0.885] |
| 漂移偏移 dc | 0.287 [0.059, 0.515] | 0.236 [−0.081, 0.551] |
| 非决策时间 t（ms） | −24.57 [−76.18, 26.98] | 13.86 [−59.22, 87.17] |

Good-self 和 Bad-self 的组层起点分别为 0.5875 和 0.5477。两者的起点差为正，起点的身份与效价交互区间包含零。刺激敏感度的交互区间高于零。dc 由两类刺激的漂移率换算得到，也可能反映刺激难度差异。

[参数及区间图](outputs/ndt_by_shape/parameter_posterior_by_shape.pdf) · [各条件估计](outputs/ndt_by_shape/parameter_posterior_by_shape.csv) · [配对差值与交互](outputs/ndt_by_shape/parameter_contrasts_by_shape.csv) · [起点后验](outputs/ndt_by_shape/z_posterior.csv)

### 条件反应函数

- [Good-self 与 Bad-self 的实测及模拟选择率差](outputs/ndt_by_shape/single_parameter_crf_contrasts.pdf)按反应时从快到慢分为四组。左列为命中率差，右列为误报率差。上排为实测差及逐点 95% 配对 Bootstrap 区间。下排为 M2 中分别改变 z、v、dc 的模拟差及逐点 95% 模拟区间。三项效应不能相加。[模拟差值表](outputs/ndt_by_shape/single_parameter_crf_contrasts.csv)
- 理论预测保留[预设参数的选择率](outputs/ndt_by_shape/forward_crf_levels.csv)和[理论效价差](outputs/ndt_by_shape/forward_crf.csv)。四种形状的单参数模拟分别保存[分刺激结果](outputs/ndt_by_shape/single_parameter_crf.csv)和[合并结果](outputs/ndt_by_shape/single_parameter_crf_pooled.csv)。
- [留出 CRF 表](outputs/ndt_by_shape/heldout_crf.csv)按形状和反应时分位组列出 4,929 个留出试次的实测选择比例、预测中位数和 95% 预测区间。[分刺激差值表](outputs/ndt_by_shape/heldout_crf_contrasts.csv)

### 拟合与留出预测

| 指标 | M1 | M2 |
| --- | ---: | ---: |
| 拟合试次 DIC（四链均值） | −365.43 | −532.32 |
| 拟合试次 PPC-MSE | 0.005170 | 0.005252 |
| 留出选择率 MAE（百分点） | 3.67 | 3.77 |
| 留出 RT 分位数 MAE（ms） | 110.80 | 110.92 |
| 留出 RT 第 90 百分位 MAE（ms） | 241.90 | 244.30 |

M2 的平均 DIC 较低。M1 的节点级 PPC-MSE 和本次留出划分的三项 MAE 略低。这些预测误差差值仅描述本次留出划分。两模型均未显式建模作答截止时间。

[分链评分](outputs/ndt_by_shape/fit_model_comparison_by_chain.csv) · [拟合指标](outputs/ndt_by_shape/fit_model_comparison.csv) · [留出误差](outputs/ndt_by_shape/heldout_prediction.csv) · [分条件 P90 预测误差](outputs/ndt_by_shape/heldout_p90_signed_error.csv)

[八条件联合密度](outputs/ndt_by_shape/heldout_rt_density_by_condition.pdf)采用 10 毫秒分箱，横轴显示 0–2 秒。密度和预测误差均使用完整反应时范围计算。

### 参数与模型恢复

第 5.1 节的独立恢复实验默认关闭，本次未运行。五种情境各重复 20 次，每次分别拟合 M1 和 M2，共 200 次四链拟合。模型恢复检验起点结构，参数恢复检验各组层差值。运行时将 `run_recovery` 设为 `True`。

## 运行

模型及抽样数据库保存在 `outputs/ndt_by_shape/chains/4t_v1/`。已有完整链时，在相同容器路径下设置 `reuse_chains = True` 可重新生成诊断及后验预测。默认设置将重新拟合。

从**仓库根目录**在 PowerShell 运行以下命令。容器会同时读到第一部分的 [Matching 试次表](../01_reproduction_2020/data/derived/matching_hddm.csv)，并将结果写入本部分的 [outputs/ndt_by_shape/](outputs/ndt_by_shape/)。

```powershell
docker run --rm --mount "type=bind,source=$($PWD.Path),target=/work" `
  --workdir /work/02_reanalysis_2026/scripts --env CUDA_VISIBLE_DEVICES=-1 `
  hcp4715/hddm:1.0.1 jupyter nbconvert --to notebook --execute --inplace `
  --ExecutePreprocessor.kernel_name=python3 --ExecutePreprocessor.timeout=-1 02_static_v_dc.ipynb
```

## 历史结果 · 每人 8 个 t

以下数值和输出来自[早期执行版本](https://github.com/soupandpsy/hu2020-ddm/blob/322942d515d3f36b537da56b26cffe193b3e6c4b/02_reanalysis_2026/scripts/02_static_v_dc.ipynb)。与上文的四个 t 模型使用不同的非决策时间设定。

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
