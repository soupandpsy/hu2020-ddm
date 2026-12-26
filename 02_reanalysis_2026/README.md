# 第二部分　形状的身份和效价如何影响匹配判断？

[分析 Notebook](scripts/02_static_v_dc.ipynb) 研究 Hu 等人（2020）正式实验中的匹配任务。每名被试在四种形状上的决策起点是否相同？允许起点随形状变化，能否改善对同一被试新试次的预测？

**主要结果**　Good-self 的起点比 Bad-self 更靠近 Match 边界，刺激敏感度和漂移偏移也更高。允许起点随形状变化后，M2 的 DIC 较低，但本次留出预测的误差未降低。

## 数据与选择曲线

[第一部分的建模表](../01_reproduction_2020/data/derived/matching_hddm.csv) 共 42 人、24,528 个有效试次，包括正确和错误作答。`stim` 表示实际匹配状态，`response` 表示被试选择。两者都用 1 表示 Match，0 表示 Mismatch。每名被试在每种形状与匹配状态内留出约 20% 试次，随机种子为 2026。两模型共用 19,599 个拟合试次和 4,929 个留出试次。

### 总体条件反应函数（CRF）

[第 1.1 节的选择曲线](outputs/ndt_by_shape/crf_simulation_observed.pdf)横轴按不同试次的反应时从快到慢分为四组，纵轴为选择 Match 的比例。黑点是合并所有形状的实测值。四条线用拟合集中匹配和不匹配刺激的实际比例加权，分别划分四分位组。预测均设边界间距 a = 1、刺激敏感度 v = 1、非决策时间 t = 0.28 秒。下表的 z、dc 是拟合前的预设值。

| 情境 | z | dc | 最快组 | 最慢组 |
| --- | ---: | ---: | ---: | ---: |
| 中性参考 | 0.50 | 0.00 | 50.1% | 50.1% |
| 仅起点偏移 | 0.60 | 0.00 | 78.4% | 48.0% |
| 仅漂移偏移 | 0.50 | 0.30 | 57.1% | 54.3% |
| 起点和漂移同时偏移 | 0.60 | 0.30 | 83.5% | 52.3% |
| 实测 | — | — | 67.7% | 42.8% |

起点 z 决定每个试次从哪里开始积累，初始优势通常在快反应中更明显。漂移偏移 dc 在积累期间持续改变平均漂移率。两者同时改变时，选择曲线也会下降。实测最快组和最慢组中，实际匹配的刺激分别占 64.6% 和 41.4%，因此总体趋势也受刺激构成影响。

[四种前向预测](outputs/ndt_by_shape/matching_crf_forward.csv) · [实测选择率与刺激比例](outputs/ndt_by_shape/observed_crf_pooled.csv)

### 按形状比较选择率和正确率

第 1.1.3 节在每名被试的每种形状、每类刺激内分别按反应时分四组。对两类刺激和被试依次等权平均，得到条件反应函数（CRF）与条件正确率函数（CAF）。最快组中，Good-self 相对 Bad-self 的命中率高 16.70 个百分点，误报率高 8.35 个百分点。两类刺激等权时，选择 Match 的比例高 12.52 个百分点，95% 配对 Bootstrap 区间为 [8.04, 16.81]。以被试为单位重抽 10,000 次，区间按各点计算，未校正多重比较。

[平衡 CRF 和 CAF](outputs/ndt_by_shape/observed_crf_caf.csv) · [分刺激比例](outputs/ndt_by_shape/observed_crf_caf_by_stimulus.csv) · [差值和区间](outputs/ndt_by_shape/observed_crf_caf_contrasts.csv)

## 两个模型如何估计决策参数

第 2 节使用 `HDDMStimCoding`。上边界代表 Match，下边界代表 Mismatch。每次从 az 开始积累，反应时为决策时间与非决策时间之和。两个模型均按四种形状估计 t，同一形状的两种匹配状态共用一个 t。

| 每名被试的参数 | M1 共享起点 | M2 条件起点 |
| --- | --- | --- |
| 漂移系数 | 8 个，形状 × 匹配状态 | 8 个，形状 × 匹配状态 |
| 边界间距 a | 1 个 | 1 个 |
| 非决策时间 t | 4 个 | 4 个 |
| 相对起点 z | 1 个 | 4 个 |
| 合计 | 14 个 | 17 个 |

`split_param="v"` 将不匹配刺激的漂移系数取负，使正方向统一指向 Match。对每种形状，以 `v_match` 和 `v_mismatch_signed` 代表两类刺激的有符号漂移率。在每次后验抽样中，二者之差的一半为刺激敏感度，二者之和的一半为漂移偏移 dc。`drift_criterion=False` 表示模型未额外估计独立的 dc 参数。两类刺激的难度差也可能影响 dc。

第 3 节另用五种预设情境说明 Good-self 的单项参数变化如何影响选择。该分析仅改变 Good-self，区别于第 1 节对所有形状使用共同参数的四种情境。[预设参数选择率](outputs/ndt_by_shape/forward_crf_levels.csv) · [理论效价差](outputs/ndt_by_shape/forward_crf.csv)

## 正式拟合结果

M1 与 M2 各运行 4 条独立链，每链抽样 10,000 次，舍弃前 1,000 次。每个模型保留 36,000 次后验抽样。两模型最高 R̂ 分别为 1.00071 和 1.00071，全部诊断项的主体 ESS 最低为 6,308，尾部 ESS 最低为 11,426。[采样诊断](outputs/ndt_by_shape/mcmc_diagnostics.csv) · [链轨迹](outputs/ndt_by_shape/trace_diagnostics.pdf)

### 四种形状的参数与效价差

表中为组层差值的后验均值和 95% 等尾可信区间。交互项为自我条件的效价差减去他人条件的效价差。

| 参数 | Good-self − Bad-self | 身份 × 效价 |
| --- | ---: | ---: |
| 相对起点 z | 0.0398 [0.0145, 0.0652] | 0.0076 [−0.0281, 0.0432] |
| 刺激敏感度 v | 0.405 [0.189, 0.619] | 0.584 [0.280, 0.885] |
| 漂移偏移 dc | 0.287 [0.059, 0.515] | 0.236 [−0.081, 0.551] |
| 非决策时间 t（ms） | −24.57 [−76.18, 26.98] | 13.86 [−59.22, 87.17] |

Good-self 与 Bad-self 的组层起点分别为 0.5875 和 0.5477。两者的漂移偏移差为正，但单独看 Good-self，dc 的 95% 可信区间 [−0.035, 0.290] 包含 0。刺激敏感度的身份与效价交互区间高于 0，起点和漂移偏移的交互区间均包含 0。

[参数及区间图](outputs/ndt_by_shape/parameter_posterior_by_shape.pdf) · [各条件估计](outputs/ndt_by_shape/parameter_posterior_by_shape.csv) · [配对差值与交互](outputs/ndt_by_shape/parameter_contrasts_by_shape.csv) · [起点后验](outputs/ndt_by_shape/z_posterior.csv)

M2 中，Good-self 相对 Bad-self 的匹配漂移率差 0.6926 等于刺激敏感度差 0.4051 加漂移偏移差 0.2875。[各形状匹配漂移率](outputs/ndt_by_shape/matching_drift_by_shape.csv) · [自我条件的匹配漂移率差](outputs/ndt_by_shape/matching_drift_self_contrast.csv)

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

每个模型从四条链各抽取 25 组参数，共模拟 100 份留出数据。16 种形状、实际匹配状态与按键组合中，两个模型均高估了 P90。由于两模型均未显式处理截止时间，这一现象不能单独确定慢反应误差的来源。

[留出选择率](outputs/ndt_by_shape/heldout_choice_proportions.csv) · [RT 分位数](outputs/ndt_by_shape/heldout_rt_quantiles.csv) · [预测区间](outputs/ndt_by_shape/heldout_ppc.csv) · [留出 CRF](outputs/ndt_by_shape/heldout_crf.csv) · [分刺激差值](outputs/ndt_by_shape/heldout_crf_contrasts.csv)

### 拟合后的条件反应函数

第 6.4 至 6.6 节比较积极自我与消极自我的匹配选择率差。最快组的留出实测差为 12.80 个百分点，M1 和 M2 的预测中位数分别为 3.24 和 6.25 个百分点。单参数模拟沿用 M2 的 100 组个人后验抽样。主图分别展示相对起始点 z 和漂移准则 dc 的条件差异。分刺激图另列基础漂移率 v 的模拟结果，三项结果均保存在 CSV 中。

[完整模型预测与单参数模拟](outputs/ndt_by_shape/posterior_crf_self.pdf) · [命中率与误报率](outputs/ndt_by_shape/posterior_crf_self_by_stimulus.pdf) · [留出预测差值](outputs/ndt_by_shape/heldout_crf_self.csv) · [单参数模拟差值](outputs/ndt_by_shape/m2_crf_self_by_parameter.csv)

### 参数与模型恢复

附录 A 的独立恢复实验默认关闭，本次未运行。五种情境各重复 20 次，每次分别拟合 M1 和 M2，共 200 次四链拟合。模型恢复检验起点结构，参数恢复检验各组层差值。需要运行此实验时，将 `run_recovery` 设为 `True`。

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
