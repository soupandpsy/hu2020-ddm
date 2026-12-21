# 第三部分 · 证据跳跃与边界收缩

两条路线分别检验，在个人作答窗口内，改变证据增量分布或允许边界收缩能否改善预测。均使用[第二部分 M2](../02_reanalysis_2026/scripts/02_static_v_dc.ipynb)的条件结构。每人有八个漂移系数，四个起点，四个非决策时间和一个初始边界参数。同一形状的匹配与不匹配共用起点和非决策时间。

从 scripts 目录运行，读取第一部分的 [Matching 建模表](../01_reproduction_2020/data/derived/matching_hddm.csv)和[原始按键记录](../01_reproduction_2020/data/raw/MS_rep_matchingTask_raw.csv)。42 名被试共 19,599 个拟合试次和 4,929 个留出试次。超时记录仅用于估计个人截止时间。

## 路线一 · Gaussian 与 Lévy

[BayesFlow Notebook](scripts/03_levy_flight_bayesflow.ipynb) · [模拟器数值检查](outputs/levy/individual_window_ndt_by_shape/simulator_validation.csv)

每名被试独立推断。结果表中的样本平均按被试等权计算。用两种真实截止时间、两种刺激核对 Wiener 参照、接近 2 的 α 和不同步长。每组模拟 4,096 次。原步长下 Gaussian 对参照的 P90 最大绝对差为 12.53 ms，α = 1.55 对半步长的 P90 最大绝对差为 20.76 ms。差异中包含模拟波动，尚不能据此确认所有参数下的步长精度。

正式训练使用 BayesFlow 2.1、Keras 和 JAX，30 轮，每轮 500 批，每批 32 人。训练目录 outputs/levy/individual_window_ndt_by_shape 记录参数顺序、预算、步长和个人试次设计。只复用设置一致的模拟数据和检查点。检查独立模拟的恢复误差、真值秩、区间覆盖率、起点与漂移偏移的混淆及模型识别。

## 路线二 · Fixed 与 Collapsing

[HSSM Notebook](scripts/03_collapsing_boundary_hssm.ipynb) · [似然数值检查](outputs/collapsing/m2_centered_ndt_shape/likelihood_validation.csv)

HSSM、JAX 和 NumPyro 拟合层级模型，a 表示初始半间距。每个模型四条链，每链预热 1,500 次，保留 1,000 次抽样。抽样目录为 outputs/collapsing/m2_centered_ndt_shape。第 3.1 节检查固定边界极限、单边首达关系、总概率和窗口积分、边缘参数及梯度。第 8 节的恢复实验默认关闭。开启 run_recovery 后，每次重复拟合固定、弱、中、强四种情境下的两个候选模型。单次重复只供流程检查。

留出密度为零时保留原试次和分数，逐项记录 RT 不超过非决策时间、边界已闭合及其他非有限值的次数。按每链四分之一、一半及全部抽样检查预测积分。模型选择需结合诊断和留出表现，正角度先验下不能用角度大于零的后验概率证明收缩。

## 比较与输出

- 共用四条件参数表、两种身份内的效价差与交互、留出 CRF、Match 选择率、P90 和 10 ms 联合密度图。第二部分汇总了[实测 CRF 与 CAF](../02_reanalysis_2026/outputs/ndt_by_shape/observed_crf_caf.csv)及[实测与模拟选择率差](../02_reanalysis_2026/outputs/ndt_by_shape/single_parameter_crf_contrasts.pdf)。两条路线的 heldout_predictions.csv.gz 均记录建模表行号 trial_id（从 0 开始）、被试、模型、抽样位置、刺激、选择和秒数。HSSM 保留链号。
- 固定相同后验参数，比较预测时有无作答窗口的误差，再看各路线内的模型改善。第一步没有重新拟合无窗口模型。路线一的窗口分析取被试内各条件的 P90，路线二按刺激和按键汇总 P90，二者的误差不能直接相减。
- 路线一用模拟样本核密度估计计算 LPD，路线二直接对窗口条件密度做后验积分。两种数值方法及估计层次不同，仅比较各路线内部的预测。当前尚无四个 t 版本的正式模型结果。

## 历史结果 · 每人 8 个 t

下文均对应早期模型，旧权重和后验不能用于当前版本。

### 路线一 · 固定边界下的 Gaussian 与 Lévy

两模型采用相同的固定边界和条件起点，改变证据每一步的随机增量分布。Gaussian 固定稳定性参数 α = 2，Lévy 为每名被试估计一个跨条件共享的 α，允许证据向任一方向出现较大跳跃。BayesFlow 在模拟数据上训练网络，再对真实被试逐人估计参数和模型概率。[已执行 Notebook](https://github.com/soupandpsy/hu2020-ddm/blob/322942d515d3f36b537da56b26cffe193b3e6c4b/03_alternative_mechanisms/scripts/03_levy_flight_bayesflow.ipynb) · [Liss 等人（2026）](https://doi.org/10.1016/j.cogpsych.2026.101836)

| 留出指标 | Gaussian | Lévy |
| --- | ---: | ---: |
| 每试次平均联合对数预测密度 | −0.136 | 0.081 |
| 反应时第 90 百分位数平均绝对误差（ms） | 96.28 | 85.73 |
| Match 选择率平均绝对误差（百分点） | 6.76 | 4.24 |

Lévy 的总体留出评分更高，逐人比较时有 19/42 人的评分更高。模拟数据中，个体 α 的恢复误差为 0.1990，先验均值基准为 0.1987。128 个由 Gaussian 生成的模拟个体中有 63 个被判为 Lévy。总体预测改善与个体参数识别可分别从以下结果核查。

- **预测**　[总体联合评分](outputs/levy/individual_window_recovery_optimization/heldout_joint_lpd.csv) · [逐人评分](outputs/levy/individual_window_recovery_optimization/heldout_joint_lpd_by_subject.csv) · [预测误差](outputs/levy/individual_window_recovery_optimization/heldout_errors.csv) · [选择与反应时联合密度图](outputs/levy/individual_window_recovery_optimization/heldout_rt_choice_density.pdf) · [慢反应与选择率图](outputs/levy/individual_window_recovery_optimization/heldout_slow_rt_and_choice.pdf)
- **恢复与训练**　[模型恢复](outputs/levy/individual_window_recovery_optimization/model_recovery.csv) · [参数恢复](outputs/levy/individual_window_recovery_optimization/parameter_recovery.csv) · [参数恢复图](outputs/levy/individual_window_recovery_optimization/parameter_recovery.pdf) · [两档训练预算的配对比较](outputs/levy/individual_window_recovery_optimization/parameter_recovery_budget_comparison.csv) · [训练损失图](outputs/levy/individual_window_recovery_optimization/training_loss.pdf)

**历史运行环境** 正式环境为 Python 3.12、BayesFlow 2.1.0、Keras 3.15.0 和 JAX 0.12.1，CPU 模拟使用 Numba 0.68.1。每批 32 名模拟被试，每轮 500 批，30 轮共更新 15,000 次。依次运行 Notebook 会读取固定验证集、训练记录和[第 30 轮检查点](outputs/levy/individual_window_recovery_optimization/checkpoints/epoch_30.weights.h5)，然后复算参数恢复和留出预测。小档预算的两份基准 CSV 位于 [individual_window_flow_check](outputs/levy/individual_window_flow_check/)。

#### 数值步长

模拟步长 `dt = 0.00003125` 秒。两个候选模型和两档训练预算共用这一设置。步长核对使用 Match 选择率与两侧反应时第 90 百分位数，对照半步长模拟和 Gaussian 解析参照。[Liss 等人的公开模拟代码](https://github.com/jvliss/time_to_jump/tree/01ee42cf72736de2800b64c846d7d9fdb5e73f6b/3_simulators)

### 路线二 · 高斯积累下的固定边界与收缩边界

两模型共用高斯积累和个人层级参数。固定模型的上下边界为 ±a，收缩模型为 ±[a − s·tan(θ)]，其中 `a` 为初始半间距，`s` 为扣除非决策时间后的积累时间。固定模型取 θ = 0，收缩模型为全组估计一个 θ，先验为 0 至 1.2 弧度的均匀分布。HSSM 接收 JAX 实现的首达时间似然，按个人有效作答窗口归一化。[已执行 Notebook](https://github.com/soupandpsy/hu2020-ddm/blob/322942d515d3f36b537da56b26cffe193b3e6c4b/03_alternative_mechanisms/scripts/03_collapsing_boundary_hssm.ipynb)

| 指标 | 固定边界 | 收缩边界 |
| --- | ---: | ---: |
| 拟合试次条件 DIC | −8,828.37 | −10,506.60 |
| 留出反应时第 90 百分位数平均绝对误差（ms） | 83.28 | 56.70 |
| 留出 Match 选择率平均绝对误差（百分点） | 2.20 | 1.73 |

收缩边界模型在这三项指标上均更低。两种模型均无发散，最大 R̂ 分别为 1.0056 和 1.0096。桥采样的对数密度比范围不重叠，未得到可报告的后验模型概率。固定和收缩模型分别有 7 个和 3 个留出试次的预测密度为零，两者的平均留出对数预测密度均为 −∞，无法用该指标判断优劣。

- **比较与预测**　[条件 DIC](outputs/collapsing/m2_centered_ndt/conditional_dic.csv) · [留出预测误差](outputs/collapsing/m2_centered_ndt/heldout_model_comparison.csv) · [桥采样状态](outputs/collapsing/m2_centered_ndt/posterior_model_probabilities.csv) · [逐模型留出对数密度](outputs/collapsing/m2_centered_ndt/heldout_log_density.csv) · [选择与反应时联合密度图](outputs/collapsing/m2_centered_ndt/heldout_rt_density_by_condition.pdf) · [慢反应与选择率图](outputs/collapsing/m2_centered_ndt/heldout_slow_rt_and_rates.pdf)
- **参数与诊断**　[采样汇总](outputs/collapsing/m2_centered_ndt/sampling_summary.csv) · [链轨迹图](outputs/collapsing/m2_centered_ndt/trace_diagnostics.pdf) · [参数区间](outputs/collapsing/m2_centered_ndt/parameter_intervals.pdf) · [分链后验表](outputs/collapsing/m2_centered_ndt/parameter_posterior_by_chain.csv)

**历史运行环境** 在 Python 3.12 的 HSSM、JAX 和 NumPyro 环境中运行。每个模型用 4 条链，每链预热 1,500 次，保留 1,000 次抽样，目标接受率为 0.90。完整运行会将两个模型的后验分别写入 `outputs/collapsing/m2_centered_ndt/fixed_fit.nc` 和 `collapsing_fit.nc`。如已有这两份文件，可先执行采样前的定义单元，跳过采样单元，接着从读取两份后验的单元继续复算诊断、模型比较及绘图。
