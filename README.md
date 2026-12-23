# Good Me Bad Me · 正式实验复现与决策机制分析

Hu 等人（2020）发现，与 Bad-self 相比，人们对 Good-self 的匹配判断更快。第一部分复现原文的三项任务。第二部分聚焦 Matching，检验起点是否随形状条件改变。第三部分沿用第二部分 M2 的条件结构，分别检验证据跳跃和边界收缩能否改善对选择和反应时的预测。[原论文](https://doi.org/10.1525/collabra.301) · [作者数据与分析](https://github.com/hcp4715/moralSelf_ddm)

## 当前分析

第二、三部分按四种形状估计非决策时间。每名被试有 4 个 t，同一形状的匹配与不匹配共用一个 t。第二部分已完成实测拟合。M2 的平均 DIC 较低，M1 在本次留出试次上的选择率和反应时预测误差略低。独立参数恢复实验尚未运行。第三部分已按每人 4 个 t 完成两条路线的实测分析。固定与收缩边界模型均使用 4 条链，每链保留 2,400 次抽样，均通过采样诊断。收缩模型的留出 P90 平均绝对误差降低 31.35 毫秒。两模型均有留出试次的预测密度为零，无法按总对数预测密度排序。

| 分析 | 研究问题 | 当前可查的结果 |
| --- | --- | --- |
| [第一部分 · 原研究复现](01_reproduction_2020/README.md) | 能否复现行为及三项任务的漂移率差异？ | [行为结果](01_reproduction_2020/outputs/behavior/) · [Matching 漂移率](01_reproduction_2020/outputs/matching/Figure_4A.pdf) |
| [第二部分 · HDDM](https://github.com/soupandpsy/hu2020-ddm/blob/main/02_reanalysis_2026/README.md) | 决策起点是否随形状变化？按形状估计起点能否改善留出预测？ | [已运行的 Notebook](02_reanalysis_2026/scripts/02_static_v_dc.ipynb) · [四条件参数](02_reanalysis_2026/outputs/ndt_by_shape/parameter_posterior_by_shape.pdf) · [模拟与实测 CRF](02_reanalysis_2026/outputs/ndt_by_shape/crf_simulation_observed.pdf) · [留出误差](02_reanalysis_2026/outputs/ndt_by_shape/heldout_prediction.csv) · [实测 CRF 与 CAF](02_reanalysis_2026/outputs/ndt_by_shape/observed_crf_caf.csv) · [配对区间](02_reanalysis_2026/outputs/ndt_by_shape/observed_crf_caf_contrasts.csv) |
| [路线一 · BayesFlow](03_alternative_mechanisms/scripts/03_levy_flight_bayesflow.ipynb) | 允许证据跳跃能否改善预测？ | [Wiener 参照、近高斯极限和步长检查](03_alternative_mechanisms/outputs/levy/individual_window_ndt_by_shape/simulator_validation.csv) · [四条件参数](03_alternative_mechanisms/outputs/levy/individual_window_ndt_by_shape/parameter_posterior_by_shape.csv) · [参数恢复](03_alternative_mechanisms/outputs/levy/individual_window_ndt_by_shape/parameter_recovery.csv) · [留出评分](03_alternative_mechanisms/outputs/levy/individual_window_ndt_by_shape/heldout_joint_lpd.csv) |
| [路线二 · HSSM](03_alternative_mechanisms/scripts/03_collapsing_boundary_hssm.ipynb) | 允许边界收缩能否改善预测？ | [似然、积分与梯度检查](03_alternative_mechanisms/outputs/collapsing/m2_4t_both_2400/likelihood_validation.csv) · [四条件参数](03_alternative_mechanisms/outputs/collapsing/m2_4t_both_2400/parameter_posterior_by_shape.csv) · [采样诊断](03_alternative_mechanisms/outputs/collapsing/m2_4t_both_2400/sampling_summary.csv) · [留出误差](03_alternative_mechanisms/outputs/collapsing/m2_4t_both_2400/heldout_model_comparison.csv) |

三个分析使用同一份 [Matching 建模表](01_reproduction_2020/data/derived/matching_hddm.csv)。42 名被试的 24,528 个有效试次按被试和条件分层，19,599 个用于拟合，4,929 个用于留出评价。第二部分未在似然中设置截止时间。第三部分在个人作答窗口内比较同一条路线的两种模型。[两条路线的比较范围和运行方式](https://github.com/soupandpsy/hu2020-ddm/blob/main/03_alternative_mechanisms/README.md)

## 历史结果与汇报

下表第二、三部分使用早期的 8 个 t。相关图表、已拟合模型和汇报保留原有数据与分析版本。[查看当时的代码与说明](https://github.com/soupandpsy/hu2020-ddm/blob/322942d515d3f36b537da56b26cffe193b3e6c4b/README.md)

| 分析 | 模型与主要结果 | 查看结果 |
| --- | --- | --- |
| [第一部分 · 原研究复现](01_reproduction_2020/README.md) | 分别拟合 Matching、Identity、Valence。Good-self 减去 Bad-self 的漂移率后验均值依次为 0.88、0.51、0.53，三个 95% 可信区间均在零以上。 | [行为图与统计表](01_reproduction_2020/outputs/behavior/) · [Matching 漂移率图](01_reproduction_2020/outputs/matching/Figure_4A.pdf) |
| [第二部分 · 条件起点](https://github.com/soupandpsy/hu2020-ddm/blob/main/02_reanalysis_2026/README.md) | M1 共享起点，M2 按形状估计四个起点。M2 的 DIC 较低，Good-self 的起点更靠近 Match。M1 的两项留出误差略低。 | [起点后验](02_reanalysis_2026/outputs/z_posterior.csv) · [拟合比较](02_reanalysis_2026/outputs/fit_model_comparison.csv) · [留出比较](02_reanalysis_2026/outputs/heldout_prediction.csv) |
| [第三部分 · 证据跳跃](03_alternative_mechanisms/scripts/03_levy_flight_bayesflow.ipynb) | 两模型均固定边界。与 Gaussian 相比，Lévy 的平均留出联合对数预测密度提高 0.217，反应时第 90 百分位（P90）的平均绝对误差减少 10.55 ms。个体 α 的恢复误差与先验均值基准接近。 | [联合密度图](03_alternative_mechanisms/outputs/levy/individual_window_recovery_optimization/heldout_rt_choice_density.pdf) · [参数恢复](03_alternative_mechanisms/outputs/levy/individual_window_recovery_optimization/parameter_recovery.csv) |
| [第三部分 · 边界收缩](03_alternative_mechanisms/scripts/03_collapsing_boundary_hssm.ipynb) | 两模型均使用高斯增量。与固定边界相比，收缩边界使留出 P90 误差从 83.28 降至 56.70 ms，条件 DIC 从 −8828.37 降至 −10506.60。 | [联合密度图](03_alternative_mechanisms/outputs/collapsing/m2_centered_ndt/heldout_rt_density_by_condition.pdf) · [留出比较](03_alternative_mechanisms/outputs/collapsing/m2_centered_ndt/heldout_model_comparison.csv) · [链轨迹](03_alternative_mechanisms/outputs/collapsing/m2_centered_ndt/trace_diagnostics.pdf) |

历史版第三部分的两条路线各自与同一路线的对照模型比较。路线二的桥采样缺少分布重叠，且部分留出试次的预测密度为零，因此没有可报告的后验模型概率或有限的平均对数预测密度差。[两条路线的设定、诊断与复算说明](https://github.com/soupandpsy/hu2020-ddm/blob/main/03_alternative_mechanisms/README.md)

### 历史版本的资料

- [正式实验原始数据](01_reproduction_2020/data/raw/)和[三个任务的模型输入](01_reproduction_2020/data/derived/)保存在第一部分。第二、三部分直接读取其中的 Matching 数据。
- 各阶段的 `scripts/` 保存分析入口，`outputs/` 保存相应的结果表和原始图。第三部分两张联合密度图均采用 10 ms 分箱。同一刺激条件下，两种按键的曲线共用分母，单条曲线的面积对应该按键的选择率。
- [三阶段建模与结果汇报（PPTX，8 页）](https://github.com/soupandpsy/hu2020-ddm/blob/main/presentation/good-self-models-and-results.pptx)
- [已拟合模型下载](https://github.com/soupandpsy/hu2020-ddm/releases/tag/analysis-2026-11-28)包含第一部分三项任务的 HDDM 采样链和第三部分固定／收缩边界的后验抽样。下载所需 ZIP 并解压到仓库根目录，可还原历史版本的输出路径。不要将历史版抽样用于四个 t 的新版分析。
