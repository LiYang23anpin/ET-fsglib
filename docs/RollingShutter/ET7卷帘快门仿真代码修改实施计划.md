# ET7 卷帘快门仿真代码修改实施计划

## 1. 目标

在当前 ET7 凌星导星星图生成主链中加入可选 CMOS rolling shutter 仿真能力，要求：

1. 主链保持为 ET7 当前实际运行链路，而不是只改独立 renderer。
2. 第一版精度采用逐行模型，不采用行带近似作为物理口径。
3. 第一版不对单帧内凌星光变做逐行重采样，仍按帧级 `transit_rel_flux` 处理。
4. 默认关闭 rolling shutter 时，现有结果和行为必须保持不变。

## 2. 当前实际主链

当前已确认的运行入口为：

1. `/home/liyang/ET7/ET-fsgsim/scripts/yangli/et_sim_transit_full_3.py`
2. `/home/liyang/ET7/ET-fsgsim/scripts/yangli/et_sim_transit_guide_final_4.py`
3. `et_sim_transit_guide_final_4.py` 通过 Photsim7 的 photsim6 compatibility shim 调用 `ImageProcessing`
4. 因此主修改点应优先落在当前实际调用的 image 渲染链，而不是只改 `SingleCadenceFullFrameRenderer`

## 3. 需要修改的核心文件

1. `/home/liyang/ET7/Photsim7/photsim7/configurator.py`
2. `/home/liyang/ET7/Photsim7_pr_qe/photsim7/configurator.py`
3. `/home/liyang/ET7/Photsim7/photsim7/variants.py`
4. `/home/liyang/ET7/Photsim7_pr_qe/photsim7/variants.py`
5. `/home/liyang/ET7/Photsim7/photsim7/image.py`
6. `/home/liyang/ET7/Photsim7_pr_qe/photsim7/image.py`
7. `/home/liyang/ET7/ET-fsgsim/scripts/yangli/et_sim_transit_guide_final_4.py`

说明：

1. `full_frame_renderer.py` 可作为局部验证或单元测试参考。
2. 但当前 `full_3 -> guide_final_4` 主链不直接以它作为唯一渲染入口，因此不能只改那里。

## 4. 参数设计

建议新增以下 rolling shutter 参数：

1. `Enable Rolling Shutter`，默认 `False`
2. `Rolling Shutter Direction`，取值建议为 `top_to_bottom` 或 `bottom_to_top`
3. `Rolling Shutter Readout Duration`，单位秒，表示整帧首尾行曝光起始差或等效扫描时长
4. `Rolling Shutter Reference Row`，用于说明当前帧级 truth 对应哪一参考行或中点时刻
5. `Rolling Shutter Max Rows Per Chunk`，只作为性能分块参数，不作为物理参数

建议策略：

1. 默认 `Rolling Shutter Readout Duration` 可先复用现有 `Readout Duration` 的语义入口。
2. 但元数据中应单独记录 rolling shutter 口径，避免和传统帧级读出语义混淆。

## 5. 变体与运行时接入

需要在 variant 和运行元数据中补齐 rolling shutter 开关：

1. 在 `variants.py` 中加入 `enable_rolling_shutter`
2. 在 `et_sim_transit_guide_final_4.py` 的 effect profile 或运行配置里暴露该开关
3. 在 `run_meta.json` 中记录：
   - `rolling_shutter_enabled`
   - `rolling_shutter_direction`
   - `rolling_shutter_readout_s`
   - `rolling_shutter_row_time_s`
   - `rolling_shutter_reference_row`

## 6. 逐行时间模型

建议以 detector 中心行为零点，定义逐行时间偏移：

$$
\Delta t_{row}=\left(\frac{row+0.5}{n_{rows}}-0.5\right)\times T_{RS}
$$

其中：

1. `row` 为当前行索引
2. `n_rows` 为 detector 行数
3. `T_RS` 为整帧 rolling shutter 读出时长

扫描方向处理：

1. `top_to_bottom` 直接使用上式
2. `bottom_to_top` 可对 `row` 反向映射，或直接对 `dt_row` 取反

重要约束：

1. 若 `rolling_shutter_readout_s = 0`，则 rolling shutter 效应必须严格为零。
2. 默认关闭时不得引入任何数值差异。

## 7. 渲染层实施方式

主修改点应落在 `image.py` 当前实际调用的星光生成路径中，重点检查：

1. `generate_target_starlight_frames`
2. `generate_background_starlight_frames`
3. `_get_raw_star_positions`

建议的第一版实现方式：

1. 对每颗星、每一行，使用 `t_frame + dt_row` 作为该行几何位置的采样时刻
2. 只对该星 PSF patch 实际覆盖到的行做逐行重采样
3. 为了控制性能，可按连续行 chunk 处理
4. 即便采用 chunk，chunk 内每一行的中心时刻仍需按逐行公式计算

建议优先支持两类位置来源：

1. 线性速度接口：`vx_pix_per_s`、`vy_pix_per_s`
2. 时间函数接口：`position_provider(time_offset_s)`

其中：

1. 线性速度接口适合做轻量验证和单星几何测试
2. 时间函数接口适合后续接入 jitter、姿态时间序列、DVA、thermal 等真实时变项

## 8. 需要按行重采样的效应

第一版应优先考虑这些会改变星像中心或局部 PSF 时刻的项：

1. pointing 或 frame-to-frame drift
2. jitter
3. DVA
4. thermal centroid drift
5. PSF breathing 或 defocus 相关项

当前已知基准数据 `Focus_j12_nodva` 中：

1. `pointing_drift=false`
2. `DVA=false`
3. `thermal=false`
4. `jitter=true`
5. `psf_breathing=true`

因此当前最有价值的第一版量化对象是 jitter，其次是后续可接入的 breathing。

## 9. 不需要做几何逐行重采样的项

下列项第一版不应作为几何 rolling shutter 位移源处理：

1. readout noise
2. bias
3. ADC
4. column noise
5. flat 或 PRV
6. 静态 detector response

说明：

1. 这些项可能影响 SNR 或读出统计特性。
2. 但它们不是当前 rolling shutter 几何畸变的核心来源。

## 10. 输出真值与审计

建议第一版不修改 fsglib 现有帧级 `current_to_frame_truth` 审计口径，但新增 rolling shutter 摘要字段，便于后续误差归因。

可新增：

1. 每帧 rolling shutter 是否启用
2. 行时间和总扫描时间
3. 每颗星估计的 rolling-shutter 质心偏移摘要
4. 使用的时间源或位置源说明

## 11. 验证顺序

实施后建议按以下顺序做最小验证：

1. 配置兼容测试
   - rolling shutter 默认关闭时，输出与基线一致
2. 零读出测试
   - `rolling_shutter_enabled=True` 且 `rolling_shutter_readout_s=0` 时，结果应与关闭路径一致
3. 零速度测试
   - 有非零 readout，但所有时变项为零时，结果应与关闭路径一致
4. 单星几何测试
   - 设置单颗星恒定 `vx/vy`，验证上下行斜移与 `dt_row` 一致，且总通量守恒
5. jitter 响应测试
   - 用简单正弦 jitter 或短轨迹缓存验证畸变随 `T_RS` 增大而变强，随读出方向翻转而反号
6. 一帧轻量生成烟测
   - 使用少星、少帧、小输出目录确认 npz 非空且 metadata 完整
7. 一帧或少帧姿态烟测
   - 跑 `run_transit_guide_joint_multiframe_pool_et7.py`，确认 `matched_stars`、`centroid_error_detector_pix`、`current_to_frame_truth` 等字段正常

## 12. 推荐的轻量运行参数

用于后续真正落地代码后的首轮烟测：

1. `ET_RUN_ALL_BATCHES=0`
2. `ET_PROFILE_TARGET_FRAMES=1`
3. `ET_MAX_SIM_STARS=5`
4. `ET_OUTPUT_ROOT_OVERRIDE=/tmp/...`

姿态侧可用：

1. `run_transit_guide_joint_multiframe_pool_et7.py`
2. `--suffixes 01`
3. `--n_frames 1`
4. `--dataset_parent <输出父目录>`
5. `--dataset_name_template 'transit_{suffix}'`
6. `--output_root <临时姿态输出目录>`

## 13. 已确认的实施边界

1. 当前不做代码落地，只保留这份执行计划。
2. 第一版不在单帧内逐行重采样凌星光变。
3. 当前理论估算基于 GSENSE2020BSI 12-bit HDR / 2-CMS 模式，以及 600 MHz 下 `T_line=11.2 us` 的参数口径。
4. 现有 `Focus_j12_nodva` metadata 中 `readout_duration_s=0.0`，所以若不显式输入真实 rolling shutter 参数，现有输出不会自然产生卷帘几何效应。

## 14. 建议实施顺序

1. 先改 `configurator.py` 和 `variants.py`，把参数入口和默认值稳定下来
2. 再改 `image.py`，实现逐行时间偏移和逐行几何重采样
3. 再改 `et_sim_transit_guide_final_4.py`，补齐运行开关和 metadata 记录
4. 完成零读出、零速度、单星几何三类最小验证
5. 最后再用轻量导星解算链检查 rolling shutter 对质心和姿态的影响是否与理论估算量级一致
