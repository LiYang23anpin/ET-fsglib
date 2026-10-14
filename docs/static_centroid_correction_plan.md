# 静态质心畸变校正模块接入计划

本文档记录在当前 ET7 导星算法链路中，如何在星点检测和质心测量之后增加一个静态质心畸变/偏置校正模块。当前目标是先预留模块和接口，后续质心校正模型完成后再补充具体模型加载和偏置计算逻辑。

当前入口脚本：

- `examples3/run_transit_guide_joint_multiframe_pool_et7.py`

当前主要链路：

```text
load_npz_frame()
  -> preprocess_frame()
  -> extract_stars()                         # 星点检测 + 质心测量
  -> static centroid correction              # 新增：静态质心偏置校正
  -> _select_candidates_for_attitude()
  -> _apply_sim_to_detector_map()
  -> geometry_adapter.pixel_to_body_los()
  -> match_stars()
  -> solve_attitude()
```

## 最小改动目标

1. 不改变现有默认行为。
2. 新增一个默认关闭的静态质心校正步骤。
3. 校正步骤位于 `extract_stars()` 返回 `StarCandidate` 列表之后、候选星筛选和像素坐标转 LOS 之前。
4. 当前先实现 no-op 接口；后续模型完成后，只需补充模型加载和偏置计算。
5. 校正前后的坐标和模型信息写入 `StarCandidate.flags`，便于审计和 debug。

## 需要修改或新增的文件

### 必需文件

1. `fsglib/extract/centroid_correction.py`

   新增静态质心校正模块。建议提供以下接口：

   ```python
   def apply_static_centroid_correction(
       candidates: list[StarCandidate],
       cfg: dict,
       *,
       detector_id: str,
   ) -> list[StarCandidate]:
       ...
   ```
2. `fsglib/pipeline/run_guide_init.py`

   在 `_build_observed_stars()` 中接入校正步骤。建议位置：

   ```python
   all_candidates = extract_stars(pre, cfg=cfg)
   all_candidates = apply_static_centroid_correction(
       all_candidates,
       cfg,
       detector_id=detector_id,
   )
   candidates = _select_candidates_for_attitude(all_candidates, cfg=cfg)
   ```
3. `configs/base.yaml`

   增加默认关闭的配置占位。
4. `examples3/transit_guide_et7_pool.yaml`

   增加当前 ET7 transit guide 运行配置中的接口占位，默认关闭。
5. `tests/test_centroid_correction.py`

   新增静态质心校正模块测试。

### 建议同步修改文件

6. `fsglib/pipeline/run_guide_init_raw.py`

   该文件也有 `_build_observed_stars()`，流程和 `run_guide_init.py` 接近。建议同步接入同一个校正接口，避免 real-centroid guide init 和 raw guide init 链路行为分叉。
7. `tests/test_guide_outputs.py`

   增加或扩展 `_build_observed_stars()` 集成测试，确认校正步骤发生在：

   ```text
   extract_stars()
     -> apply_static_centroid_correction()
     -> _select_candidates_for_attitude()
     -> _apply_sim_to_detector_map()
   ```

## 不建议修改的文件

- `fsglib/extract/pipeline.py`

  不建议把静态畸变校正直接揉进 `extract_stars()`。`extract_stars()` 应保持只负责星点检测、质心测量、形状指标和测量协方差估计；静态模型偏置校正应作为后处理步骤。
- `fsglib/common/types.py`

  当前不建议新增 `StarCandidate` 字段。校正审计信息可以先写入现有 `flags` 字段，避免扩大数据结构改动面。
- `examples3/run_transit_guide_joint_multiframe_pool_et7.py`

  如果通过 YAML 配置控制校正模型路径和启用状态，入口脚本无需修改。只有需要新增命令行参数覆盖模型配置时才需要改入口脚本。

## 建议配置接口

建议在 `extract` 下新增配置段：

```yaml
extract:
  static_centroid_correction:
    enabled: false
    model_type: noop
    model_path: null
    coordinate_frame: image
    correction_sign: add
```

字段含义：

- `enabled`

  - 类型：bool
  - 默认：`false`
  - 含义：是否启用静态质心校正。
- `model_type`

  - 类型：string
  - 默认：`noop`
  - 当前建议可选值：
    - `noop`：接口已启用但不改变坐标，用于链路打通和测试。
  - 后续可扩展：
    - `grid`
    - `polynomial`
    - `table`
    - `callable`
- `model_path`

  - 类型：string or null
  - 默认：`null`
  - 含义：质心校正模型文件路径。当前 `noop` 模式不需要该输入；后续真实模型启用时需要指定。
- `coordinate_frame`

  - 类型：string
  - 默认：`image`
  - 含义：校正模型输入坐标所在坐标系。
  - 当前建议先只支持 `image`，即 `extract_stars()` 输出的原始图像像素坐标。
- `correction_sign`

  - 类型：string
  - 默认：`add`
  - 含义：模型输出偏置量如何作用到测量质心。
  - 建议约定：
    - `add`：`x_corrected = x_measured + dx`，`y_corrected = y_measured + dy`
    - `subtract`：`x_corrected = x_measured - dx`，`y_corrected = y_measured - dy`

## 实际使用时如何开启

### 1. 当前 no-op 接口打通模式

当只想验证新增步骤是否进入链路，但不改变任何质心坐标时：

```yaml
extract:
  static_centroid_correction:
    enabled: true
    model_type: noop
    model_path: null
    coordinate_frame: image
    correction_sign: add
```

该模式下预期行为：

- `StarCandidate.x` 不变；
- `StarCandidate.y` 不变；
- 后续匹配和姿态解算数值结果应与未启用时一致；
- `StarCandidate.flags` 中可记录校正模块已执行。

建议写入的 flags：

```python
{
    "static_centroid_correction_enabled": True,
    "static_centroid_correction_model_type": "noop",
    "static_centroid_correction_model_path": None,
    "static_centroid_correction_coordinate_frame": "image",
    "static_centroid_correction_dx_pix": 0.0,
    "static_centroid_correction_dy_pix": 0.0,
    "static_centroid_correction_input_x_pix": original_x,
    "static_centroid_correction_input_y_pix": original_y,
    "static_centroid_correction_output_x_pix": corrected_x,
    "static_centroid_correction_output_y_pix": corrected_y,
}
```

### 2. 后续真实模型启用模式

后续模型完成后，配置示例可以扩展为：

```yaml
extract:
  static_centroid_correction:
    enabled: true
    model_type: grid
    model_path: /path/to/static_centroid_correction_model.npz
    coordinate_frame: image
    correction_sign: add
```

## 实际使用接口需要的 input

校正接口建议需要以下输入。

### 必需运行时输入

1. `candidates`

   类型：

   ```python
   list[StarCandidate]
   ```

   来源：

   ```python
   all_candidates = extract_stars(pre, cfg=cfg)
   ```

   每个 `StarCandidate` 至少需要：

   - `detector_id`
   - `source_id`
   - `x`
   - `y`
   - `flux`
   - `snr`
   - `centroid_cov_pix`
   - `flags`
2. `cfg`

   类型：

   ```python
   dict
   ```

   至少需要包含：

   ```python
   cfg["extract"]["static_centroid_correction"]
   ```
3. `detector_id`

   类型：

   ```python
   str
   ```

   用途：

   - 选择不同探测器的模型参数；
   - 写入审计信息；
   - 后续支持每个 detector 独立校正模型。

### 后续真实模型可能需要的输入

后续模型实现时，可能还需要：

1. `model_path`

   模型文件路径，例如 `.npz`、`.json`、`.yaml`、`.pkl` 等。建议优先使用可审计、跨环境稳定的格式，例如 `.npz` 或 `.json`。
2. `model_type`

   用于分发不同模型计算方式，例如：

   - 查表模型；
   - 网格插值模型；
   - 多项式模型；
   - detector-specific 模型。
3. `coordinate_frame`

   当前建议只支持 `image`。如果后续需要在 ET focal plane 坐标或 detector 坐标中校正，需要明确转换顺序。
4. detector-specific 参数

   可选配置形式：

   ```yaml
   extract:
     static_centroid_correction:
       enabled: true
       model_type: grid
       coordinate_frame: image
       correction_sign: add
       detectors:
         guide_left:
           model_path: /path/to/guide_left_model.npz
         guide_top:
           model_path: /path/to/guide_top_model.npz
         guide_right:
           model_path: /path/to/guide_right_model.npz
         guide_bottom:
           model_path: /path/to/guide_bottom_model.npz
   ```

## 输出约定

接口输出：

```python
list[StarCandidate]
```

建议输出行为：

- 返回新的 `StarCandidate` 列表，或返回更新后的列表；
- 最小改动实现可以原地更新 `candidate.x` 和 `candidate.y`；
- 为便于避免副作用，后续更稳妥的实现可以使用 `dataclasses.replace()` 生成新对象。

校正公式建议统一为：

```python
dx_pix, dy_pix = model.evaluate(detector_id, x_measured, y_measured)

if correction_sign == "add":
    x_corrected = x_measured + dx_pix
    y_corrected = y_measured + dy_pix
elif correction_sign == "subtract":
    x_corrected = x_measured - dx_pix
    y_corrected = y_measured - dy_pix
else:
    raise ValueError(...)
```

## 协方差处理建议

当前最小改动阶段：

- 不修改 `centroid_cov_pix`；
- 仅校正 `x` / `y`；
- 在 flags 中记录校正偏置。

后续如果模型能提供偏置不确定度或局部雅可比，可扩展：

- 将模型不确定度加入 `centroid_cov_pix`；
- 或记录单独的 `static_centroid_correction_cov_pix`；
- 再由 `propagate_centroid_covariance()` 传播到 LOS covariance。

## 测试建议

### 单元测试

新增 `tests/test_centroid_correction.py`：

1. `enabled: false` 时，坐标不变。
2. `enabled: true, model_type: noop` 时，坐标不变，但 flags 记录模块执行。
3. 无效 `model_type` 应抛 `ValueError`。
4. `enabled: true` 且真实模型类型缺少 `model_path` 时，应抛清晰错误。

### 集成测试

扩展 `tests/test_guide_outputs.py`：

1. mock `extract_stars()` 返回固定 `StarCandidate`。
2. mock 或启用一个简单偏置模型，例如 `dx=1.0, dy=-2.0`。
3. 确认 `_build_observed_stars()` 中：
   - `ObservedStar.x/y` 使用校正后的坐标；
   - `sim_x_pix/sim_y_pix` 或对应 flags 能反映校正后的链路；
   - 原始测量坐标保留在 flags。

## 验证建议

实现后建议至少运行：

```bash
pytest tests/test_centroid_correction.py tests/test_guide_outputs.py
```

如改动触及更广泛的 guide init 链路，再运行：

```bash
pytest tests/test_extract.py tests/test_convert.py tests/test_guide_outputs.py
```

## 注意事项

1. 默认配置必须保持 `enabled: false`，避免改变现有结果。
2. 当前校正应作用在 `extract_stars()` 输出的像素坐标上，即 `_apply_sim_to_detector_map()` 之前。
3. flags 中应保留校正前后坐标，便于后续误差审计。
4. 不要吞掉模型加载或配置错误。启用校正后，如果配置不完整，应明确报错。
5. 后续如果引入 detector-specific 模型，必须明确每个 detector 的模型选择逻辑。
