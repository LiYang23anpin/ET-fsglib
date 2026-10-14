# GSENSE2020BSI主频变化下卷帘快门效应对导星姿态精度影响估算报告

## 1. 目的

本文基于 GSENSE2020BSI 在 12-bit HDR / 2-CMS 模式下的卷帘快门时序参数，结合当前 ET7 凌星导星仿真中已生成的 jitter 数据和姿态解算结果，对不同时钟主频下 rolling shutter 对导星星图和姿态解算精度的影响做一阶工程估算。

本文重点回答以下问题：

1. 在 600 MHz、300 MHz、200 MHz、100 MHz 下，rolling shutter 首尾行时差占单帧曝光时间的比例是多少。
2. 对应会在整幅图上下边缘引入多大的星像差分，单位分别用 pix 和 arcsec 表示。
3. 将该行相关差分映射到导星姿态解算后，对 non-roll 和 roll 方向的误差量级有多大。
4. 与当前 `0.12 arcsec jitter` 数据集的实际姿态解算基线相比，这些新增误差分别占多大比例。

## 2. 采用的基准数据与参数来源

### 2.1 传感器卷帘时序参数

传感器时序参数来自 [ET7/Documents/RollingShutter/GSENSE2020BSI卷帘快门读出时间参数汇总.md](ET7/Documents/RollingShutter/GSENSE2020BSI卷帘快门读出时间参数汇总.md)。

采用的工作模式和时序口径为：

1. 工作模式：12-bit HDR / 2-CMS
2. 600 MHz 时单行时间：
   $$
   T_{line,600}=11.2\ \mu s
   $$
3. 有效行数：2048 行
4. 卷帘快门效应时间差采用“第一行开始曝光到最后一行开始曝光”的口径，也就是首尾行曝光起始差：
   $$
   \Delta T_{RS}=(2048-1)\times T_{line}
   $$

说明：如果改用整帧读出时间 `2048 × Tline`，与上述口径只差 1 个行周期，误差仅约 `0.049%`，对本报告结论没有实质影响。因此本文统一采用首尾行曝光起始差作为 rolling shutter 时间。

### 2.2 当前导星仿真的曝光参数

当前凌星导星仿真输出的 metadata 来自 [ET7/Results/Transit/Simulation_NOdrift/Focus_j12_nodva/transit_01/batch0_ra278.1844_dec37.5704/run_meta.json](ET7/Results/Transit/Simulation_NOdrift/Focus_j12_nodva/transit_01/batch0_ra278.1844_dec37.5704/run_meta.json)。

本文采用的关键参数为：

1. 单帧曝光时间：
   $$
   T_{exp}=0.25\ s
   $$
2. 像素尺度：
   $$
   S_{pix}=3.146\ arcsec/pix
   $$
3. 当前这批数据中 `pointing_drift=false`、`DVA=false`、`thermal=false`、`jitter=true`、`psf_breathing=true`。

因此，本报告的定量估算主要针对当前已可直接量化的 jitter 项。对 PSF breathing，本报告只做定性讨论，不单独给出数值映射。

### 2.3 jitter 量级的基准

当前 `0.12 arcsec jitter` 数据对应的 jitter 轨迹缓存来自 `Focus_j12_nodva` 输出目录下的 `JI-PSF_data`。此前已基于该缓存做过轻量数值分析，得到等效二维像素速度 RMS：

$$
v_{r,rms}=0.006052\ pix/s
$$

具体计算方式如下：

1. 每帧曝光时间为 `0.25 s`，曝光内均匀取 `100` 个 jitter 子采样点，因此相邻采样点时间间隔为
   $$
   \Delta t={0.25\over 100}=0.0025\ s
   $$
2. 每个采样点对应一组曝光内星像中心偏移 `(x_k,y_k)`，单位为 pix。
3. 对相邻两个采样点，先计算二维位移长度
   $$
   \Delta r_k=\sqrt{(x_{k+1}-x_k)^2+(y_{k+1}-y_k)^2}
   $$
4. 再计算这一小段时间内的二维速度
   $$
   v_k={\Delta r_k\over \Delta t}
   $$
5. 对全部速度样本做 RMS，得到
   $$
   v_{r,rms}=\sqrt{{1\over M}\sum_{k=1}^{M}v_k^2}=0.006052\ pix/s
   $$

对当前缓存文件，轨迹数组形状为 `(20,2,100)`，表示 `20` 条曝光内 jitter 轨迹、`2` 个方向、每条轨迹 `100` 个采样点，因此总共有 `20 × 99 = 1980` 个相邻速度样本。对应的相邻采样点二维位移 RMS 为 `1.513 × 10^-5 pix`，除以 `0.0025 s` 后得到上述速度 RMS。本文后续所有 rolling shutter 位移估算都以这个速度量作为输入。

### 2.4 当前姿态解算结果基线

当前 `0.12 arcsec jitter` 的姿态解算结果采用 [ET7/Results/Transit/Attitude_jit0p12/Focus_jit12_att_phot/transit_att_01/joint_32frame_att_summary.csv](ET7/Results/Transit/Attitude_jit0p12/Focus_jit12_att_phot/transit_att_01/joint_32frame_att_summary.csv) 作为基准。

从该文件统计得到的基线量为：

1. 平均匹配星数：
   $$
   N_{match}=393.8
   $$
2. 基线质心 RMS：
   $$
   \overline{centroid\_rms}=0.54675\ pix
   $$
3. 基线 non-roll 标准差：
   $$
   \sigma_{nonroll,0}=0.01651\ arcsec
   $$
4. 基线 roll 标准差：
   $$
   \sigma_{roll,0}=0.04811\ arcsec
   $$

这两个标准差将作为后续“rolling shutter 误差占当前解算基线比例”的比较基准。

## 3. 计算口径与公式

### 3.1 主频与单行时间关系

在 12-bit HDR / 2-CMS 模式下，单行时间与输入主频严格成反比。以 600 MHz 为标准参考：

$$
T_{line}(f)=11.2\ \mu s\times {600\over f}
$$

其中 $f$ 的单位为 MHz。

因此：

1. 300 MHz：
   $$
   T_{line}=22.4\ \mu s
   $$
2. 200 MHz：
   $$
   T_{line}=33.6\ \mu s
   $$
3. 100 MHz：
   $$
   T_{line}=67.2\ \mu s
   $$

### 3.2 首尾行曝光起始时差

rolling shutter 的关键时间量取为首尾行曝光起始差：

$$
\Delta T_{RS}=(2048-1)\times T_{line}=2047\times T_{line}
$$

因此：

1. 600 MHz：
   $$
   \Delta T_{RS}=22.9264\ ms
   $$
2. 300 MHz：
   $$
   \Delta T_{RS}=45.8528\ ms
   $$
3. 200 MHz：
   $$
   \Delta T_{RS}=68.7792\ ms
   $$
4. 100 MHz：
   $$
   \Delta T_{RS}=137.5584\ ms
   $$

### 3.3 首尾行时差占曝光时间比例

定义：

$$
R_{RS}={\Delta T_{RS}\over T_{exp}}
$$

这里 `Texp = 0.25 s`，所以：

1. 600 MHz：
   $$
   R_{RS}=9.17\%
   $$
2. 300 MHz：
   $$
   R_{RS}=18.34\%
   $$
3. 200 MHz：
   $$
   R_{RS}=27.51\%
   $$
4. 100 MHz：
   $$
   R_{RS}=55.02\%
   $$

这代表：首尾行看到的 jitter 时间差，分别相当于一个 `0.25 s` 曝光窗口的 `9.17%`、`18.34%`、`27.51%` 和 `55.02%`。

### 3.4 上下边缘的星像差分

采用上一节的 jitter 速度 RMS：

$$
v_{r,rms}=0.006052\ pix/s
$$

则 rolling shutter 造成的上下边缘星像差分近似为：

$$
\Delta pix=v_{r,rms}\times \Delta T_{RS}
$$

再换算成角秒：

$$
\Delta arcsec=\Delta pix\times 3.146
$$

这里 `\Delta pix` 表示整幅图最上边缘与最下边缘之间的总差分。若以 detector 中心行为参考，则第 `y` 行对应的时间偏移和附加位移可写为：

$$
\Delta t(y)=\left({y+0.5\over 2048}-0.5\right)\Delta T_{RS}
$$

$$
\delta pix(y)=v_{r,rms}\times \Delta t(y)
$$

因此，上下边缘对应的附加位移约为 `±\Delta pix/2`，中间行接近 `0`，其余各行按行号近似线性变化。

### 3.5 映射到 non-roll 方向的误差

若匹配星在 detector 高度方向上近似均匀分布，则由逐行时间差带来的单星附加位移可近似看成一个沿行号线性分布的量，其行向 RMS 为：

$$
\delta_{row,rms}={\Delta arcsec\over \sqrt{12}}
$$

这里的 `\sqrt{12}` 来自均匀分布的方差。若单星附加位移在

$$
\left[-{\Delta arcsec\over 2},+{\Delta arcsec\over 2}\right]
$$

内近似均匀分布，则其概率密度为

$$
f(x)={1\over \Delta arcsec}
$$

均值为

$$
E[X]=0
$$

二阶矩为

$$
E[X^2]={1\over \Delta arcsec}\int_{-\Delta arcsec/2}^{+\Delta arcsec/2}x^2dx={\Delta arcsec^2\over 12}
$$

因此方差为

$$
\mathrm{Var}(X)=E[X^2]-E[X]^2={\Delta arcsec^2\over 12}
$$

对应的 RMS 或标准差就是

$$
\sigma_X=\sqrt{\mathrm{Var}(X)}={\Delta arcsec\over \sqrt{12}}
$$

再按匹配星数平均，得到 non-roll 方向的等效附加误差：

$$
\sigma_{nonroll,eq}={\Delta arcsec\over \sqrt{12\,N_{match}}}
$$

这里：

$$
N_{match}=393.8
$$

这个量用于估算 rolling shutter 对 non-roll 方向姿态解算的等效附加误差。

### 3.6 映射到 roll 方向的误差

仍采用前面同一套一阶几何近似，把沿视场高度方向形成的位移梯度投影成 roll-like 误差：

$$
\sigma_{roll,eq}=206265\times {\Delta pix\over 2\times 2048}
$$

这个公式的物理意义是：如果整幅图上下边缘相对位移为 $\Delta pix$，则其相当于一个围绕视场中心的小角度剪切，进一步映射成等效 roll 角误差。上面对 non-roll 的修正只改变“公共平移均值项”的估算，不改变这里基于上下边缘梯度的 roll 估算，因此本报告中的 roll 数值保持不变。

### 3.7 与当前姿态基线的对比比例

分别定义：

$$
P_{nonroll}={\sigma_{nonroll,eq}\over \sigma_{nonroll,0}}
$$

$$
P_{roll}={\sigma_{roll,eq}\over \sigma_{roll,0}}
$$

其中：

$$
\sigma_{nonroll,0}=0.01651\ arcsec
$$

$$
\sigma_{roll,0}=0.04811\ arcsec
$$

### 3.8 若与现有基线按方差叠加后的总标准差

如果把 rolling shutter 误差视为与原有误差独立，则新的总标准差可按方差叠加：

$$
\sigma_{nonroll,new}=\sqrt{\sigma_{nonroll,0}^2+\sigma_{nonroll,eq}^2}
$$

$$
\sigma_{roll,new}=\sqrt{\sigma_{roll,0}^2+\sigma_{roll,eq}^2}
$$

## 4. 逐步计算结果

### 4.1 先得到单行时间与首尾行时差

| 主频    |  单行时间 | 首尾行时差 |
| ------- | --------: | ---------: |
| 600 MHz | 11.20 μs |   22.93 ms |
| 300 MHz | 22.40 μs |   45.85 ms |
| 200 MHz | 33.60 μs |   68.78 ms |
| 100 MHz | 67.20 μs |  137.56 ms |

### 4.2 再换算成占单帧曝光的比例

单帧曝光时间固定为 `0.25 s`，因此：

| 主频    | 首尾行时差 / 0.25 s 曝光 |
| ------- | -----------------------: |
| 600 MHz |                    9.17% |
| 300 MHz |                   18.34% |
| 200 MHz |                   27.51% |
| 100 MHz |                   55.02% |

这一步表明：主频越低，rolling shutter 在一帧曝光内占据的时间比例越大，因此对时间变化型效应的调制越强。

### 4.3 再换算成整幅上下边缘的星像差分

使用

$$
\Delta pix=v_{r,rms}\times \Delta T_{RS}
$$

和

$$
\Delta arcsec=\Delta pix\times 3.146
$$

得到：

| 主频    |                     上下边缘差分 |
| ------- | -------------------------------: |
| 600 MHz | 0.0001387 pix / 0.0004364 arcsec |
| 300 MHz | 0.0002775 pix / 0.0008730 arcsec |
| 200 MHz |  0.0004163 pix / 0.001310 arcsec |
| 100 MHz |  0.0008325 pix / 0.002619 arcsec |

## 5. 主结果表

这张表适合直接放入 PPT 正文。

| 主频         |  单行时间 | 首尾行时差 | 时差 / 曝光 |  上下边缘差分 |     上下边缘差分 | 映射 Non-roll 误差 | 占 Non-roll STD |  映射 Roll 误差 | 占 Roll STD |
| ------------ | --------: | ---------: | ----------: | ------------: | ---------------: | -----------------: | --------------: | --------------: | ----------: |
| 600 MHz 基准 | 11.20 μs |   22.93 ms |       9.17% | 0.0001387 pix | 0.0004364 arcsec |  0.00000635 arcsec |         0.038% | 0.006984 arcsec |      14.52% |
| 300 MHz      | 22.40 μs |   45.85 ms |      18.34% | 0.0002775 pix | 0.0008730 arcsec |  0.0000127 arcsec  |         0.077% |  0.01397 arcsec |      29.04% |
| 200 MHz      | 33.60 μs |   68.78 ms |      27.51% | 0.0004163 pix |  0.001310 arcsec |  0.0000191 arcsec  |         0.115% |  0.02096 arcsec |      43.56% |
| 100 MHz      | 67.20 μs |  137.56 ms |      55.02% | 0.0008325 pix |  0.002619 arcsec |  0.0000381 arcsec  |         0.231% |  0.04192 arcsec |      87.13% |

## 6. 方差叠加后的总姿态标准差

这张表更适合放在 PPT 备份页，表示如果把 rolling shutter 视为独立误差源，与当前姿态解算基线按方差叠加后，总体姿态标准差会是多少。

| 主频         | 新 Non-roll STD | Non-roll 增幅 |    新 Roll STD | Roll 增幅 |
| ------------ | --------------: | ------------: | -------------: | --------: |
| 600 MHz 基准 |  0.01651 arcsec |        +0.00% | 0.04861 arcsec |    +1.05% |
| 300 MHz      |  0.01651 arcsec |        +0.00% | 0.05010 arcsec |    +4.13% |
| 200 MHz      |  0.01651 arcsec |        +0.00% | 0.05247 arcsec |    +9.06% |
| 100 MHz      |  0.01651 arcsec |        +0.00% | 0.06381 arcsec |   +32.65% |

## 7. 结果解读

### 7.1 对 non-roll 的影响非常小

在当前这批 `0.12 arcsec jitter` 数据上，rolling shutter 映射到 non-roll 方向的附加误差非常小。原因是：

1. 单个星的上下边缘差分本身已经很小，仅在 `10^-4 pix` 到 `10^-3 pix` 量级。
2. 导星姿态解算使用了约 `394` 颗匹配星，公共平移项在求平均后进一步被大幅削弱。

因此，即便主频降到 `100 MHz`，其映射到 non-roll 方向的误差也只相当于当前 non-roll STD 的 `0.23%`，几乎可以忽略。

### 7.2 对 roll 更敏感

roll 方向更敏感，因为 rolling shutter 在几何上天然形成一个沿 detector 高度方向变化的时间延迟场，它更容易表现为视场上下的剪切差异，而不是纯平移。

从主结果表可见：

1. 600 MHz 时，等效 roll 误差约占当前 roll STD 的 `14.5%`
2. 300 MHz 时，等效 roll 误差约占当前 roll STD 的 `29%`
3. 200 MHz 时，约占 `44%`
4. 100 MHz 时，约占 `87%`

但这里要注意，这只是“等效附加误差本身”与基线 STD 的比值，并不代表总 roll STD 会按同比例直接增加。

### 7.3 若按独立误差源叠加，总体影响比直观百分比更温和

按方差叠加后：

1. 600 MHz 时，roll STD 从 `0.04811` 增到 `0.04861 arcsec`，增幅约 `1.1%`
2. 300 MHz 时，roll STD 从 `0.04811` 增到 `0.05010 arcsec`，增幅约 `4.1%`
3. 200 MHz 时，增到 `0.05247 arcsec`，增幅约 `9.1%`
4. 100 MHz 时，增到 `0.06381 arcsec`，增幅约 `32.7%`

所以更准确的工程结论是：

1. `600 MHz` 下，rolling shutter 已能在 roll 方向形成可测但较小的附加项，总体仍属于弱影响
2. `300 MHz` 下，对当前数据的最终姿态解算精度影响仍偏小，可视为轻微可感知
3. `200 MHz` 下，roll 方向影响开始进入不可忽略区间
4. `100 MHz` 下，roll 方向影响显著，应该显式纳入仿真模型

## 8. 本报告的适用范围与限制

### 8.1 本报告是针对当前数据集的一阶估算

本报告直接建立在以下基准上：

1. 当前曝光时间固定为 `0.25 s`
2. 当前 jitter 水平固定为 `0.12 arcsec`
3. 当前姿态基线来自 `Focus_jit12_att_phot`
4. 当前数据中 `frame-to-frame drift`、`DVA`、`thermal drift` 处于关闭状态

因此，本报告反映的是“在当前这批仿真设置下，rolling shutter 对 jitter 主导误差链的量级影响”。

### 8.2 PSF breathing 目前只做定性讨论，不做单独数值估算

虽然当前 metadata 中 `psf_breathing=true`，但从现有输出中还没有直接提取出一个可以像 jitter 一样独立换算为“像素速度 RMS”的快速时序量。因此：

1. 本报告没有把 PSF breathing 单独数值化
2. 当前表格中的量级，主要对应 jitter 项
3. 如果后续拿到 PSF breathing 在 `22.9 ms` 或更长时间尺度上的等效质心漂移速度，也可按与 jitter 相同的形式直接套入本报告公式，得到相应的附加贡献，再与本表按方差叠加

### 8.3 若以后打开 DVA、thermal、frame drift，rolling shutter 影响会进一步增强

当前数据集里这些慢变项是关闭的，因此本报告没有把它们计入。若后续开启：

1. frame-to-frame drift 会直接产生整场随时间变化的几何位移
2. DVA 会引入与视场位置相关的时间变化项
3. thermal drift 和 defocus 变化可能在视场内形成更复杂的行相关畸变

这些效应都会让 rolling shutter 的真实影响高于本报告中“仅基于 jitter 的结果”。

## 9. 结论

在当前 ET7 凌星导星仿真设置下，GSENSE2020BSI 卷帘快门效应对姿态精度的影响可总结如下：

1. 如果主频保持在 `600 MHz` 到 `300 MHz` 区间，rolling shutter 对 non-roll 的影响几乎可以忽略，对 roll 的总精度影响也较小。
2. 当主频降低到 `200 MHz` 时，rolling shutter 对 roll 方向的附加误差开始进入需要关注的区间。
3. 当主频降低到 `100 MHz` 时，rolling shutter 对 roll 姿态解算的影响显著，应当在星图仿真中显式建模。
4. 对当前 `0.12 arcsec jitter` 数据而言，rolling shutter 的主要定量影响来自 jitter 项；PSF breathing、DVA、thermal、frame drift 等项若后续加入，将可能进一步提高 roll 方向误差。

## 10. 可直接用于 PPT 的一句话摘要

在当前 `0.25 s` 曝光、`0.12 arcsec jitter` 的 ET7 导星仿真中，GSENSE2020BSI 的 rolling shutter 对 non-roll 姿态精度几乎无影响；对 roll 方向，在 `600 MHz` 下总标准差增幅约 `1%`，在 `300 MHz` 下约 `4%`，在 `200 MHz` 下约 `9%`，而在 `100 MHz` 下可达到约 `33%`，因此低主频读出时必须显式考虑卷帘快门效应。
