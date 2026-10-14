import json
from pathlib import Path
import numpy as np
from astropy.io import ascii
 

'''
如果你要统计 /home/liyang/ETguider/fsglib/output/Test_addbright/transit_full_single_100times/full_single_01/joint_multiframe/ 下的文件，建议这样操作：

1. 修改脚本开头 result_dir 变量为你的目标目录的上一层目录（即 joint_multiframe 的上一级）：
result_dir = Path("/home/liyang/ETguider/fsglib/output/Test_addbright/transit_full_single_100times/full_single_01")

2. 检查 joint_multiframe 目录下的文件名格式，确保是 guide_full_newjit_allmag_result_joint_f0000.json 这种。如果不是，需要把 for 循环里的文件名格式 f-string 改成你的实际文件名格式。

3. 运行脚本 python analyze_joint_multiframe_results.py，脚本会自动读取 joint_multiframe 目录下的所有符合格式的 JSON 文件，提取统计数据并输出。
例如输出的 csv 会在
result_dir / "joint_100frame_summary.csv"
'''
result_dir = Path("/home/liyang/ET7/Results/Microlens/Attitude_jit0p12/Def0_jit0p12_Neighb_phot/microlens_att_01")

# result_dir = Path("/home/liyang/ET7/Results/Microlens/AttitudeAlgorithm/ly6_jit0p6_addNeighb_att/microlens_att_01")
n_frames = 50

# cluster_mount/Transit/AttitudeAlgorithm/guide_full_1min_100times_11p5m/transit_att_03

# 统计量
frame_indices = []
matched_stars = []
centroid_rms = []
centroid_std = []
los_total_rms = []
attitude_total_error = []
attitude_non_roll = []
attitude_roll = []
centroid_mean = []
centroid_std = []

for frame_index in range(n_frames):
    frame_indices.append(frame_index)
    # result_path = result_dir / f"joint_multiframe/microlens_suffix_01_result_joint_f{frame_index:04d}.json"
    result_path = result_dir / f"joint_multiframe/microlens_suffix_01_result_joint_f{frame_index:04d}.json"
    if not result_path.exists():
        print(f"Missing: {result_path}")
        continue
    with open(result_path, "r", encoding="utf-8") as f:
        result = json.load(f)
    # 匹配星数
    matched_stars.append(result["solution"]["num_matched"])
    # 质心误差
    try:
        centroid_rms.append(result["error_audit"]["summary"]["centroid_error_detector_pix"]["rms_radial"])
        centroid_mean.append(result["error_audit"]["summary"]["centroid_error_detector_pix"]["mean_radial"])
        # centroid_std.append(result["error_audit"]["summary"]["centroid_error_detector_pix"]["std_radial"])
        centroid_std.append((result["error_audit"]["summary"]["centroid_error_detector_pix"]["rms_radial"]**2 - result["error_audit"]["summary"]["centroid_error_detector_pix"]["mean_radial"]**2) **0.5)
    except Exception:
        centroid_rms.append(np.nan)
        centroid_mean.append(np.nan)
        centroid_std.append(np.nan)
    # 方向矢量传播后的LOS总RMS
    try:
        los_total_rms.append(result["error_audit"]["summary"]["body_error_total_arcsec"]["rms"])
    except Exception:
        los_total_rms.append(np.nan)
    # 姿态误差分解
    try:
        delta = result["error_audit"]["summary"]["counterfactual_solutions"]["delta_components"]["current_to_frame_truth"]
        attitude_total_error.append(delta["total_arcsec"])
        attitude_non_roll.append(delta["non_roll_arcsec"])
        attitude_roll.append(delta["roll_arcsec"])
    except Exception:
        attitude_total_error.append(np.nan)
        attitude_non_roll.append(np.nan)
        attitude_roll.append(np.nan)
 

# 输出统计结果
print("=== 统计结果 ===")
print(result_dir)
print(f"帧数: {len(matched_stars)}")
print(f"平均匹配星数: {np.nanmean(matched_stars):.2f}")
print(f"单帧质心RMS均值 (pix): {np.nanmean(centroid_rms):.4f}")
print(f"单帧质心Mean均值 (pix): {np.nanmean(centroid_mean):.4f}")
print(f"单帧质心Std均值 (pix): {np.nanmean(centroid_std):.4f}")
print(f"单帧质心Mean标准差 (pix): {np.nanstd(centroid_mean):.4f}")
print(f"平均LOS总RMS (arcsec): {np.nanmean(los_total_rms):.4f}")
print(f"平均姿态总角差 (arcsec): {np.nanmean(attitude_total_error):.4f}")
print(f"平均姿态总角差std (arcsec): {np.nanstd(attitude_total_error):.4f}")
print(f"平均非旋向分量 (arcsec): {np.nanmean(attitude_non_roll):.4f}")
print(f"平均旋向分量 (arcsec): {np.nanmean(attitude_roll):.4f}")
print(f"平均非旋向分量std (arcsec): {np.nanstd(attitude_non_roll):.4f}")
print(f"平均旋向分量std (arcsec): {np.nanstd(attitude_roll):.4f}")


ascii.write([frame_indices,matched_stars, centroid_rms, centroid_mean, centroid_std, los_total_rms, attitude_total_error, attitude_non_roll, attitude_roll],names=["frame_index","matched_stars", "centroid_rms_pix", "centroid_mean_pix", "centroid_std_pix", "los_total_rms_arcsec", "attitude_total_error_arcsec", "attitude_non_roll_arcsec", "attitude_roll_arcsec"], format="csv", output=result_dir / f"joint_32frame_att_summary.csv",overwrite=True)