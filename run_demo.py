"""
End-to-End Demonstration of the Trolley-Mounted UHF/L-Band SFCW-GPR 3D Imaging Pipeline
Simulates a 4.0 m x 2.0 m outdoor test lane with buried metallic & PVC targets and executes
all 7 real-time DSP & Compressed Sensing stages.
"""

import numpy as np
from src.dsp.simulator import SFCWGPRSimulator, SubsurfaceTarget
from src.dsp.calibration import VectorCalibrator
from src.dsp.clutter_removal import svd_clutter_removal
from src.dsp.range_profile import sfcw_to_range_profile, compute_theoretical_metrics
from src.dsp.permittivity import estimate_permittivity_sharpness
from src.dsp.migration import kirchhoff_migrate_2d, kirchhoff_migrate_3d
from src.dsp.compressed_sensing import reconstruct_sparse_3d_cscan, compute_ssim_3d
from src.ml.classifier import SubsurfaceMaterialClassifier
from src.gui.live_dashboard import render_survey_results


def main():
    print("=" * 72)
    print("Trolley-Mounted UHF/L-Band SFCW-GPR 3D Imaging Pipeline (0.4 - 2.0 GHz)")
    print("WSI & 6G Lab, SRM University-AP | IEEE RadarConf'27")
    print("=" * 72)

    # 1. Configure Survey Grid (4.0 m x 2.0 m test lane)
    true_eps_r = 4.0
    sim = SFCWGPRSimulator(f_min=0.4e9, f_max=2.0e9, df=8.0e6, eps_r=true_eps_r, antenna_height=0.10, snr_db=28.0)
    delta_r, r_max = compute_theoretical_metrics(bandwidth_hz=1.6e9, df_hz=8.0e6, eps_r=true_eps_r)
    print(f"[Specs] Theoretical Range Resolution: {delta_r * 100:.2f} cm | Max Range: {r_max:.2f} m")

    x_coords = np.arange(0.0, 4.01, 0.04)  # 4 cm step for fast demo (1 cm in field)
    y_coords = np.arange(0.0, 2.01, 0.125) # 17 cross-track trolley lanes
    z_coords = np.linspace(0.10, 1.50, 71)

    # Define buried targets matching Fig. 2(b)
    targets = [
        SubsurfaceTarget(
            name="Metallic Water Main",
            material="metallic",
            shape="pipe_y",
            x=2.20,
            y=1.00,
            depth=0.80,
            radius=0.08,
            reflectivity=-0.95 + 0.0j,
        ),
        SubsurfaceTarget(
            name="PVC Conduit / Void",
            material="pvc",
            shape="sphere",
            x=1.05,
            y=0.75,
            depth=0.80,
            radius=0.10,
            reflectivity=0.42 + 0.05j,
        ),
    ]

    print("[Step 0] Simulating multi-lane 3D SFCW-GPR survey cube...")
    raw_cube = sim.simulate_3d_survey(x_coords, y_coords, targets, seed=42)

    # Stage 1: Vector Calibration
    calibrator = VectorCalibrator(h_sys_ref=sim.h_sys)
    cal_cube = calibrator.calibrate(raw_cube)
    print("[Stage 1] SOLT / 30 dB Loopback Vector Calibration complete.")

    # Stage 2 & 3: SVD Clutter Suppression + Kaiser-Windowed IFFT across all lanes
    svd_freq_cube = np.zeros_like(cal_cube)
    for m in range(len(y_coords)):
        svd_freq_cube[m] = svd_clutter_removal(cal_cube[m], num_components_to_remove=2)

    raw_profiles, two_way_time_s, _ = sfcw_to_range_profile(cal_cube, df_hz=8.0e6, eps_r=true_eps_r)
    clean_profiles, _, depth_axis_m = sfcw_to_range_profile(svd_freq_cube, df_hz=8.0e6, eps_r=true_eps_r)
    print("[Stage 2-3] SVD Ground-Bounce Suppression & Kaiser-Windowed IFFT complete.")

    # Stage 4: Blind Permittivity (epsilon_r) Estimation on center lane
    center_lane_idx = len(y_coords) // 2
    est_eps_r, _ = estimate_permittivity_sharpness(
        b_scan=clean_profiles[center_lane_idx],
        x_coords=x_coords,
        two_way_time_s=two_way_time_s,
        antenna_height_m=0.10,
    )
    print(f"[Stage 4] Blind Permittivity Estimate: eps_r = {est_eps_r:.2f} (Ground Truth: {true_eps_r:.2f})")

    # Stage 5: 2D & 3D Kirchhoff Back-Projection Migration
    migrated_2d = kirchhoff_migrate_2d(
        b_scan=clean_profiles[center_lane_idx],
        x_coords=x_coords,
        z_coords=z_coords,
        two_way_time_s=two_way_time_s,
        eps_r=est_eps_r,
    )
    vol_3d = kirchhoff_migrate_3d(
        c_scan_cube=clean_profiles,
        x_coords=x_coords,
        y_coords=y_coords,
        z_coords=z_coords,
        two_way_time_s=two_way_time_s,
        eps_r=est_eps_r,
    )
    vol_3d_mag = np.abs(vol_3d)
    print("[Stage 5] Wheel-Encoder-Synced 2D & 3D Kirchhoff Migration complete.")

    # Stage 6: Sparse 3D C-Scan Recovery via FISTA (50% sub-sampled lanes)
    surveyed_lanes = np.arange(0, len(y_coords), 2)  # 50% of trolley lanes
    subsampled_vol, fista_vol = reconstruct_sparse_3d_cscan(
        vol_3d_mag=vol_3d_mag,
        surveyed_lane_indices=surveyed_lanes,
        lam=0.012,
        n_iter=80,
    )
    ssim_val = compute_ssim_3d(vol_3d_mag, fista_vol)
    print(f"[Stage 6] FISTA L1 Compressed Sensing (50% lanes) SSIM = {ssim_val:.4f} (Target >= 0.85)")

    # Stage 7: Target Localization, Classification & Visualization
    classifier = SubsurfaceMaterialClassifier(metallic_amp_threshold=0.55)
    norm_vol = fista_vol / (np.max(fista_vol) + 1e-12)
    iz_target = int(np.argmin(np.abs(z_coords - 0.80)))

    # Inspect metallic pipe region (x ~ 2.20 m) and PVC target region (x ~ 1.05 m)
    ix_metal = int(np.argmin(np.abs(x_coords - 2.20)))
    iy_metal = center_lane_idx
    det_metal = classifier.classify_voxel(
        vol_3d[iz_target, iy_metal, ix_metal],
        norm_vol[iz_target, iy_metal, ix_metal],
        x_coords[ix_metal],
        y_coords[iy_metal],
        z_coords[iz_target],
    )

    ix_pvc = int(np.argmin(np.abs(x_coords - 1.05)))
    iy_pvc = int(np.argmin(np.abs(y_coords - 0.75)))
    det_pvc = classifier.classify_voxel(
        vol_3d[iz_target, iy_pvc, ix_pvc],
        norm_vol[iz_target, iy_pvc, ix_pvc],
        x_coords[ix_pvc],
        y_coords[iy_pvc],
        z_coords[iz_target],
    )

    print("[Stage 7] Target Detections:")
    for det in [det_metal, det_pvc]:
        print(f"  -> ({det.x_m:.2f} m, {det.y_m:.2f} m, z={det.depth_m:.2f} m): {det.material_label} [conf={det.confidence:.2f}]")

    bscan_fig, cscan_fig = render_survey_results(
        output_dir="output",
        depth_axis_m=depth_axis_m,
        x_coords=x_coords,
        y_coords=y_coords,
        z_coords=z_coords,
        raw_bscan_mag=np.abs(raw_profiles[center_lane_idx]),
        svd_bscan_mag=np.abs(clean_profiles[center_lane_idx]),
        migrated_bscan_mag=np.abs(migrated_2d),
        dense_cscan_slice=vol_3d_mag[iz_target],
        subsampled_cscan_slice=subsampled_vol[iz_target],
        fista_cscan_slice=fista_vol[iz_target],
        slice_depth_m=z_coords[iz_target],
        ssim_score=ssim_val,
    )
    print(f"[Output] Saved visualizations to: {bscan_fig} and {cscan_fig}")


if __name__ == "__main__":
    main()
