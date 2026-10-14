from fsglib.extract.quality import compute_blend_multipeak_likelihood


def test_single_compact_peak_has_low_blend_likelihood():
    score, components = compute_blend_multipeak_likelihood(
        {
            "blend_flag": False,
            "num_local_peaks": 1,
            "local_peaks": [{"x_pix": 5, "y_pix": 5, "peak": 100.0, "snr": 50.0}],
            "centroid_sigma_radial_pix": 0.05,
            "shape_ellipticity": 0.05,
            "shape_fwhm_pix": 2.0,
            "shape_sharpness": 1.0,
            "shape_roundness": 0.05,
        },
        area=20,
    )

    assert score < 0.05
    assert components["num_local_peaks"] == 1


def test_two_comparable_local_peaks_raise_blend_likelihood():
    score, components = compute_blend_multipeak_likelihood(
        {
            "blend_flag": True,
            "num_local_peaks": 2,
            "local_peaks": [
                {"x_pix": 5, "y_pix": 5, "peak": 100.0, "snr": 50.0},
                {"x_pix": 7, "y_pix": 5, "peak": 70.0, "snr": 35.0},
            ],
            "centroid_sigma_radial_pix": 0.12,
            "shape_ellipticity": 0.10,
            "shape_fwhm_pix": 2.3,
            "shape_sharpness": 1.0,
            "shape_roundness": 0.10,
        },
        area=30,
    )

    assert score >= 0.45
    assert components["secondary_peak_ratio_score"] == 0.7


def test_many_local_peaks_and_shape_anomalies_are_high_risk():
    score, components = compute_blend_multipeak_likelihood(
        {
            "blend_flag": True,
            "num_local_peaks": 5,
            "local_peaks": [
                {"x_pix": 5, "y_pix": 5, "peak": 100.0, "snr": 50.0},
                {"x_pix": 6, "y_pix": 5, "peak": 80.0, "snr": 40.0},
                {"x_pix": 7, "y_pix": 5, "peak": 50.0, "snr": 25.0},
                {"x_pix": 8, "y_pix": 5, "peak": 30.0, "snr": 15.0},
                {"x_pix": 9, "y_pix": 5, "peak": 20.0, "snr": 10.0},
            ],
            "centroid_sigma_radial_pix": 0.35,
            "shape_ellipticity": 0.60,
            "shape_fwhm_pix": 6.0,
            "shape_sharpness": 3.0,
            "shape_roundness": 0.50,
        },
        area=160,
    )

    assert score >= 0.75
    assert components["num_peaks_score"] == 1.0


def test_missing_fields_are_safe_defaults():
    score, components = compute_blend_multipeak_likelihood(None)

    assert score == 0.0
    assert components["num_local_peaks"] == 0