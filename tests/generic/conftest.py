"""
    The ``fast`` subset of tests/generic (molass-library#389): pure-logic tests and tests on bundled
    simulated data that need no local data (no ``local_settings.py``, no Dropbox) and take seconds
    (about 1.5 minutes in all).  CI runs it on every push: ``pytest tests/generic -m fast``.
    The full suite (about 35 minutes, needs the local data) is ``pytest tests/tutorial tests/generic``.

    To add a module, append its path (relative to this folder, without ``.py``) to FAST_MODULES.
"""
import pytest

FAST_MODULES = {
    "005_Version/test_010_Version",
    "005_Version/test_020_numba_parallel_start",
    "005_Version/test_020_version_info_378",
    "005_Version/test_030_environment_report",
    "007_Options/test_010_Options",
    "007_Options/test_020_progress_switch_375",
    "007_Options/test_030_text_progress_bar_256",
    "010_DataObjects/test_020_RgCurve_i0",
    "010_DataObjects/test_030_did_you_mean",
    "010_DataObjects/test_040_peak_shape_431",
    "010_DataObjects/test_075_curve_lazy_max_458",
    "010_DataObjects/test_078_rg_axis_459",
    "020_DataUtils/test_020_DropboxSync",
    "020_DataUtils/test_030_inventory_430",
    "110_Trimming/test_020_anomaly_handler",
    "130_Mapping/test_020_peak_matcher",
    "130_Mapping/test_030_subframe_peaks",
    "130_Mapping/test_040_mapping_vocabulary",
    "130_Mapping/test_050_mapping_resolution",
    "130_Mapping/test_060_simulator",
    "130_Mapping/test_070_peak_core_valley",
    "130_Mapping/test_080_mapping_quality_371",
    "130_Mapping/test_085_width_check_455",
    "130_Mapping/test_090_simulate_tiny_387",
    "200_LRF/test_020_BoundedLrf",
    "200_LRF/test_060_ai_friendliness_343_347",
    "200_LRF/test_060_proportional_degenerate",
    "200_LRF/test_090_proportional_boundaries",
    "200_LRF/test_110_quick_options",
    "200_LRF/test_112_rgcurve_repr",
    "200_LRF/test_113_rgcurve_reliable_361",
    "200_LRF/test_114_continuity_report_370",
    "200_LRF/test_115_rg_helpers_and_shape_cache_374_377",
    "200_LRF/test_116_residual_report_392",
    "200_LRF/test_120_interparticle_frames_415",
    "200_LRF/test_130_soft_bounded_lrf",
    "200_LRF/test_140_rg_conventions_419",
    "200_LRF/test_150_rank2_report_420",
    "200_LRF/test_160_correct_interparticle_414",
    "200_LRF/test_170_findings_423",
    "200_LRF/test_260_get_pr_200",
    "200_LRF/test_270_r_matrix_447",
    "200_LRF/test_180_second_direction_417",
    "200_LRF/test_190_fit_quality_427",
    "200_LRF/test_240_named_matrices_444_445",
    "200_LRF/test_250_load_analysis_notice_446",
    "210_Ranks/test_070_scd_helpers_453",
    "210_Ranks/test_215_title_ranks",
    "215_Homogeneity/test_215_Homogeneity",
    "230_ErrorModel/test_010_sedlak_390",
    "230_ErrorModel/test_020_error_scale_416",
    "810_VoxelSpace/test_010_shapes",
    "910_DENSS/test_020_denss_detector",
    "test_log_streams",
}

# Tests that take more than about 30 s (molass-library#422): (module, test function), all parametrizations.
# `pytest tests/generic -m "not slow"` leaves them out; the durations are in tests/generic/README.md.
SLOW_TESTS = {
    ("210_Ranks/test_040_getter_order_independence", "test_getters_are_order_independent"),   # 259 s (rank2), 157 s (rank1)
    ("210_Ranks/test_010_Ranks", "test_010_compute_scds"),                                      # 44 s
    ("210_Ranks/test_075_scds_452_453", "test_scds_of_a_decomposition_made_with_proportions_452"),
    ("210_Ranks/test_075_scds_452_453", "test_scds_of_three_components_with_a_narrow_one_453"),
    ("210_Ranks/test_075_scds_452_453", "test_scds_of_four_components_are_one_per_component_453"),
    ("210_Ranks/test_030_rg_call_order", "test_get_rgs_independent_of_call_order"),             # 33-60 s
    ("200_LRF/test_210_propagated_error_440", "test_pe_against_the_scatter_over_noise_draws_in_the_pipeline"),   # about 40 s (8 pipeline runs)
}


def pytest_report_header(config):
    """The versions and the BLAS kernel, so that a failure that differs between machines can be told from a regression (molass-library#386)."""
    from molass import version_info
    return str(version_info()).splitlines()


def pytest_configure(config):
    config.addinivalue_line("markers", "fast: runs in seconds on bundled data (see FAST_MODULES); CI runs it on every push")
    config.addinivalue_line("markers", "slow: takes more than 30 s (see SLOW_TESTS); skip with -m 'not slow'")


def pytest_collection_modifyitems(items):
    for item in items:
        path = item.path.as_posix()
        if "/tests/generic/" not in path:
            continue
        module = path.split("/tests/generic/", 1)[1].removesuffix(".py")
        if module in FAST_MODULES:
            item.add_marker(pytest.mark.fast)
        if (module, item.originalname) in SLOW_TESTS:
            item.add_marker(pytest.mark.slow)
