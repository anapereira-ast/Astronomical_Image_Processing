"""CCD reduction for Ckoirama observations, refactored from working notebooks."""
from .processing import (PipelineConfig, load_config, create_master_bias,
    create_master_dark, create_master_flat, calibrate_science,
    remove_cosmics_fast, clean_calibrated_images, align_images,
    experimental_calibration)

__all__ = ["PipelineConfig", "load_config", "create_master_bias",
    "create_master_dark", "create_master_flat", "calibrate_science",
    "remove_cosmics_fast", "clean_calibrated_images", "align_images",
    "experimental_calibration"]
