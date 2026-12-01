"""Small synthetic-data smoke tests: do not require real Ckoirama frames."""
import numpy as np
from astropy.io import fits
from ckoirama_pipeline import (
    load_config, create_master_bias, create_master_dark, create_master_flat,
    calibrate_science, remove_cosmics_fast,
)

def test_median_replacement_preserves_unflagged_pixels():
    data = np.full((20, 20), 10.0)
    data[10, 10] = 1000.0
    cleaned = remove_cosmics_fast(data, sigma=5, box_size=5)
    assert cleaned[10, 10] == 10.0
    assert cleaned[0, 0] == 10.0

def test_calibration_matches_legacy_math(tmp_path):
    for folder in ["bias", "dark", "flats/r", "science/r"]:
        (tmp_path / "raw" / folder).mkdir(parents=True)
    config_path = tmp_path / "config.toml"
    config_path.write_text("""[paths]
raw_data = "raw"
processed_data = "processed"
[processing]
filters = ["r"]
expected_shape = [8, 8]
strict_dark_exposure = true
[alignment]
reference_filter = "r"
reference_image = ""
input_stage = "calibrated"
""")
    header = fits.Header()
    header["EXPTIME"] = 120.0
    for i, value in enumerate([10.0, 12.0, 11.0]):
        fits.writeto(tmp_path / "raw" / "bias" / f"bias_{i}.fit",
                     np.full((8,8), value), overwrite=True)
    for i, value in enumerate([15.0, 16.0, 14.0]):
        fits.writeto(tmp_path / "raw" / "dark" / f"dark_{i}.fit",
                     np.full((8,8), value), header, overwrite=True)
    pattern = np.ones((8,8))
    pattern[0,0] = 2.0
    for i, value in enumerate([110.0, 120.0, 130.0]):
        fits.writeto(tmp_path / "raw" / "flats" / "r" / f"flat_{i}.fit",
                     value * pattern + 11.0, overwrite=True)
    fits.writeto(tmp_path / "raw" / "science" / "r" / "science.fit",
                 np.full((8,8), 1200.0), header, overwrite=True)
    cfg = load_config(config_path)
    create_master_bias(cfg)
    create_master_dark(cfg)
    create_master_flat(cfg, "r")
    outputs = calibrate_science(cfg, "r")
    bias = fits.getdata(cfg.output("masters", "master_bias.fit"))
    dark = fits.getdata(cfg.output("masters", "master_dark.fit"))
    flat = fits.getdata(cfg.output("masters", "master_flat_r.fit"))
    expected = (1200.0 - dark) / (flat / np.max(flat))
    assert np.allclose(fits.getdata(outputs[0]), expected)
    assert np.isclose(np.median(bias), 11.0)
    assert fits.getheader(outputs[0])["EXPTIME"] == 120.0
