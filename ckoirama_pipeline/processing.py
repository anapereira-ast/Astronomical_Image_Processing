"""Reusable procedures extracted from the original Ckoirama notebooks.

Important: The DARK combination is made from RAW darks (contains bias),
and the normal science calibration uses raw - master_dark, then /flat.
This intentionally preserves the supplied algorithms. Dark exposure and
science exposure MUST agree; no dark-time scaling is performed.
"""
from __future__ import annotations

import time
import tomllib
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.nddata import CCDData
from astropy.wcs import WCS
from ccdproc import Combiner
from scipy.ndimage import median_filter
from tqdm.auto import tqdm


@dataclass(frozen=True)
class PipelineConfig:
    project_root: Path
    raw_root: Path
    processed_root: Path
    filters: tuple[str, ...]
    expected_shape: tuple[int, int] | None
    align_reference_filter: str
    align_reference_image: str
    align_input_stage: str
    strict_dark_exposure: bool

    def raw(self, *parts: str) -> Path:
        return self.raw_root.joinpath(*parts)

    def output(self, *parts: str) -> Path:
        return self.processed_root.joinpath(*parts)


def load_config(config_file: str | Path = "config.toml") -> PipelineConfig:
    """Load project-relative paths. Works from any current directory."""
    config_file = Path(config_file).expanduser().resolve()
    with config_file.open("rb") as handle:
        raw = tomllib.load(handle)
    root = config_file.parent
    paths = raw["paths"]
    opts = raw.get("processing", {})
    align = raw.get("alignment", {})

    def resolve(value):
        path = Path(value).expanduser()
        return path.resolve() if path.is_absolute() else (root / path).resolve()

    shape = opts.get("expected_shape", [4096, 4096])
    return PipelineConfig(
        project_root=root,
        raw_root=resolve(paths["raw_data"]),
        processed_root=resolve(paths["processed_data"]),
        filters=tuple(str(f).lower() for f in opts.get("filters", ["g", "r", "i"])),
        expected_shape=tuple(shape) if shape else None,
        align_reference_filter=str(align.get("reference_filter", "r")).lower(),
        align_reference_image=str(align.get("reference_image", "")),
        align_input_stage=str(align.get("input_stage", "calibrated")).lower(),
        strict_dark_exposure=bool(opts.get("strict_dark_exposure", True)),
    )


def fits_files(folder: Path) -> list[Path]:
    """List FITS files in stable order; accept .fit, .fits, or .fts."""
    if not folder.is_dir():
        raise FileNotFoundError(f"Input directory not found: {folder}")
    return sorted((p for p in folder.iterdir() if p.is_file()
                   and p.suffix.lower() in {".fit", ".fits", ".fts"}),
                  key=lambda p: p.name.lower())


def _require_files(folder: Path, label: str) -> list[Path]:
    files = fits_files(folder)
    if not files:
        raise FileNotFoundError(f"No {label} FITS files found in: {folder}")
    return files


def _check_ccd(ccd: CCDData, path: Path, expected_shape: tuple[int, int] | None):
    if ccd.data is None or ccd.data.ndim != 2:
        raise ValueError(f"Image empty or not 2-D: {path}")
    if expected_shape and ccd.data.shape != expected_shape:
        raise ValueError(f"Unexpected shape {ccd.data.shape} in {path}; expected {expected_shape}")
    return ccd


def _read_ccd(path: Path, shape: tuple[int, int] | None) -> CCDData:
    return _check_ccd(CCDData.read(path, unit="adu"), path, shape)


def _save_ccd(ccd: CCDData, out: Path):
    out.parent.mkdir(parents=True, exist_ok=True)
    ccd.write(out, overwrite=True)
    print(f"Saved: {out}")
    return out


def create_master_bias(config: PipelineConfig) -> Path:
    """Median combination of raw biases; equivalent to BIAS_CODE.ipynb."""
    files = _require_files(config.raw("bias"), "BIAS")
    ccds = []
    for path in tqdm(files, desc="Reading BIAS"):
        try:
            ccds.append(_read_ccd(path, config.expected_shape))
        except (OSError, ValueError, TypeError) as exc:
            warnings.warn(f"Skipping invalid BIAS {path.name}: {exc}", stacklevel=2)
    if not ccds:
        raise ValueError("No valid BIAS frames to combine")
    bias = Combiner(ccds).median_combine()
    return _save_ccd(bias, config.output("masters", "master_bias.fit"))


def create_master_dark(config: PipelineConfig) -> Path:
    """Sigma clipping (3 sigma), then median of RAW darks; bias included."""
    files = _require_files(config.raw("dark"), "DARK")
    ccds, exposures = [], []
    for path in tqdm(files, desc="Reading DARK"):
        try:
            ccds.append(_read_ccd(path, config.expected_shape))
            exposure = ccds[-1].header.get("EXPTIME")
            exposures.append(float(exposure) if exposure is not None else None)
        except (OSError, ValueError, TypeError) as exc:
            warnings.warn(f"Skipping invalid DARK {path.name}: {exc}", stacklevel=2)
    if not ccds:
        raise ValueError("No valid DARK frames to combine")
    known = [e for e in exposures if e is not None]
    if len(known) > 1 and not np.allclose(known, known[0], atol=0.01, rtol=0):
        raise ValueError("DARK exposures have different EXPTIME: separate dark sets are required")
    combiner = Combiner(ccds)
    combiner.sigma_clipping(low_thresh=3, high_thresh=3, func=np.ma.median)
    dark = combiner.median_combine()
    dark.header["DARKBIAS"] = (True, "RAW master dark still includes bias")
    if len(known) == len(ccds):
        dark.header["EXPTIME"] = (known[0], "DARK exposure in seconds")
    else:
        warnings.warn("Some DARK frames lack EXPTIME; exposure matching cannot be verified", stacklevel=2)
    return _save_ccd(dark, config.output("masters", "master_dark.fit"))


def create_master_flat(config: PipelineConfig, filter_name: str) -> Path:
    """Bias subtract, median combine, normalize by image maximum (original)."""
    filter_name = filter_name.lower()
    files = _require_files(config.raw("flats", filter_name), f"FLAT {filter_name}")
    master_bias = _read_ccd(config.output("masters", "master_bias.fit"), config.expected_shape)
    corrected = []
    for path in tqdm(files, desc=f"Reading FLAT {filter_name}"):
        ccd = _read_ccd(path, config.expected_shape)
        corrected.append(ccd.subtract(master_bias))
    flat = Combiner(corrected).median_combine()
    maximum = float(np.max(flat.data))
    if not np.isfinite(maximum) or maximum <= 0:
        raise ValueError(f"Invalid flat maximum ({maximum}); flat cannot be normalized")
    flat.data = flat.data / maximum
    flat.header["FILTER"] = filter_name
    return _save_ccd(flat, config.output("masters", f"master_flat_{filter_name}.fit"))


def _check_dark_match(dark: CCDData, ccd: CCDData, label: str, strict: bool):
    dark_exp = dark.header.get("EXPTIME")
    image_exp = ccd.header.get("EXPTIME")
    if dark_exp is None or image_exp is None:
        warnings.warn(f"{label}: missing EXPTIME; verify dark and science exposures manually", stacklevel=2)
        return
    if not np.isclose(float(dark_exp), float(image_exp), atol=0.01, rtol=0):
        message = (f"{label}: science EXPTIME={image_exp} s differs from RAW master "
                   f"dark EXPTIME={dark_exp} s. No dark scaling is implemented.")
        if strict:
            raise ValueError(message + " Supply matching DARK frames, not just different scaling.")
        warnings.warn(message + " Results may be physically incorrect.", stacklevel=2)


def calibrate_science(config: PipelineConfig, filter_name: str) -> list[Path]:
    """(RAW science - RAW master dark) / maximum-normalized master flat."""
    filter_name = filter_name.lower()
    inputs = _require_files(config.raw("science", filter_name), f"science {filter_name}")
    dark = _read_ccd(config.output("masters", "master_dark.fit"), config.expected_shape)
    flat = _read_ccd(config.output("masters", f"master_flat_{filter_name}.fit"), config.expected_shape)
    maximum = float(np.max(flat.data))
    if not np.isfinite(maximum) or maximum <= 0 or np.any(flat.data == 0):
        raise ValueError(f"Invalid master flat for {filter_name}: max <= 0 or zero-valued pixels")
    normalized_flat = flat.divide(maximum)  # as in supplied first SCIENCE cell
    outputs = []
    for path in tqdm(inputs, desc=f"Calibrating {filter_name}"):
        ccd = _read_ccd(path, config.expected_shape)
        _check_dark_match(dark, ccd, path.name, config.strict_dark_exposure)
        calibrated = ccd.subtract(dark).divide(normalized_flat)
        calibrated.header.add_history("Raw master DARK subtraction; normalized FLAT division")
        outputs.append(_save_ccd(calibrated, config.output("calibrated", filter_name, path.name)))
    return outputs


def remove_cosmics_fast(image: np.ndarray, sigma: float = 5, box_size: int = 5) -> np.ndarray:
    """Original fast median-filter threshold method; NOT a validated cosmic-ray mask."""
    med = median_filter(image, size=box_size)
    diff = image - med
    std = np.std(diff)
    mask = diff > sigma * std
    cleaned = image.copy()
    cleaned[mask] = med[mask]
    return cleaned


def clean_calibrated_images(config: PipelineConfig, filter_name: str,
                            sigma: float = 5, box_size: int = 5) -> list[Path]:
    """Apply the original median replacement to already calibrated images only."""
    filter_name = filter_name.lower()
    inputs = _require_files(config.output("calibrated", filter_name), f"calibrated {filter_name}")
    outputs = []
    for path in tqdm(inputs, desc=f"Cleaning {filter_name}"):
        with fits.open(path, memmap=False) as hdul:
            data = hdul[0].data.astype(np.float32)
            header = hdul[0].header.copy()
        cleaned = remove_cosmics_fast(data, sigma=sigma, box_size=box_size)
        header.add_history(f"Fast median-filter pixel replacement sigma={sigma}, box={box_size}")
        out = config.output("cleaned", filter_name, path.name)
        out.parent.mkdir(parents=True, exist_ok=True)
        fits.writeto(out, cleaned, header=header, overwrite=True)
        outputs.append(out)
    return outputs


def _aligned_header(source_header: fits.Header, ref_header: fits.Header,
                    reference_name: str) -> fits.Header:
    """Keep source exposure metadata; use reference WCS on registered pixel grid."""
    new_header = source_header.copy()
    try:
        for key in WCS(source_header, relax=True).to_header(relax=True).keys():
            if key in new_header:
                del new_header[key]
    except Exception:
        warnings.warn("Could not fully parse source WCS for removal", stacklevel=2)
    try:
        ref_wcs = WCS(ref_header, relax=True)
        if ref_wcs.has_celestial:
            for key, value in ref_wcs.celestial.to_header(relax=True).items():
                new_header[key] = value
        else:
            warnings.warn("Reference has no celestial WCS; aligned output not sky-calibrated", stacklevel=2)
    except Exception as exc:
        warnings.warn(f"Reference WCS unavailable: {exc}", stacklevel=2)
    new_header["ALIGNED"] = (True, "Pixel registration with Astroalign")
    new_header["ALIGNREF"] = (reference_name[:68], "Reference image")
    new_header.add_history("Astroalign resampling into reference pixel grid")
    return new_header


def align_images(config: PipelineConfig) -> list[Path]:
    """Register g/r/i frames to one reference image (supports cross-filter)."""
    import astroalign as aa  # lazy import: earlier stages don't require this package

    stage = config.align_input_stage
    if stage not in {"calibrated", "cleaned"}:
        raise ValueError("alignment.input_stage must be 'calibrated' or 'cleaned'")
    reference_set = _require_files(config.output(stage, config.align_reference_filter),
                                   "alignment reference")
    if config.align_reference_image:
        reference = config.output(stage, config.align_reference_filter, config.align_reference_image)
        if reference not in reference_set:
            raise FileNotFoundError(f"Reference image not found: {reference}")
    else:
        reference = reference_set[0]
        warnings.warn(f"No reference_image configured; using first sorted image {reference.name}", stacklevel=2)
    data_ref = np.asarray(fits.getdata(reference), dtype=np.float64)
    header_ref = fits.getheader(reference)
    outputs = []
    for filter_name in config.filters:
        inputs = _require_files(config.output(stage, filter_name), f"{stage} {filter_name}")
        for path in tqdm(inputs, desc=f"Aligning {filter_name}"):
            raw = np.asarray(fits.getdata(path), dtype=np.float64)
            header = fits.getheader(path)
            if path == reference:
                aligned = raw
            else:
                aligned, _footprint = aa.register(raw, data_ref)
            out = config.output("aligned", filter_name, path.name)
            out.parent.mkdir(parents=True, exist_ok=True)
            fits.writeto(out, aligned,
                         header=_aligned_header(header, header_ref, reference.name),
                         overwrite=True)
            outputs.append(out)
    return outputs


def experimental_calibration(config: PipelineConfig, filter_name: str) -> list[Path]:
    """Preserve the alternative, exploratory algorithm from SCIENCE cell 2.

    NOT recommended as a calibrated scientific reduction: its dark scaling
    depends on scene brightness rather than exposure time.
    Output is isolated from normal calibrated files.
    """
    filter_name = filter_name.lower()
    bias = fits.getdata(config.output("masters", "master_bias.fit"))
    dark = fits.getdata(config.output("masters", "master_dark.fit"))
    flat = fits.getdata(config.output("masters", f"master_flat_{filter_name}.fit"))
    inputs = _require_files(config.raw("science", filter_name), f"science {filter_name}")
    outputs = []
    for path in tqdm(inputs, desc=f"EXPERIMENTAL calibration {filter_name}"):
        data = fits.getdata(path).astype(float)
        header = fits.getheader(path)
        col_pattern = np.mean(bias, axis=0)
        image_corrected = data - col_pattern
        scale_factor = np.mean(image_corrected) / np.mean(dark)
        image_corrected -= dark * scale_factor
        image_corrected /= flat
        header.add_history("EXPERIMENTAL column-bias and image-mean scaled-dark method")
        out = config.output("experimental", filter_name, path.name)
        out.parent.mkdir(parents=True, exist_ok=True)
        fits.writeto(out, image_corrected, header, overwrite=True)
        outputs.append(out)
    return outputs
