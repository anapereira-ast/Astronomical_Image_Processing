# Ckoirama Image Processing

This repository provides the image-processing routines developed for observations at **Ckoirama Observatory, Chile**. The project uses Python and Jupyter notebooks to calibrate and align astronomical CCD images stored in FITS format. It is organized as a reproducible example based on observations of **NGC 300**, but the same workflow can be applied to other galaxies and astronomical targets when suitable calibration frames are available.

The original computational methods have been preserved as closely as possible. Reusable Python functions, a shared configuration file, and numbered notebooks make it easier to run the reduction on a different computer or dataset.

## Data Processing Basics

### What is a CCD?

A **charge-coupled device (CCD)** is a light-sensitive detector widely used in astronomical imaging. Incoming photons generate electric charge in the detector's pixels. During an exposure, that charge accumulates and is then read out as a digital image, commonly expressed in **analog-to-digital units (ADU)**.

The recorded pixel values contain more than light from the astronomical target: they also include an electronic offset, thermally generated charge, and differences in pixel sensitivity. **CCD calibration** aims to correct these instrumental contributions before the images are analyzed.

### Bias, dark, flat, and science frames

| Frame | How it is acquired | Exposure time | Why it is needed |
| --- | --- | --- | --- |
| **Bias** | Detector readout with no incident light | Zero or the shortest possible exposure | Measures the electronic offset and readout pattern. Multiple bias frames are combined into a *master bias*. |
| **Dark** | Shutter closed / no incident light | Must match the science exposures for this workflow | Measures the thermal signal plus the electronic bias. Multiple raw darks are combined into a *master dark*. |
| **Flat field** | An approximately uniform illumination of the optical system, **for each filter** (`g`, `r`, `i`) | Adjusted to obtain a strong but unsaturated signal; may differ by filter | Corrects pixel-to-pixel sensitivity differences, vignetting, and some dust-related illumination patterns. |
| **Science** | Telescope pointing at the target, observed through a selected filter | Chosen for the target brightness, observing conditions, and detector response | Contains the astronomical signal to be calibrated and aligned. |

**Which calibration frames depend on the filter?** Flat fields must be acquired for each science filter and for the relevant optical configuration. Bias and dark frames generally do **not** need separate versions for each filter; they depend instead on detector conditions such as temperature, gain, readout mode, and (for darks) exposure time. Avoid mixing incompatible detector settings.

**Exposure time and image saturation.** Longer science exposures can improve the detection of faint objects, but bright sources may reach the detector's saturation limit. When a pixel accumulates more charge than it can hold, excess charge can spill into neighboring pixels, often along a CCD column. This is called **blooming** or **bleeding**. It is not caused by exceeding one universal maximum exposure time: saturation depends on the brightness of the source, the detector's full-well capacity, and the exposure duration. Anti-blooming CCD designs can reduce this effect.

![CCD blooming comparison](docs/images/ccd_blooming_reference.png)

*Example of CCD blooming: (a) a saturated bright star produces a long vertical streak; (b) the streak is reduced with an anti-blooming CCD. Literature illustration (not an observation from Ckoirama). Figure credited to Neely & Janesick (1993), as reproduced in Howell, **Handbook of CCD Astronomy**, Fig. 2.6. **Check reproduction rights before distributing this third-party figure in a public repository.***

### How CCD calibration works in this repository

The main reduction uses a **raw master dark that still includes the bias signal**, so the science images are not also bias-subtracted separately. For a science image obtained with a matching dark exposure:

$$
I_{\mathrm{calibrated}} = \frac{I_{\mathrm{science}} - D_{\mathrm{master,raw}}}{F_{\mathrm{master,normalized}}}.
$$

The master bias is instead used when constructing the master flats. The current routines preserve the original flat-field choice: a median-combined, bias-corrected flat normalized by its **maximum** value. This is reproducible but sensitive to unusually bright or defective pixels; a more robust normalization is a possible future improvement.

> **Important:** No dark-exposure scaling is implemented. The raw dark and science frames should have matching exposure times and compatible detector settings. The code checks the FITS `EXPTIME` values when available. Do not subtract the master bias *again* from science frames when also subtracting this raw master dark.

## Processing workflow

```text
RAW BIAS ─────────────────> median combine ──> master_bias.fit ───┐
                                                                  │
RAW DARK ───────────> 3σ clipping + median ──> master_dark.fit ──┤
                                             (contains bias)     │
RAW FLAT (per filter) ──> subtract master BIAS ──> median ──> max-normalize
                                                             │
                                              master_flat_g/r/i.fit
                                                             │
RAW SCIENCE (per filter) ──> (science - master_dark) / master_flat
                                                  │
                                          calibrated FITS
                                                  │
                          ┌───────────────────────┴────────────────┐
                          │                                        │
                      default                              optional cleaning
                          │                                (median filter)
                          │                                        │
                          └───────────> Astroalign <──────────────┘
                                         │
                               aligned FITS (g/r/i)
```

The standard processing sequence is **master bias → master dark → master flats → calibrated science images → image alignment**. An optional median-based pixel-cleaning stage is available between calibration and alignment. Because it can modify real compact sources, it is **disabled by default**. Alignment with `astroalign` registers images to a common pixel grid; it does not, by itself, guarantee an independently validated astrometric solution.

## Example dataset: NGC 300

The worked example uses an archive named **`2025_11_14.zip`**, shared separately from the source code.

**[Download the example observations from Google Drive](https://drive.google.com/drive/folders/12UB2Y8OeYVv2UReYrtoODFjVOmViG0tW?usp=sharing)**

1. Open the Google Drive folder and locate `2025_11_14.zip`.
2. Download the ZIP archive and extract it locally. On macOS or Windows, you can usually double-click the archive; on Linux/macOS, `unzip 2025_11_14.zip` is another option.
3. Inspect the extracted FITS files and identify their frame type, filter, exposure time, and detector setup. **The archive is not automatically sorted by the pipeline**: place the relevant files in the folders shown below.
4. Use the supplied NGC 300 frames, or substitute your own scientifically compatible CCD observations. The reduction functions are not specific to the target galaxy.

**For the dataset owner:** To let other people download without editing the originals, share the Drive folder as **Anyone with the link → Viewer** and keep downloading enabled. School/work account policies may impose additional restrictions. Test the link in a private browser window before publishing it.

### Required input folder structure

Place the extracted FITS files inside the repository as follows:

```text
data/raw/
├── bias/                 # raw bias images (.fit / .fits / .fts)
├── dark/                 # raw dark images
├── flats/
│   ├── g/                # g-band flats
│   ├── r/                # r-band flats
│   └── i/                # i-band flats
└── science/
    ├── g/                # g-band NGC 300 science images
    ├── r/                # r-band NGC 300 science images
    └── i/                # i-band NGC 300 science images
```

**Before running:** Do not combine science frames taken with different dark exposure times into one calibration batch with a single unscaled master dark. If the archive contains several science exposure times, process each exposure-time group separately with the corresponding dark frames, keeping its outputs separate. All inputs must be two-dimensional FITS images and use a compatible detector configuration. The default expected image size is `4096 × 4096` pixels; this is configurable for other detectors.

## Installation

**Requirements:** Git, Python **3.11–3.13** (recommended), and enough local storage and RAM for the FITS images. A virtual environment is recommended.

### 1. Download the code

```bash
git clone https://github.com/anapereira-ast/Ckoirama_Image_Processing_Obs.git
cd Ckoirama_Image_Processing_Obs
```

Alternatively, on GitHub choose **Code → Download ZIP**, extract the repository, and open a terminal in the extracted folder.

### 2. Set up Python

On **macOS / Linux**:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

On **Windows PowerShell**:

```powershell
py -3 -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

The main dependencies include `numpy`, `astropy`, `ccdproc`, `scipy`, `astroalign`, `matplotlib`, `tqdm`, and JupyterLab. They are installed from the included `requirements.txt` file.

### 3. Configure the processing

Edit **`config.toml`**, located in the repository root:

```toml
[paths]
raw_data = "data/raw"
processed_data = "data/processed"

[processing]
filters = ["g", "r", "i"]
expected_shape = [4096, 4096]
strict_dark_exposure = true

[alignment]
input_stage = "calibrated"
reference_filter = "r"
reference_image = ""
```

- `filters`: filters to process. Change these to match your data.
- `expected_shape`: detector image size, or `[]` to disable the exact-size check.
- `strict_dark_exposure`: rejects known dark/science `EXPTIME` mismatches when `true` (recommended).
- `reference_filter`: which filter supplies the alignment reference.
- `reference_image`: exact filename of a suitable calibrated FITS image in that filter; leave empty to select the first filename alphabetically. **For scientific analysis, explicitly choose a good reference image.**
- `input_stage`: `"calibrated"` (default) or `"cleaned"` if optional cleaning has been run.

Relative paths in `config.toml` are resolved from the configuration file's directory.

## Running the processing routines

### Option A — Command line (entire workflow)

From the repository root, with the Python environment activated and the FITS files in place:

```bash
python scripts/run_pipeline.py --step all
```

This runs the standard stages in order and **does not perform optional pixel cleaning**.

To run the stages individually:

```bash
python scripts/run_pipeline.py --step bias
python scripts/run_pipeline.py --step dark
python scripts/run_pipeline.py --step flat
python scripts/run_pipeline.py --step calibrate
python scripts/run_pipeline.py --step align
```

For a particular filter, for example `g`:

```bash
python scripts/run_pipeline.py --step flat --filter g
python scripts/run_pipeline.py --step calibrate --filter g
```

To make **optional cleaned copies** of the calibrated images:

```bash
python scripts/run_pipeline.py --step clean
```

To align those cleaned files instead of the original calibrated files, change `input_stage` to `"cleaned"` in `config.toml` and then run the alignment step. Cleaning does **not** overwrite the calibrated images.

### Option B — Jupyter notebooks

Run:

```bash
jupyter lab
```

Open the numbered notebooks inside `notebooks/` and run them in order:

1. `01_master_bias.ipynb` — combine bias images.
2. `02_master_dark.ipynb` — combine raw dark images with 3σ clipping.
3. `03_master_flats.ipynb` — create separate master flats for `g`, `r`, and `i`.
4. `04_calibrate_science.ipynb` — calibrate the raw science frames.
5. `05_optional_pixel_cleaning.ipynb` — optional; inspect results carefully.
6. `06_align_images.ipynb` — align the selected input stage to the reference image.

The notebooks import reusable functions from `ckoirama_pipeline/processing.py`. The **`experimental/alternate_calibration.ipynb`** notebook contains a separate exploratory method from the original work and is **not** part of the recommended reduction sequence.

## Output files

The scripts write their products to `data/processed/`:

```text
data/processed/
├── masters/
│   ├── master_bias.fit
│   ├── master_dark.fit
│   ├── master_flat_g.fit
│   ├── master_flat_r.fit
│   └── master_flat_i.fit
├── calibrated/
│   ├── g/
│   ├── r/
│   └── i/
├── cleaned/               # optional, organized by filter
│   ├── g/
│   ├── r/
│   └── i/
└── aligned/
    ├── g/
    ├── r/
    └── i/
```

Raw input FITS files are not overwritten. **Processed files with the same names are overwritten on reruns**, so keep copies of any important intermediate results. The project does not automatically stack the aligned frames into a final deep image.

## Repository structure

```text
Ckoirama_Image_Processing_Obs/
├── README.md
├── config.toml                  # paths, filters, image size, alignment reference
├── requirements.txt            # Python dependencies
├── requirements-dev.txt        # test dependencies
├── ckoirama_pipeline/
│   ├── __init__.py
│   └── processing.py            # reusable reduction functions
├── scripts/
│   └── run_pipeline.py         # command-line runner
├── notebooks/
│   ├── 01_master_bias.ipynb
│   ├── 02_master_dark.ipynb
│   ├── 03_master_flats.ipynb
│   ├── 04_calibrate_science.ipynb
│   ├── 05_optional_pixel_cleaning.ipynb
│   ├── 06_align_images.ipynb
│   └── experimental/
│       └── alternate_calibration.ipynb
├── data/                       # local raw and processed FITS (not committed)
├── docs/
│   ├── images/
│   ├── WORKFLOW_ES.md
│   └── REVIEW_NOTES.md
└── tests/
    └── test_pipeline.py
```

## Verification and limitations

After reduction, examine several frames before scientific use: compare original and calibrated backgrounds, inspect saturated stars, check flat-field artifacts, and confirm alignment against common stars. Saturated pixels cannot generally be recovered by subtracting bias/dark frames or dividing by flats.

This repository is an **educational/research reduction workflow, not a fully validated instrument-specific pipeline**. In particular, it preserves a raw master-dark method, maximum-normalized flats, and an optional simple median-based cleaning method. It does not implement dark-time scaling, uncertainty propagation, a validated cosmic-ray mask, astrometric plate solving, photometric calibration, or final image stacking. See [`docs/WORKFLOW_ES.md`](docs/WORKFLOW_ES.md) and [`docs/REVIEW_NOTES.md`](docs/REVIEW_NOTES.md) for details.

Synthetic-data tests can be run with:

```bash
python -m pip install -r requirements-dev.txt
python -m pytest -q
```

These tests do not replace validation with the original observational data.

## References

- [Astropy — CCD Data Reduction Guide: Calibration overview](https://www.astropy.org/ccd-reduction-and-photometry-guide/v/2.0.0/notebooks/01-05-Calibration-overview.html)
- [Astropy — CCD Data Reduction Guide: Calibrating dark images](https://www.astropy.org/ccd-reduction-and-photometry-guide/v/2.0.0/notebooks/03-05-Calibrate-dark-images.html)
- [Astropy — `ccdproc` reduction toolbox](https://ccdproc.readthedocs.io/en/latest/reduction_toolbox.html)
- [Las Cumbres Observatory — Image quality and calibration](https://lco.global/spacebook/telescopes/image-quality-and-calibration/)
- [Astroalign documentation](https://astroalign.quatrope.org/en/latest/)
- Howell, S. B. (2006). *Handbook of CCD Astronomy*, 2nd ed., Cambridge University Press. Fig. 2.6 attributes the blooming comparison to Neely & Janesick (1993).

## Project notes

The code was reorganized from six working Jupyter notebooks to support reproducibility and clearer documentation while keeping the original core calculations as similar as possible. The observational data are distributed separately from the repository. Users should check that they are authorized to share or reuse the example dataset and any third-party figures.

## Final Results: NGC 300

After calibration, alignment, and stacking of the observations acquired through the G, R, and I filters, the processed images can be combined to produce color representations of NGC 300.

The following images present two final visualizations obtained from the same observational dataset using different color-composition and stretching approaches.

### 1. RGB Composite — Lupton et al. (2004)

The first image was generated using the RGB composition method introduced by Lupton et al. (2004), applying an inverse hyperbolic sine (*asinh*) stretch. This approach preserves faint structures in the spiral arms while retaining details in the bright central region.

![NGC 300 RGB composition using Lupton stretching](docs/images/NGC300_RGB_Lupton.png)

*NGC 300 — RGB composite using the Lupton et al. (2004) color-mapping method.*

### 2. Final RGB/LRGB Composite

The second image presents the final color composite of NGC 300 following inter-band alignment and RGB/LRGB stretching, with color adjustments that enhance the contrast between the central bulge and the spiral structure.

![NGC 300 final RGB LRGB composition](docs/images/NGC300_LRGB.png)

*NGC 300 — Final color composite after RGB/LRGB stretching.*

**Note:** These color composites represent additional visualization products generated after calibration, alignment, and stacking. The RGB composition and color adjustments are not part of the automated calibration workflow.
