"""Command-line entry point; execute from repository root.

Examples:
    python scripts/run_pipeline.py --step bias
    python scripts/run_pipeline.py --step flat --filter g
    python scripts/run_pipeline.py --step all
"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from ckoirama_pipeline import (
    load_config, create_master_bias, create_master_dark, create_master_flat,
    calibrate_science, clean_calibrated_images, align_images,
)

def main():
    parser = argparse.ArgumentParser(description="Ckoirama FITS processing")
    parser.add_argument("--config", type=Path, default=Path(__file__).resolve().parents[1] / "config.toml")
    parser.add_argument("--step", choices=["bias", "dark", "flat", "calibrate", "clean", "align", "all"], default="all")
    parser.add_argument("--filter", dest="one_filter", help="single filter for flat/calibrate/clean; else all configured filters")
    parser.add_argument("--include-cleaning", action="store_true", help="run OPTIONAL median-filter cleaning when using --step all")
    args = parser.parse_args()
    cfg = load_config(args.config)
    filters = [args.one_filter.lower()] if args.one_filter else cfg.filters
    if args.one_filter and args.one_filter.lower() not in cfg.filters:
        parser.error(f"--filter must be one of {cfg.filters}")
    if args.one_filter and args.step in {"align", "all"}:
        parser.error("Alignment uses ALL configured filters; omit --filter")
    if args.step in {"bias", "all"}:
        create_master_bias(cfg)
    if args.step in {"dark", "all"}:
        create_master_dark(cfg)
    if args.step in {"flat", "all"}:
        for filt in filters:
            create_master_flat(cfg, filt)
    if args.step in {"calibrate", "all"}:
        for filt in filters:
            calibrate_science(cfg, filt)
    if args.step == "clean" or (args.step == "all" and args.include_cleaning):
        for filt in filters:
            clean_calibrated_images(cfg, filt)
    if args.step in {"align", "all"}:
        if args.one_filter:
            parser.error("Alignment uses ALL configured filters; omit --filter")
        align_images(cfg)
    if args.step == "all" and args.include_cleaning and cfg.align_input_stage != "cleaned":
        print("NOTE: Cleaning output was created, but alignment used 'calibrated' as configured.")

if __name__ == "__main__":
    main()
