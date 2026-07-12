"""
WISE2MBH Parallel Pipeline (thin wrapper)

Usage:
    python scripts/pipeline-mp.py INPUT_FITS [-o OUTPUT_FITS] [--workers N]
"""
from __future__ import annotations

import argparse

from wise2mbh.pipeline import run_parallel_pipeline


def main():
    parser = argparse.ArgumentParser(
        description="Run the WISE2MBH pipeline in parallel on an AllWISE catalogue."
    )
    parser.add_argument("input", help="Path to the input FITS catalogue.")
    parser.add_argument(
        "-o", "--output", default=None,
        help="Output path (default: <input>-w2m.fits).",
    )
    parser.add_argument(
        "--mc-size", type=int, default=1000,
        help="Number of Monte Carlo samples (default: 1000).",
    )
    parser.add_argument(
        "--chunk-size", type=int, default=400,
        help="Rows per processing chunk (default: 400).",
    )
    parser.add_argument(
        "--workers", type=int, default=None,
        help="Number of parallel workers (default: CPU count - 1).",
    )
    parser.add_argument(
        "--csv", action="store_true",
        help="Save as CSV instead of FITS.",
    )
    args = parser.parse_args()

    run_parallel_pipeline(
        input_path=args.input,
        output_path=args.output,
        mc_size=args.mc_size,
        chunk_size=args.chunk_size,
        n_workers=args.workers,
        save_csv=args.csv,
    )


if __name__ == "__main__":
    main()
