"""
WISE2MBH-1.0.2 Parallel Pipeline

Usage:
    python pipeline-mp.py INPUT_FITS [--output OUTPUT_FITS] [--mc-size 1000]
    [--chunk-size 400] [--workers N]
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import time

import numpy as np
from astropy.table import Table

from wise2mbh.pipeline import (
    NO_DATA,
    OUTPUT_COLUMNS,
    depure_sample,
    logger,
    process_chunk,
    validate_input,
)


def _process_chunk_wrapper(args):
    """Wrapper for multiprocessing (top-level function)."""
    input_path, start, end, mc_size = args
    input_sample = Table.read(input_path)
    return process_chunk(input_sample, start, end, mc_size)


def run_parallel_pipeline(
    input_path: str,
    output_path: str | None = None,
    mc_size: int = 1000,
    chunk_size: int = 400,
    n_workers: int | None = None,
    save_csv: bool = False,
) -> Table:
    """
    Run the WISE2MBH pipeline in parallel using multiprocessing.

    Parameters
    ----------
    input_path : str
        Path to the input FITS catalogue.
    output_path : str or None, optional
        Output path. If None, derived from *input_path*.
    mc_size : int, optional
        Monte Carlo sample size. Default is 1000.
    chunk_size : int, optional
        Rows per chunk. Default is 400.
    n_workers : int or None, optional
        Number of parallel workers. Defaults to CPU count minus 1.
    save_csv : bool, optional
        Save as CSV instead of FITS.

    Returns
    -------
    result : astropy.table.Table
        Catalogue with all WISE2MBH-derived columns.
    """
    input_sample = Table.read(input_path)
    validate_input(input_sample)
    size_before_depure = len(input_sample)

    input_sample = depure_sample(input_sample)

    if n_workers is None:
        n_workers = max(mp.cpu_count() - 1, 1)

    rows = np.arange(0, len(input_sample) + chunk_size, chunk_size)
    n_chunks = len(rows) - 1

    logger.info(
        "Running in parallel with %d workers, MC size %d, chunk size %d",
        n_workers, mc_size, chunk_size,
    )
    logger.info(
        "Processing %d chunks for %d sources.", n_chunks, len(input_sample)
    )

    tasks = [
        (input_path, rows[i], rows[i + 1], mc_size)
        for i in range(n_chunks)
    ]

    start_time = time.time()

    with mp.Pool(n_workers) as pool:
        results = pool.map(_process_chunk_wrapper, tasks)

    elapsed = np.around((time.time() - start_time) / 60, decimals=2)
    logger.info("Parallel processing finished in %s minutes.", elapsed)

    # Combine chunks and write back to input_sample
    for col in OUTPUT_COLUMNS:
        if col not in input_sample.colnames:
            input_sample[col] = (np.ones(len(input_sample)) * NO_DATA)

    for chunk_result in results:
        input_sample.loc[chunk_result["INTERNAL_ID"]] = chunk_result

    result = input_sample[
        (input_sample["logMBH"] != NO_DATA) & (input_sample["logMBH"] >= 5)
    ]

    rejected = size_before_depure - len(result)
    logger.info("Successfully finished! Total rejected sources: %d", rejected)

    if output_path is None:
        output_path = input_path.rsplit(".", 1)[0] + "-w2m.fits"
    if save_csv:
        output_path = output_path.rsplit(".", 1)[0] + ".csv"

    result.write(output_path, overwrite=True)
    logger.info("Results saved to %s", output_path)

    return result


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
