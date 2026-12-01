"""
WISE2MBH Pipeline Core

This module contains the core processing logic shared by the serial and
parallel pipeline scripts.
"""
from __future__ import annotations

import logging
from typing import Optional

import numpy as np
from astropy.table import Table

from wise2mbh import (
    array_montecarlo,
    bulge_to_mbh,
    clipping_dist,
    comp_mbh,
    distance_modulus_z,
    get_correction_factor,
    kcorr_table,
    morph_to_bulge_ratio,
    w1w2_treshold_qso,
    w2w3_to_morph,
    w3_to_SFR,
    wise_to_logsm,
)

logger = logging.getLogger(__name__)

NO_DATA = 9876543.0

REQUIRED_COLUMNS = [
    "ONAME", "RA", "DEC", "Z", "T",
    "W1mag", "W2mag", "W3mag",
    "e_W1mag", "e_W2mag", "e_W3mag",
    "qph", "ex",
]

OUTPUT_COLUMNS = [
    "W1-W2_obs", "W2-W3_obs",
    "logSFR", "low_logSFR", "high_logSFR", "SFR_Alert",
    "K_QUALITY",
    "W1-W2_kcor_f", "W2-W3_kcor_f",
    "W1-W2_kcor", "W2-W3_kcor",
    "W1_abs", "W1-W2_clipped",
    "prior_logSM", "prior_logSMres", "logSM",
    "BT", "AGN_FRACTION",
    "T_USED", "T_QUALITY",
    "logMBH", "low_logMBH", "high_logMBH",
    "logMBH_AGN_Cleaned", "low_logMBH_AGN_Cleaned", "high_logMBH_AGN_Cleaned",
    "MBHWISEUPLIM", "QF",
]


def validate_input(table: Table) -> None:
    """
    Check that the input table contains all required columns.

    Raises
    ------
    ValueError
        If any required column is missing.
    """
    missing = [col for col in REQUIRED_COLUMNS if col not in table.colnames]
    if missing:
        raise ValueError(
            f"Input table is missing required columns: {missing}"
        )


def depure_sample(input_sample: Table) -> Table:
    """
    Clean the initial sample by removing sources with invalid redshifts
    or null WISE photometry.

    Parameters
    ----------
    input_sample : astropy.table.Table
        Raw input catalogue.

    Returns
    -------
    cleaned : astropy.table.Table
        Cleaned catalogue with error columns filled and tracking columns added.
    """
    size_before = len(input_sample)
    logger.info("Size before depure: %d", size_before)

    mask_z = input_sample["Z"] > 0

    qph_array = np.array(input_sample["qph"].astype(str))
    not_null_quality = np.array([
        not any(letter in qph[:-1] for letter in ["X", "Z"])
        for qph in qph_array
    ])

    cleaned = input_sample[mask_z & not_null_quality].copy()
    logger.info("Size after depure: %d", len(cleaned))

    cleaned["INTERNAL_ID"] = np.arange(0, len(cleaned))
    if "NED_TYPE" not in cleaned.colnames:
        cleaned["NED_TYPE"] = "Unknown"
    else:
        try:
            cleaned["NED_TYPE"] = cleaned["NED_TYPE"].filled("Unknown")
        except AttributeError:
            pass

    if "T" not in cleaned.colnames:
        cleaned["T"] = NO_DATA
    else:
        try:
            cleaned["T"] = cleaned["T"].filled(NO_DATA)
        except AttributeError:
            pass
        cleaned["T"] = np.where(
            np.isnan(cleaned["T"].astype(float)), NO_DATA, cleaned["T"]
        )

    for err_col in ["e_W1mag", "e_W2mag", "e_W3mag"]:
        try:
            cleaned[err_col] = (
                cleaned[err_col].filled(0).astype(np.float32, copy=False)
            )
            logger.info(
                "%s band had null entries in %s column; filled with zeros.",
                err_col[2:4],
                err_col,
            )
        except AttributeError:
            logger.debug(
                "%s band entries all have values in %s column.",
                err_col[2:4],
                err_col,
            )

    cleaned.add_index("INTERNAL_ID")
    return cleaned


def _classify_sources(allwise: Table, contamination_cond: np.ndarray):
    """
    Split sources into optimal, suboptimal, and not-OK samples.

    Returns
    -------
    optimal_cond, suboptimal_cond, nok_cond : numpy.ndarray
        Boolean masks for each category.
    """
    optimal_cond = (allwise["Z"] < 0.5) & ~contamination_cond
    suboptimal_cond = (
        (allwise["Z"] >= 0.5) & (allwise["Z"] <= 3) & ~contamination_cond
    )
    nok_cond = (allwise["Z"] > 3) | contamination_cond
    return optimal_cond, suboptimal_cond, nok_cond


def _compute_contamination(allwise: Table):
    """
    Compute AGN/QSO contamination conditions.

    Returns
    -------
    object_condition, color_condition_1, color_condition_2, cont_cond :
        numpy.ndarray
        Boolean masks for object-type, two colour criteria, and their union.
    """
    ned_type = np.array(allwise["NED_TYPE"].astype(str))
    object_condition = (ned_type == "RadioS") | (ned_type == "QSO")
    color_condition_1 = (
        (allwise["W1-W2_obs"] > 0.8) & (allwise["W2-W3_obs"] < 2.2)
    )
    color_condition_2 = (
        (allwise["W1-W2_obs"] > w1w2_treshold_qso(allwise["W2-W3_obs"]))
        & (allwise["W2-W3_obs"] >= 2.2)
        & (allwise["W2-W3_obs"] <= 4.4)
    )
    cont_cond = object_condition | color_condition_1 | color_condition_2
    return object_condition, color_condition_1, color_condition_2, cont_cond


def _apply_kcorrections(
    allwise: Table,
    w1w2_obs: np.ndarray,
    w2w3_obs: np.ndarray,
    w1: np.ndarray,
    optimal_cond: np.ndarray,
    suboptimal_cond: np.ndarray,
    nok_cond: np.ndarray,
    mc_size: int,
):
    """
    Compute K-corrections for W1-W2, W2-W3 colours and W1 flux.

    Returns
    -------
    w1w2_kcors, w2w3_kcors, f1complete : numpy.ndarray
        Per-source K-correction factors (1-D).
    """
    n_sources = len(allwise)
    w1w2_kcors = np.zeros(n_sources)
    w2w3_kcors = np.zeros(n_sources)
    f1complete = np.zeros(n_sources)

    e_table = kcorr_table("E")
    l_table = kcorr_table("L")
    s_table = kcorr_table("S")

    factor_w2 = 171.787
    factor_w3 = 31.674
    w2w3_limit = -2.5 * (np.log10(factor_w3 / factor_w2) + 0.1)

    ned_type = np.array(allwise["NED_TYPE"].astype(str))
    is_object = (ned_type == "RadioS") | (ned_type == "QSO")

    for sample_mask, apply_kcorr in [
        (optimal_cond | suboptimal_cond, True),
        (nok_cond, False),
    ]:
        if not np.any(sample_mask):
            continue

        if not apply_kcorr:
            w1w2_kcors[sample_mask] = 0
            w2w3_kcors[sample_mask] = 0
            f1complete[sample_mask] = 1
            continue

        sample = allwise[sample_mask]
        sample_is_object = is_object[sample_mask]

        e_idx = np.where((sample["T"] <= -3) & ~sample_is_object)[0]
        l_idx = np.where(
            (sample["T"] > -3) & (sample["T"] <= 0) & ~sample_is_object
        )[0]
        s_idx = np.where(
            (sample["T"] > 0) & (sample["T"] != NO_DATA) & ~sample_is_object
        )[0]
        no_type_idx = np.where(
            (sample["T"] == NO_DATA) & ~sample_is_object
        )[0]

        w2w3_no_type = sample[no_type_idx]["W2-W3_obs"]
        z_no_type = sample[no_type_idx]["Z"]

        # f1 (W1 flux) K-corrections
        for idx, table in [
            (e_idx, e_table),
            (l_idx, l_table),
            (s_idx, s_table),
        ]:
            if len(idx) > 0:
                f1complete[np.where(sample_mask)[0][idx]] = (
                    get_correction_factor(table, sample[idx]["Z"], "f1")
                )

        # W1-W2 K-corrections
        for idx, table in [
            (e_idx, e_table),
            (l_idx, l_table),
            (s_idx, s_table),
        ]:
            if len(idx) > 0:
                w1w2_kcors[np.where(sample_mask)[0][idx]] = (
                    get_correction_factor(table, sample[idx]["Z"], "W1-W2")
                )

        # W2-W3 K-corrections
        for idx, table in [
            (e_idx, e_table),
            (l_idx, l_table),
            (s_idx, s_table),
        ]:
            if len(idx) > 0:
                w2w3_kcors[np.where(sample_mask)[0][idx]] = (
                    get_correction_factor(table, sample[idx]["Z"], "W2-W3")
                )

        # Sources without T-type: choose table by W2-W3 colour
        if len(no_type_idx) > 0:
            global_idx = np.where(sample_mask)[0][no_type_idx]
            for col_name, tbl_e, tbl_s, default_val in [
                ("W1-W2", e_table, s_table, 0),
                ("W2-W3", e_table, s_table, 0),
                ("f1", e_table, s_table, 1),
            ]:
                kcors = []
                for color_x, z_i in zip(w2w3_no_type, z_no_type):
                    if color_x <= w2w3_limit:
                        kcors.append(
                            get_correction_factor(tbl_e, z_i, col_name)
                        )
                    else:
                        kcors.append(
                            get_correction_factor(tbl_s, z_i, col_name)
                        )
                if col_name == "W1-W2":
                    w1w2_kcors[global_idx] = kcors
                elif col_name == "W2-W3":
                    w2w3_kcors[global_idx] = kcors
                else:
                    f1complete[global_idx] = kcors

    return w1w2_kcors, w2w3_kcors, f1complete


def process_chunk(
    input_sample: Table,
    start: int,
    end: int,
    mc_size: int = 1000,
) -> Table:
    """
    Process a chunk of the input catalogue through the WISE2MBH algorithm.

    Parameters
    ----------
    input_sample : astropy.table.Table
        Full depured catalogue (with INTERNAL_ID index).
    start, end : int
        Row range to process (positional, not index-based).
    mc_size : int, optional
        Number of Monte Carlo samples. Default is 1000.

    Returns
    -------
    final_allwise : astropy.table.Table
        Processed chunk with all derived columns.
    """
    allwise = input_sample[start:end].copy()

    allwise["W1-W2_obs"] = allwise["W1mag"] - allwise["W2mag"]
    allwise["W2-W3_obs"] = allwise["W2mag"] - allwise["W3mag"]

    w1 = array_montecarlo(allwise["W1mag"], allwise["e_W1mag"], n=mc_size)
    w2 = array_montecarlo(allwise["W2mag"], allwise["e_W2mag"], n=mc_size)
    w3 = array_montecarlo(allwise["W3mag"], allwise["e_W3mag"], n=mc_size)
    z = np.array(allwise["Z"])

    w1w2_obs = w1.astype(float) - w2.astype(float)
    w2w3_obs = w2.astype(float) - w3.astype(float)

    # Reject sources with extreme W2-W3
    first_reject_zone = allwise["W2-W3_obs"] <= 4.4

    w1 = w1[first_reject_zone]
    w2 = w2[first_reject_zone]
    w3 = w3[first_reject_zone]
    z = z[first_reject_zone]
    w1w2_obs = w1w2_obs[first_reject_zone]
    w2w3_obs = w2w3_obs[first_reject_zone]
    allwise = allwise[first_reject_zone]

    # --- Classification ---
    (
        object_condition,
        color_condition_1,
        color_condition_2,
        cont_cond,
    ) = _compute_contamination(allwise)

    optimal_cond, suboptimal_cond, nok_cond = _classify_sources(
        allwise, cont_cond
    )

    # --- SFR ---
    sfr = w3_to_SFR(w3, w2w3_obs, z[:, None], mc=True, n=mc_size)

    ids_cont = np.where(cont_cond)[0]
    if len(ids_cont) > 0:
        sfr_cont = w3_to_SFR(
            w3[ids_cont],
            w2w3_obs[ids_cont],
            z[ids_cont, None],
            ulirgs=True,
            mc=True,
            n=mc_size,
        )
        sfr[ids_cont] = sfr_cont

    allwise["logSFR"] = np.median(sfr, axis=1)
    allwise["low_logSFR"], allwise["high_logSFR"] = np.percentile(
        sfr, [16, 84], axis=1
    )
    allwise["SFR_Alert"] = 1 * cont_cond
    allwise["SFR_Alert"] = np.where(allwise["Z"] > 0.5, 2, allwise["SFR_Alert"])

    # --- K-corrections ---
    allwise["K_QUALITY"] = 0
    allwise["K_QUALITY"] = np.where(suboptimal_cond, 1, allwise["K_QUALITY"])
    allwise["K_QUALITY"] = np.where(nok_cond, 2, allwise["K_QUALITY"])

    w1w2_kcors, w2w3_kcors, f1complete = _apply_kcorrections(
        allwise, w1w2_obs, w2w3_obs, w1,
        optimal_cond, suboptimal_cond, nok_cond, mc_size,
    )

    w1w2_kcorrected = w1w2_obs - w1w2_kcors[:, None]
    w2w3_kcorrected = w2w3_obs - w2w3_kcors[:, None]

    # W1 absolute magnitude
    w1_flux = 309.540 * (10 ** (-w1 / 2.5))
    w1_flux_k_corrected = w1_flux * f1complete[:, None]
    w1_ab_mag = -2.5 * np.log10(w1_flux_k_corrected) + 8.926
    w1_vega_mag_k_corrected = w1_ab_mag - 2.699
    w1abs = w1_vega_mag_k_corrected - distance_modulus_z(z)[:, None]

    allwise["W1-W2_kcor_f"] = w1w2_kcors
    allwise["W2-W3_kcor_f"] = w2w3_kcors
    allwise["W1-W2_kcor"] = np.median(w1w2_kcorrected, axis=1)
    allwise["W2-W3_kcor"] = np.median(w2w3_kcorrected, axis=1)

    # --- Stellar mass ---
    factor_w2 = 171.787
    factor_w3 = 31.674
    w2w3_limit = -2.5 * (np.log10(factor_w3 / factor_w2) + 0.1)

    w1w2_sat_top = clipping_dist(w1w2_kcorrected, 0.6)
    w1w2_sat_complete = clipping_dist(w1w2_sat_top, -0.2, greater_than=False)

    allwise["W1_abs"] = np.median(w1abs, axis=1)
    allwise["W1-W2_clipped"] = np.median(w1w2_sat_complete, axis=1)

    log_sm = wise_to_logsm(w1abs, w1w2_sat_complete)
    allwise["prior_logSM"] = np.median(log_sm, axis=1)

    log_sm_res = wise_to_logsm(w1abs, w1w2_sat_complete, resolved=True)
    allwise["prior_logSMres"] = np.median(log_sm_res, axis=1)

    ex_str = np.array(allwise["ex"].astype(str))
    ex_is_resolved = (ex_str == "5") | (ex_str == "4")
    blue_w2w3 = allwise["W2-W3_kcor"] < w2w3_limit
    resolved_mask = ex_is_resolved & blue_w2w3
    log_sm[resolved_mask] = log_sm_res[resolved_mask]

    allwise["logSM"] = np.median(log_sm, axis=1)

    # Mask by stellar mass limits
    log_sm_mask = (allwise["logSM"] >= 6.5) & (allwise["logSM"] <= 13)
    log_sm = log_sm[log_sm_mask]
    w2w3_kcorrected = w2w3_kcorrected[log_sm_mask]
    allwise = allwise[log_sm_mask]

    # Re-classify after stellar mass mask
    (
        object_condition,
        color_condition_1,
        color_condition_2,
        cont_cond,
    ) = _compute_contamination(allwise)
    allwise_estim_cond = ~cont_cond
    allwise_uplim_cond = cont_cond

    # --- AGN compensation ---
    w1w2_for_agn = np.array(allwise["W1-W2_obs"], dtype=float)
    w1w2_for_agn = np.clip(w1w2_for_agn, 0.5, 1.2)

    agn_frac_dirty = 0.12 - 0.26 * np.log10(w1w2_for_agn)
    agn_frac_ready = np.where(allwise_estim_cond, 1, agn_frac_dirty)
    allwise["AGN_FRACTION"] = agn_frac_ready

    # --- T-type estimation ---
    cond_change_t = allwise_estim_cond & (
        (allwise["T"] == NO_DATA)
        | (allwise["T"] > 8)
        | (allwise["T"] < -5)
    )
    w2w3_to_use = w2w3_kcorrected[np.where(cond_change_t)[0]]
    new_t_value = w2w3_to_morph(w2w3_to_use)

    t_value_dist = array_montecarlo(
        allwise["T"], np.zeros(len(allwise["T"])), n=mc_size
    )
    t_value_dist[cond_change_t] = new_t_value

    allwise["T_USED"] = -99
    allwise["T_USED"] = np.where(
        allwise_estim_cond, np.median(t_value_dist, axis=1), allwise["T_USED"]
    )
    allwise["T_QUALITY"] = 0
    allwise["T_QUALITY"] = np.where(cond_change_t, 1, allwise["T_QUALITY"])
    allwise["T_QUALITY"] = np.where(allwise_uplim_cond, 2, allwise["T_QUALITY"])

    # --- Bulge mass and MBH ---
    allwise["BT"] = NO_DATA
    allwise["BT"] = np.where(allwise_uplim_cond, 1, allwise["BT"])

    bulge_frac = morph_to_bulge_ratio(t_value_dist)
    allwise["BT"] = np.where(
        allwise_estim_cond, np.median(bulge_frac, axis=1), allwise["BT"]
    )

    bf_all = array_montecarlo(
        np.ones(len(allwise)), np.zeros(len(allwise)), n=mc_size
    )
    bf_all[allwise_estim_cond] = bulge_frac[allwise_estim_cond]

    log_bm = np.log10(bf_all) + log_sm
    log_sm_agn_cleaned = np.log10(allwise["AGN_FRACTION"])[:, None] + log_bm

    log_mbh = bulge_to_mbh(log_bm, mc=True, n=mc_size)
    log_mbh_cleaned = bulge_to_mbh(log_sm_agn_cleaned, mc=True, n=mc_size)

    comp = comp_mbh(log_mbh)
    comp_cleaned = comp_mbh(log_mbh_cleaned)
    comp_cleaned = np.ma.filled(comp_cleaned, np.nan)

    allwise["logMBH"] = np.median(comp, axis=1)
    allwise["low_logMBH"], allwise["high_logMBH"] = np.percentile(
        comp, [16, 84], axis=1
    )
    allwise["logMBH_AGN_Cleaned"] = np.nanmedian(comp_cleaned, axis=1)
    allwise["low_logMBH_AGN_Cleaned"], allwise["high_logMBH_AGN_Cleaned"] = (
        np.nanpercentile(comp_cleaned, [16, 84], axis=1)
    )

    # --- Quality flags ---
    allwise["MBHWISEUPLIM"] = np.where(allwise_uplim_cond, 1, 0)

    phot_info = np.array(allwise["qph"].astype(str))
    phot_info = np.array([s[:-1] if len(s) > 1 else s for s in phot_info])
    ex_info = np.array(allwise["ex"].astype(str))
    mbh_info = np.array(allwise["MBHWISEUPLIM"].astype(str))
    k_quality = np.array(allwise["K_QUALITY"].astype(str))
    t_quality = np.array(allwise["T_QUALITY"].astype(str))

    allwise["QF"] = [
        f"{p}{e}{m}{k}{t}"
        for p, e, m, k, t in zip(phot_info, ex_info, mbh_info, k_quality, t_quality)
    ]

    # --- Final outlier removal ---
    mbh_non_outliers = allwise["logMBH"] >= 5
    non_reject_sources = allwise["W2-W3_kcor"] <= 4.4
    return allwise[mbh_non_outliers & non_reject_sources]


def run_parallel_pipeline(
    input_path: str,
    output_path: Optional[str] = None,
    mc_size: int = 1000,
    chunk_size: int = 400,
    n_workers: Optional[int] = None,
    save_csv: bool = False,
    log_level: str = "INFO",
) -> Table:
    """
    Run the full WISE2MBH pipeline in parallel using multiprocessing.

    Parameters
    ----------
    input_path : str
        Path to the input FITS catalogue.
    output_path : str or None, optional
        Path for the output FITS file. If None, derived from *input_path*.
    mc_size : int, optional
        Number of Monte Carlo samples. Default is 1000.
    chunk_size : int, optional
        Number of rows to process per chunk. Default is 400.
    n_workers : int or None, optional
        Number of parallel workers. Defaults to CPU count minus 1.
    save_csv : bool, optional
        If True, save as CSV instead of FITS.
    log_level : str, optional
        Logging level. Default is 'INFO'.

    Returns
    -------
    result : astropy.table.Table
        Catalogue with all WISE2MBH-derived columns.
    """
    import multiprocessing as mp
    import time

    logging.basicConfig(
        level=getattr(logging, log_level.upper(), logging.INFO),
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%H:%M:%S",
    )

    if n_workers is None:
        n_workers = max(mp.cpu_count() - 1, 1)

    input_sample = Table.read(input_path)
    validate_input(input_sample)
    size_before_depure = len(input_sample)
    input_sample = depure_sample(input_sample)

    rows = np.arange(0, len(input_sample) + chunk_size, chunk_size)
    n_chunks = len(rows) - 1

    logger.info(
        "Running in parallel with %d workers, MC size %d, chunk size %d",
        n_workers, mc_size, chunk_size,
    )
    logger.info(
        "Processing %d chunks for %d sources.", n_chunks, len(input_sample),
    )

    tasks = [
        (input_sample[rows[i]:rows[i + 1]], mc_size)
        for i in range(n_chunks)
    ]

    start_time = time.time()

    with mp.Pool(n_workers) as pool:
        results = pool.map(_process_chunk_wrapper, tasks)

    elapsed = np.around((time.time() - start_time) / 60, decimals=2)
    logger.info("Parallel processing finished in %s minutes.", elapsed)

    initialized = False
    for chunk_result in results:
        if len(chunk_result) == 0:
            continue
        if not initialized:
            for col in OUTPUT_COLUMNS:
                if col not in input_sample.colnames:
                    input_sample[col] = (
                        np.ones(len(input_sample)) * NO_DATA
                    ).astype(chunk_result[col].dtype)
            initialized = True
        input_sample.loc[chunk_result["INTERNAL_ID"]] = chunk_result

    if not initialized:
        for col in OUTPUT_COLUMNS:
            if col not in input_sample.colnames:
                input_sample[col] = np.ones(len(input_sample)) * NO_DATA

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


def _process_chunk_wrapper(args):
    """Wrapper for multiprocessing pool (must be top-level for pickling)."""
    chunk_table, mc_size = args
    return process_chunk(chunk_table, 0, len(chunk_table), mc_size)


def run_pipeline(
    input_path: str,
    output_path: Optional[str] = None,
    mc_size: int = 1000,
    chunk_size: int = 400,
    save_csv: bool = False,
    log_level: str = "INFO",
) -> Table:
    """
    Run the full WISE2MBH pipeline on an input catalogue.

    Parameters
    ----------
    input_path : str
        Path to the input FITS catalogue.
    output_path : str or None, optional
        Path for the output FITS file. If None, derived from *input_path*.
    mc_size : int, optional
        Number of Monte Carlo samples. Default is 1000.
    chunk_size : int, optional
        Number of rows to process per chunk. Default is 400.
    save_csv : bool, optional
        If True, save as CSV instead of FITS.
    log_level : str, optional
        Logging level. Default is 'INFO'.

    Returns
    -------
    result : astropy.table.Table
        Catalogue with all WISE2MBH-derived columns.
    """
    logging.basicConfig(
        level=getattr(logging, log_level.upper(), logging.INFO),
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%H:%M:%S",
    )

    logger.info("Running with MC size %d, chunk size %d", mc_size, chunk_size)

    input_sample = Table.read(input_path)
    validate_input(input_sample)
    size_before_depure = len(input_sample)

    input_sample = depure_sample(input_sample)

    rows = np.arange(0, len(input_sample) + chunk_size, chunk_size)
    n_chunks = len(rows) - 1

    logger.info(
        "Running WISE2MBH for catalog in %s (%d chunks):", input_path, n_chunks
    )

    initialized = False
    for i in range(n_chunks):
        chunk_start = rows[i]
        chunk_end = rows[i + 1]
        pct = np.around(
            ((chunk_start + chunk_end) / 2) / rows[-1] * 100, decimals=2
        )
        logger.info(
            "Chunk %d/%d: rows %d–%d (%s%%)",
            i + 1, n_chunks, chunk_start, chunk_end, pct,
        )

        final_chunk = process_chunk(input_sample, chunk_start, chunk_end, mc_size)
        if len(final_chunk) == 0:
            continue

        if not initialized:
            for col in OUTPUT_COLUMNS:
                if col not in input_sample.colnames:
                    input_sample[col] = (
                        np.ones(len(input_sample)) * NO_DATA
                    ).astype(final_chunk[col].dtype)
            initialized = True

        input_sample.loc[final_chunk["INTERNAL_ID"]] = final_chunk

    if not initialized:
        for col in OUTPUT_COLUMNS:
            if col not in input_sample.colnames:
                input_sample[col] = np.ones(len(input_sample)) * NO_DATA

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
    """CLI entry point for the WISE2MBH pipeline."""
    import argparse

    parser = argparse.ArgumentParser(
        description="Run the WISE2MBH pipeline on an AllWISE catalogue."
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
        "--csv", action="store_true",
        help="Save as CSV instead of FITS.",
    )
    parser.add_argument(
        "--workers", type=int, default=1,
        help="Number of parallel workers (default: 1 = serial).",
    )
    args = parser.parse_args()

    if args.workers > 1:
        run_parallel_pipeline(
            input_path=args.input,
            output_path=args.output,
            mc_size=args.mc_size,
            chunk_size=args.chunk_size,
            n_workers=args.workers,
            save_csv=args.csv,
        )
    else:
        run_pipeline(
            input_path=args.input,
            output_path=args.output,
            mc_size=args.mc_size,
            chunk_size=args.chunk_size,
            save_csv=args.csv,
        )
