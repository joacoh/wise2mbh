from __future__ import annotations

from typing import Union

import numpy as np
from astropy.cosmology import Planck18 as cosmo
from numpy.random import default_rng
from scipy.special import logit

from wise2mbh.kcorrections import ekcorr, lkcorr, skcorr

rng = default_rng()


def kcorr_table(morphtype: str = "E") -> object:
    """
    K-correction look-up table from Jarrett+2023.

    Parameters
    ----------
    morphtype : str, optional
        Morphological type of the table to use. Only 'E', 'L' and 'S' are
        supported. Default is 'E'.

    Returns
    -------
    table : pandas.DataFrame
        Lookup table for K-corrections.
    """
    if morphtype == "S":
        return skcorr
    elif morphtype == "L":
        return lkcorr
    return ekcorr


def param_montecarlo(
    nominal: float = 0, std: float = 1, n: int = 1000
) -> np.ndarray:
    """
    Parameter Monte Carlo for error propagation / application of scatter.

    Parameters
    ----------
    nominal : float, optional
        Central value of parameter. If applying scatter, set to 0.
    std : float, optional
        Standard deviation of the parameter. If applying scatter, the scatter
        itself.
    n : int, optional
        Size of the random distribution.

    Returns
    -------
    param : numpy.ndarray
        Normal random distribution of size *n* with mean *nominal* and
        standard deviation *std*.
    """
    return nominal + std * rng.standard_normal(n)


def clipping_dist(
    array: np.ndarray,
    tresh: float,
    val: float = 0.01,
    greater_than: bool = True,
) -> np.ndarray:
    """
    Clip W1-W2 color distributions to a threshold value.

    Shifts each source's distribution by a fixed step until its mean reaches
    the target threshold.

    Parameters
    ----------
    array : numpy.ndarray
        M x N array of W1-W2 color distributions (M sources, N MC samples).
    tresh : float
        Limit value to clip to.
    val : float, optional
        Step size used for each shift iteration. Default is 0.01.
    greater_than : bool, optional
        If True, clips from above (shifts down when mean > tresh).
        If False, clips from below (shifts up when mean < tresh).

    Returns
    -------
    new_array : numpy.ndarray
        Clipped color distributions.
    """
    new_array = np.copy(array)
    means = np.mean(new_array, axis=1)

    if greater_than:
        excess = np.maximum(means - tresh, 0)
    else:
        excess = np.maximum(tresh - means, 0)

    n_steps = np.ceil(excess / val).astype(int)
    shift = n_steps * val

    if greater_than:
        shift = -shift

    new_array += shift[:, np.newaxis]
    return new_array


def array_montecarlo(
    nominal: np.ndarray, std: np.ndarray, n: int = 1000
) -> np.ndarray:
    """
    Array of Monte Carlo distributions for M quantities.

    Parameters
    ----------
    nominal : numpy.ndarray
        Array of mean values (length M).
    std : numpy.ndarray
        Array of standard deviations (length M).
    n : int, optional
        Size of the Monte Carlo distribution per source.

    Returns
    -------
    array_mc : numpy.ndarray
        M x N array where each row is a normal distribution centred on the
        corresponding *nominal* value with the corresponding *std*.
    """
    nominal = np.asarray(nominal, dtype=np.float64)
    std = np.asarray(std, dtype=np.float64)
    return nominal[:, np.newaxis] + std[:, np.newaxis] * rng.standard_normal(
        (len(nominal), n)
    )


def distance_modulus_z(z: np.ndarray) -> np.ndarray:
    """
    Distance modulus for a given redshift using Planck18 cosmology.

    Parameters
    ----------
    z : numpy.ndarray
        Array of redshifts.

    Returns
    -------
    mu : numpy.ndarray
        Distance modulus values.
    """
    if z.size == 0:
        return np.array([])
    lum_dist = cosmo.luminosity_distance(z).value
    return 5 * np.log10(lum_dist * 1e6) - 5


def lumdist_z(z: np.ndarray) -> np.ndarray:
    """
    Luminosity distance for a given redshift using Planck18 cosmology.

    Parameters
    ----------
    z : numpy.ndarray
        Array of redshifts.

    Returns
    -------
    lum_dist : numpy.ndarray
        Luminosity distances in Mpc.
    """
    if z.size == 0:
        return np.array([])
    return cosmo.luminosity_distance(z).value


def distance_modulus_dist(dist: np.ndarray) -> np.ndarray:
    """
    Distance modulus for a given distance.

    Parameters
    ----------
    dist : numpy.ndarray
        Distances in Mpc.

    Returns
    -------
    mu : numpy.ndarray
        Distance modulus values.
    """
    if dist.size == 0:
        return np.array([])
    return 5 * np.log10(dist * 1e6) - 5


def w2w3_to_morph(
    color: np.ndarray, mc: bool = False, n: int = 1000
) -> np.ndarray:
    """
    Convert WISE W2-W3 color to Hubble T-type morphological classification.

    Uses a logit S-curve calibrated by Jarrett+2023.

    Parameters
    ----------
    color : numpy.ndarray
        W2-W3 colour values.
    mc : bool, optional
        Whether to apply Monte Carlo scatter to the fit parameters.
    n : int, optional
        Size of MC distribution (only used when *mc* is True).

    Returns
    -------
    t_value : numpy.ndarray
        Hubble T-type values, clamped to [-5, 8].
    """
    if isinstance(color, list):
        color = np.array(color)

    params = [0.745953333333333, 2.7095333333333333, 1.20656567, 1.36157769]
    color_desp_norm = (color - params[0]) / params[1]

    if mc:
        slope = param_montecarlo(1.20656567, 0.01, n=n)[np.newaxis, :]
        intercept = param_montecarlo(1.36157769, 0.02, n=n)[np.newaxis, :]
        cn = (color_desp_norm[:, np.newaxis]
              if color_desp_norm.ndim == 1 else color_desp_norm)
        t_value = slope * logit(cn) + intercept
        color_norm_2d = cn
    else:
        t_value = params[2] * logit(color_desp_norm) + params[3]
        color_norm_2d = color_desp_norm

    t_value = np.where((t_value < -5) | (color_norm_2d <= 0), -5, t_value)
    t_value = np.where((t_value > 8) | (color_norm_2d >= 1), 8, t_value)

    return t_value


def wise_to_logsm(
    w1abs: np.ndarray, w1w2: np.ndarray, resolved: bool = False
) -> np.ndarray:
    """
    Estimate log stellar mass from WISE W1 absolute magnitude and W1-W2 colour.

    Uses the Cluver+2014 / Willmer+2018 mass-to-light relation.

    Parameters
    ----------
    w1abs : numpy.ndarray
        W1 absolute magnitudes.
    w1w2 : numpy.ndarray
        W1-W2 colours.
    resolved : bool, optional
        If True, uses slopes/intercept for resolved sources (e.g. WXSC).

    Returns
    -------
    log_sm : numpy.ndarray
        Log of the stellar mass in solar masses.
    """
    w1_abs_sun = 3.26  # Willmer (2018)

    if resolved:
        log_sm_lw1 = -2.54 * w1w2 - 0.17
    else:
        log_sm_lw1 = -1.96 * w1w2 - 0.03

    log_lw1 = -0.4 * (w1abs - w1_abs_sun)  # Cluver+2014
    return log_sm_lw1 + log_lw1


def morph_to_bulge_ratio(t_value: np.ndarray) -> np.ndarray:
    """
    Convert morphological T-type to Bulge-to-Total (B/T) ratio.

    Parameters
    ----------
    t_value : numpy.ndarray
        Hubble T-type values.

    Returns
    -------
    b_ratio : numpy.ndarray
        Bulge-to-Total ratios, clipped to a maximum of 1.
    """
    values = [0.35777546, 7.72843881, 0.09658478, 0.05159308]
    b_ratio = values[3] + values[0] * (values[1] ** (-values[2] * t_value))
    b_ratio[b_ratio > 1] = 1
    return b_ratio


def bulge_to_mbh(
    bulgemass: np.ndarray, mc: bool = False, n: int = 1000
) -> np.ndarray:
    """
    Estimate SMBH mass from bulge mass via the Schutte+2019 relation.

    Parameters
    ----------
    bulgemass : numpy.ndarray
        Log bulge masses (in solar masses).
    mc : bool, optional
        Whether to use Monte Carlo error propagation on the relation
        parameters and intrinsic scatter.
    n : int, optional
        Size of MC distribution (only used when *mc* is True).

    Returns
    -------
    mbh : numpy.ndarray
        Log black hole masses (in solar masses).
    """
    if mc:
        param1 = param_montecarlo(1.24, 0.08, n=n)[np.newaxis, :]
        param2 = param_montecarlo(8.8, 0.09, n=n)[np.newaxis, :]
        sct = param_montecarlo(0, 0.68, n=n)[np.newaxis, :]
        bm = bulgemass[:, np.newaxis] if bulgemass.ndim == 1 else bulgemass
        return param1 * (bm - 11) + param2 + sct
    return 1.24 * (bulgemass - 11) + 8.8


def comp_mbh(mbh: np.ndarray) -> np.ndarray:
    """
    Apply empirical compensation factor to correct MBH systematic bias.

    Parameters
    ----------
    mbh : numpy.ndarray
        Log MBH values before compensation.

    Returns
    -------
    new_mbh : numpy.ndarray
        Compensated log MBH values.
    """
    params = [-0.10378699, 0.98153064]
    comp_par = params[0] * mbh + params[1]
    return mbh + comp_par


def get_correction_factor(
    lookup_table: object,
    redshift: Union[float, int, np.floating, np.ndarray],
    correction_factor: str = "W2-W3",
) -> Union[float, list]:
    """
    Interpolate K-correction factor from a lookup table.

    Parameters
    ----------
    lookup_table : pandas.DataFrame
        K-correction table with columns including 'z' and *correction_factor*.
    redshift : float, int or numpy.ndarray
        Redshift(s) at which to evaluate the correction.
    correction_factor : str, optional
        Column name in the lookup table to interpolate. Default is 'W2-W3'.

    Returns
    -------
    result : float or list
        Interpolated K-correction factor(s).
    """
    if isinstance(redshift, (float, int, np.floating, np.float32)):
        z_val = float(redshift)
        if z_val < lookup_table["z"].min() or z_val > lookup_table["z"].max():
            nearest = lookup_table.iloc[
                np.abs(lookup_table["z"] - z_val).argsort()[:2]
            ]
            return np.interp(z_val, nearest["z"], nearest[correction_factor])
        return np.interp(z_val, lookup_table["z"], lookup_table[correction_factor])

    result = []
    for z_i in redshift:
        z_val = float(z_i)
        if z_val < lookup_table["z"].min() or z_val > lookup_table["z"].max():
            nearest = lookup_table.iloc[
                np.abs(lookup_table["z"] - z_val).argsort()[:2]
            ]
            a = np.interp(z_val, nearest["z"], nearest[correction_factor])
        else:
            a = np.interp(z_val, lookup_table["z"], lookup_table[correction_factor])
        result.append(a)
    return result


def w1w2_treshold_qso(w2w3: np.ndarray) -> np.ndarray:
    """
    W1-W2 colour threshold in the boxy AGN region.

    Parameters
    ----------
    w2w3 : numpy.ndarray
        Observed W2-W3 colours.

    Returns
    -------
    w1w2_tresh : numpy.ndarray
        W1-W2 threshold values.
    """
    return 0.05 * w2w3 + 0.38


def w3_to_SFR(
    w3: np.ndarray,
    w2w3: np.ndarray,
    z: np.ndarray,
    ulirgs: bool = False,
    mc: bool = False,
    n: int = 1000,
) -> np.ndarray:
    """
    Estimate log SFR from W3 magnitude using the Cluver+2017 relation.

    Applies a W2-W3 colour correction from Wright+2010.  When *ulirgs* is
    True, the Cluver+2017 ULIRG/AGN scaling is used for sources with
    log(nu*L_nu) >= 10.

    Parameters
    ----------
    w3 : numpy.ndarray
        W3 magnitudes.
    w2w3 : numpy.ndarray
        Observed W2-W3 colours.
    z : numpy.ndarray
        Redshifts (scalar per source, broadcastable against MC axis).
    ulirgs : bool, optional
        Use ULIRG/AGN SFR calibration.
    mc : bool, optional
        Use Monte Carlo error propagation.
    n : int, optional
        Size of MC distribution.

    Returns
    -------
    wise_sfr : numpy.ndarray
        Log SFR in M_sun/yr. Shape is (M, n) when *mc* is True, (M,) otherwise.
    """
    # Zero-magnitude flux density for W3 (Jy)
    f_v0 = 29.045
    # Solar luminosity in erg/s (Jarrett+2013)
    sun_ergs = np.log10(3.839e33)

    flux_dens = f_v0 * (10 ** (-w3 / 2.5))

    # W2-W3 colour correction (Wright+2010)
    consts = [0.02172314, 2.09222101, 0.91801391]
    fc = consts[0] * ((w2w3 - consts[1]) ** 2) + consts[2]
    flux_dens_corr = flux_dens / fc

    # W3 frequency in Hz (12 um)
    hz_W3 = 3e8 / 1.2e-5

    dist_in_mpc = cosmo.luminosity_distance(z).value
    dist_in_m = dist_in_mpc * 3.085e22

    flux_watts = flux_dens_corr * 10e-26
    lum_nu = 4 * np.pi * flux_watts * (dist_in_m ** 2)
    nu_lum_nu = hz_W3 * lum_nu

    nu_lum_nu_ergs = nu_lum_nu * 1e6
    log_nu_lum = np.log10(nu_lum_nu_ergs)
    log_nu_lum_lsun = log_nu_lum - sun_ergs

    if ulirgs:
        # Cluver+2017 ULIRG/AGN relation
        wise_sfr = 1.43 * log_nu_lum_lsun - 13.17
    else:
        # Cluver+2017 standard relation
        wise_sfr = 0.889 * log_nu_lum_lsun - 7.76

    if mc:
        lum = (log_nu_lum_lsun[:, np.newaxis]
               if log_nu_lum_lsun.ndim == 1
               else log_nu_lum_lsun)
        if ulirgs:
            param1 = param_montecarlo(1.43, 0.161, n=n)[np.newaxis, :]
            param2 = param_montecarlo(-13.17, 1.66, n=n)[np.newaxis, :]
            scatter = param_montecarlo(0, 0.22, n=n)[np.newaxis, :]
            wise_sfr = (
                param1 * lum + param2 + scatter
            )
        else:
            param1 = param_montecarlo(0.889, 0.018, n=n)[np.newaxis, :]
            param2 = param_montecarlo(-7.76, 0.15, n=n)[np.newaxis, :]
            scatter = param_montecarlo(0, 0.15, n=n)[np.newaxis, :]
            wise_sfr = (
                param1 * lum + param2 + scatter
            )

    return wise_sfr


def agn_fraction(w1w2: np.ndarray) -> np.ndarray:
    """
    Estimate the AGN contamination fraction for stellar mass correction.

    From Hernandez-Yevenes+2025.

    Parameters
    ----------
    w1w2 : numpy.ndarray
        Observed W1-W2 colours.

    Returns
    -------
    agn_frac : numpy.ndarray
        Fraction of total stellar mass to retain after AGN correction.
    """
    return 0.12 - 0.26 * np.log10(w1w2)


# ---------------------------------------------------------------------------
# WXSC helper functions (used in tutorials only)
# ---------------------------------------------------------------------------


def drop_irregulars(strings: np.ndarray) -> np.ndarray:
    """
    Filter out irregular galaxy morphologies from naming strings.

    Parameters
    ----------
    strings : numpy.ndarray
        Array of morphology name strings.

    Returns
    -------
    boolean_array : numpy.ndarray
        Boolean mask: True for non-irregular entries.
    """

    def _criteria(string: str) -> bool:
        for i in range(len(string) - 1):
            if (string[i].isupper() and string[i + 1] == "m") or string[0] == "I":
                return False
        return True

    return np.array([_criteria(s) for s in strings])


def keep_first_and_non_capitals(strings: np.ndarray) -> np.ndarray:
    """
    Normalize morphological notation strings by keeping the first letter and
    all subsequent lowercase / non-alpha characters.

    Parameters
    ----------
    strings : numpy.ndarray
        Array of morphology name strings.

    Returns
    -------
    numpy.ndarray
        Cleaned morphology strings.
    """

    def _criteria(string: str) -> str:
        result = string[0]
        for char in string[1:]:
            if char.islower() or not char.isalpha():
                result += char
        return result.strip()

    return np.array([_criteria(s) for s in strings])
