"""Query tools for NED and AllWISE cross-matching."""

from __future__ import annotations

import logging
import time

import numpy as np
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table, vstack
from astroquery.ipac.ned import Ned
from astroquery.xmatch import XMatch

logger = logging.getLogger(__name__)

DEFAULT_SLEEP = 0.2


def query_ned(
    input_table: Table,
    ra_column: str = "RA",
    dec_column: str = "DEC",
    radius: float = 3,
    equinox: str = "J2000.0",
    chunk: int = 400,
    sleep_time: float = DEFAULT_SLEEP,
) -> Table:
    """
    Query NED for redshifts and object types based on RA/DEC coordinates.

    Parameters
    ----------
    input_table : astropy.table.Table
        Input table containing RA and DEC columns.
    ra_column : str, optional
        Name of the RA column. Default is 'RA'.
    dec_column : str, optional
        Name of the DEC column. Default is 'DEC'.
    radius : float, optional
        Search radius in arcseconds. Default is 3.
    equinox : str, optional
        Equinox for coordinates. Default is 'J2000.0'.
    chunk : int, optional
        Slice size to avoid NED query overflow. Default is 400.
    sleep_time : float, optional
        Pause between chunks in seconds. Default is 0.2.

    Returns
    -------
    table : astropy.table.Table
        Table with 'Z' and 'NED_TYPE' columns added/updated.
    """
    if ra_column not in input_table.colnames or dec_column not in input_table.colnames:
        raise ValueError(
            f"Columns '{ra_column}' and '{dec_column}' must exist in the input table."
        )

    table = input_table.copy()
    table["Z"] = np.float64(0)
    table["NED_TYPE"] = "Unknown"

    rows = np.arange(0, len(table) + chunk, chunk)
    n_chunks = len(rows) - 1

    for ci in range(n_chunks):
        start, end = rows[ci], rows[ci + 1]
        sub = table[start:end]
        coords = SkyCoord(
            sub[ra_column].value * u.deg,
            sub[dec_column].value * u.deg,
            equinox=equinox,
        )

        for i, coord in enumerate(coords):
            try:
                ned_results = Ned.query_region(coord, radius=radius * u.arcsec)
            except Exception:
                logger.debug("NED query failed for source %d", start + i)
                continue

            if len(ned_results) == 0:
                continue

            ned_results.sort("Separation")
            ned_results["Redshift"] = ned_results["Redshift"].filled(0)
            match = ned_results[0]
            table["Z"][start + i] = match["Redshift"]
            table["NED_TYPE"][start + i] = str(match["Type"])

        logger.info(
            "NED chunk %d/%d done (rows %d–%d).", ci + 1, n_chunks, start, end
        )
        if ci < n_chunks - 1:
            time.sleep(sleep_time)

    # Normalise object types
    types_to_keep = {"G", "QSO", "RadioS"}
    ned_types = np.array(table["NED_TYPE"].astype(str))
    ned_types[~np.isin(ned_types, list(types_to_keep))] = "Unknown"
    table["NED_TYPE"] = ned_types

    return table


def xmatch_by_chunk(
    input_table: Table,
    ra_column: str = "RA",
    dec_column: str = "DEC",
    radius: float = 3,
    chunk: int = 400,
    sleep_time: float = DEFAULT_SLEEP,
    catalog: str = "vizier:II/328/allwise",
) -> Table:
    """
    Cross-match against AllWISE (or another VizieR catalogue) by chunk.

    Parameters
    ----------
    input_table : astropy.table.Table
        Input table with coordinates.
    ra_column : str, optional
        RA column name.
    dec_column : str, optional
        DEC column name.
    radius : float, optional
        Cross-match radius in arcseconds.
    chunk : int, optional
        Slice size per query.
    sleep_time : float, optional
        Pause between chunks in seconds.
    catalog : str, optional
        VizieR catalogue identifier.

    Returns
    -------
    result : astropy.table.Table
        Merged table with AllWISE photometry.
    """
    rows = np.arange(0, len(input_table) + chunk, chunk)
    n_chunks = len(rows) - 1
    logger.info("Cross-matching in %d chunks of size %d.", n_chunks, chunk)

    result = XMatch.query(
        cat1=input_table[rows[0]:rows[1]],
        cat2=catalog,
        max_distance=radius * u.arcsec,
        colRA1=ra_column,
        colDec1=dec_column,
    )

    for ci in range(1, n_chunks):
        start, end = rows[ci], rows[ci + 1]
        logger.info(
            "XMatch chunk %d/%d: rows %d–%d.", ci + 1, n_chunks, start, end
        )
        next_query = XMatch.query(
            cat1=input_table[start:end],
            cat2=catalog,
            max_distance=radius * u.arcsec,
            colRA1=ra_column,
            colDec1=dec_column,
        )
        result = vstack([result, next_query])
        time.sleep(sleep_time)

    return result
