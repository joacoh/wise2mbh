"""K-correction lookup tables from Jarrett+2023."""

from __future__ import annotations

from importlib import resources

import pandas as pd


def _load_table(filename: str) -> pd.DataFrame:
    """Load a whitespace-separated .tbl file from this package."""
    ref = resources.files("wise2mbh.kcorrections").joinpath(filename)
    with ref.open() as fh:
        return pd.read_table(fh, sep=r"\s+")


ekcorr = _load_table("E.kcorrection_fw1_w1w2_w1w3.tbl")
skcorr = _load_table("Sb.kcorrection_fw1_w1w2_w1w3.tbl")
lkcorr = _load_table("S0.kcorrection_fw1_w1w2_w1w3.tbl")
