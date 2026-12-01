"""Unit and integration tests for wise2mbh.pipeline."""

import numpy as np
from astropy.table import Table

from wise2mbh.pipeline import (
    NO_DATA,
    depure_sample,
    process_chunk,
    run_parallel_pipeline,
    run_pipeline,
)


def _make_sample_table(n: int = 8, ex_as_bytes: bool = False) -> Table:
    """Create a synthetic AllWISE-like catalogue for testing."""
    ex_vals = ["5" if i % 2 == 0 else "0" for i in range(n)]
    if ex_as_bytes:
        ex_vals = [v.encode("ascii") for v in ex_vals]

    return Table(
        {
            "ONAME": [f"GAL_{i}" for i in range(n)],
            "RA": np.linspace(10.0, 20.0, n),
            "DEC": np.linspace(-5.0, 5.0, n),
            "Z": np.full(n, 0.05),
            "T": np.array([-4.0 if i == 0 else NO_DATA for i in range(n)]),
            "NED_TYPE": ["QSO" if i == 1 else "G" for i in range(n)],
            "W1mag": np.full(n, 11.0),
            "W2mag": np.full(n, 10.9),
            "W3mag": np.full(n, 9.5),
            "e_W1mag": np.full(n, 0.02),
            "e_W2mag": np.full(n, 0.02),
            "e_W3mag": np.full(n, 0.05),
            "qph": ["AAAA"] * n,
            "ex": ex_vals,
        }
    )


class TestDepureSample:
    def test_preserves_existing_ned_type_and_t(self):
        tbl = _make_sample_table(4)
        tbl["T"][2] = np.nan
        cleaned = depure_sample(tbl)

        assert cleaned["T"][0] == -4.0
        assert cleaned["T"][2] == NO_DATA
        assert str(cleaned["NED_TYPE"][0]) == "G"
        assert str(cleaned["NED_TYPE"][1]) == "QSO"

    def test_adds_ned_type_when_missing(self):
        tbl = _make_sample_table(3)
        del tbl["NED_TYPE"]
        cleaned = depure_sample(tbl)
        assert all(str(v) == "Unknown" for v in cleaned["NED_TYPE"])


class TestProcessChunk:
    def test_ex_resolved_works_for_str_and_bytes(self):
        tbl_str = depure_sample(_make_sample_table(4, ex_as_bytes=False))
        tbl_bytes = depure_sample(_make_sample_table(4, ex_as_bytes=True))

        res_str = process_chunk(tbl_str, 0, len(tbl_str), mc_size=50)
        res_bytes = process_chunk(tbl_bytes, 0, len(tbl_bytes), mc_size=50)

        assert len(res_str) == len(res_bytes) == 4
        # Source 0 has ex='5' and blue W2-W3 -> logSM uses resolved calibration
        assert np.isclose(
            res_str["logSM"][0], res_str["prior_logSMres"][0], atol=1e-6
        )
        assert np.isclose(
            res_bytes["logSM"][0], res_bytes["prior_logSMres"][0], atol=1e-6
        )


class TestSerialAndParallelPipeline:
    def test_parallel_matches_serial(self, tmp_path):
        tbl = _make_sample_table(10)
        # Include a source with invalid Z to verify depure_sample + INTERNAL_ID alignment
        tbl["Z"][0] = -1.0

        input_fits = str(tmp_path / "input.fits")
        serial_out = str(tmp_path / "serial.fits")
        parallel_out = str(tmp_path / "parallel.fits")
        tbl.write(input_fits, overwrite=True)

        res_serial = run_pipeline(
            input_fits, output_path=serial_out, mc_size=50, chunk_size=3
        )
        res_parallel = run_parallel_pipeline(
            input_fits,
            output_path=parallel_out,
            mc_size=50,
            chunk_size=3,
            n_workers=2,
        )

        assert len(res_serial) == len(res_parallel)
        assert list(res_serial["INTERNAL_ID"]) == list(res_parallel["INTERNAL_ID"])
        assert list(res_serial["QF"]) == list(res_parallel["QF"])
        assert np.allclose(res_serial["logMBH"], res_parallel["logMBH"], atol=0.5)
