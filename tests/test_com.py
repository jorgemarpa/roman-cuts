"""
Unit tests for roman_cuts.com.

Integration tests that require MAST credentials or actual ASDF files are not
run in CI.  Each is marked with ``pytest.mark.integration`` and skipped by
default; run them locally with::

    pytest -m integration
"""

import pytest

from roman_cuts.com import (
    make_cutout,
    query_mast_files,
    run_cutout_pipeline,
    save_to_asdf,
)
from roman_cuts.com.io import _detect_platform
from roman_cuts.com.query import FILE_TYPE_MAP


def test_public_api_importable():
    """All public com symbols are importable from roman_cuts.com."""
    assert callable(query_mast_files)
    assert callable(make_cutout)
    assert callable(run_cutout_pipeline)
    assert callable(save_to_asdf)


def test_file_type_map_keys():
    """FILE_TYPE_MAP contains l1, l2, and l4 entries."""
    assert set(FILE_TYPE_MAP.keys()) == {"l1", "l2", "l4"}


def test_query_mast_files_bad_file_type():
    """query_mast_files raises ValueError for an unknown file_type."""
    with pytest.raises(ValueError, match="file_type must be one of"):
        query_mast_files(1055, 5, "F146", file_type="l3")


def test_detect_platform_returns_known_value():
    """_detect_platform always returns a known string."""
    platform = _detect_platform()
    assert platform in ("rrn", "smdc", "standalone")


def test_detect_platform_env_override(monkeypatch):
    """ROMAN_ENV env var overrides auto-detection."""
    monkeypatch.setenv("ROMAN_ENV", "smdc")
    assert _detect_platform() == "smdc"
    monkeypatch.setenv("ROMAN_ENV", "rrn")
    assert _detect_platform() == "rrn"
    monkeypatch.setenv("ROMAN_ENV", "standalone")
    assert _detect_platform() == "standalone"


def test_query_mast_files_pagination_and_limit():
    """query_mast_files paginates with offset/limit when total > page_size."""
    from astropy.table import Table

    class FakeMission:
        def __init__(self):
            self.calls = []

        def query_criteria(self, **kwargs):
            self.calls.append(kwargs)
            if kwargs.get("count_only"):
                return 5
            offset = int(kwargs.get("offset", 0))
            limit = int(kwargs.get("limit", 5))
            datasets = [f"ds_{i:02d}" for i in range(offset, min(5, offset + limit))]
            return Table({"dataset": datasets})

        def get_unique_product_list(self, results):
            return Table({"dataset": results["dataset"], "filename": [f"{d}_cal.asdf" for d in results["dataset"]]})

        def filter_products(self, prod_list, file_suffix="_cal"):
            return prod_list

    m = FakeMission()
    prods, _ = query_mast_files(1055, 2, "F146", file_type="l2", mission=m, page_size=2)
    assert len(prods) == 5
    offsets = [c["offset"] for c in m.calls if "offset" in c]
    assert offsets == [0, 2, 4]

    m2 = FakeMission()
    prods2, _ = query_mast_files(1055, 2, "F146", file_type="l2", mission=m2, limit=3)
    assert len(prods2) == 3
    assert len(m2.calls) == 1
    assert m2.calls[0]["limit"] == 3


@pytest.mark.integration
def test_query_mast_files_live():
    """Live MAST query — requires MAST_API_TOKEN in the environment."""
    import os
    if not os.environ.get("MAST_API_TOKEN"):
        pytest.skip("MAST_API_TOKEN not set")
    products = query_mast_files(1055, 5, "F146", observation=1)
    assert len(products) > 0
    assert "filename" in products.colnames


def test_cli_readme_example_creates_output_dir(tmp_path, monkeypatch):
    """CLI entrypoint parses README flags, forwards limit=max_files, and creates --output-path."""
    import sys

    import numpy as np
    import pandas as pd
    from astropy.table import Table
    from astropy.time import Time

    import roman_cuts.com.cli as cli_mod
    import roman_cuts.com.pipeline as pipe_mod

    seen = {}

    def fake_query(program_id, detector, filter_name, **kwargs):
        seen["query_kwargs"] = kwargs
        return Table({"filename": ["r0105501001001003001_0001_wfi02_f146_cal.asdf"]}), object()

    def fake_cutout(files, ra, dec, size, **kwargs):
        cube = np.zeros((4, len(files), 25, 25), dtype=np.float32)
        meta = pd.DataFrame({
            "observation_id": ["r0105501001001003001"],
            "detector": ["WFI02"],
            "optical_element": ["F146"],
            "ra_target": [250.3565],
            "dec_target": [36.4925],
            "mid_time": [Time(60000.0, format="mjd")],
        })
        return [cube], [meta], [[None]]

    monkeypatch.setattr(pipe_mod, "query_mast_files", fake_query)
    monkeypatch.setattr(pipe_mod, "make_cutout", fake_cutout)

    out_dir = tmp_path / "cutouts"
    assert not out_dir.exists()

    monkeypatch.setattr(
        sys,
        "argv",
        [
            "roman-com-cutout",
            "--ra", "250.3565",
            "--dec", "36.4925",
            "--program-id", "1055",
            "--detector", "2",
            "--filter", "F146",
            "--execution-plan", "1",
            "--cutout-size", "25",
            "--max-files", "10",
            "--output-path", str(out_dir),
        ],
    )
    cli_mod.main()

    assert seen["query_kwargs"]["limit"] == 10
    saved = list(out_dir.glob("*.asdf"))
    assert len(saved) == 1
    assert saved[0].name == "roman_cutout_p01055_ep01_WFI02_F146_ra250.35650_dec36.49250.asdf"
