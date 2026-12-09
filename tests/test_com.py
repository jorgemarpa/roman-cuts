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


def test_make_cutout_preserves_native_plane_dtypes(tmp_path, monkeypatch):
    """make_cutout returns per-target 4-tuples preserving source ASDF dtypes (f32, f16, u32, f16)."""
    from contextlib import contextmanager

    import asdf
    import numpy as np
    from astropy.wcs import WCS

    import roman_cuts.com.cutout as cutout_mod
    from roman_cuts.com.pipeline import save_to_asdf

    wcs = WCS(naxis=2)
    wcs.wcs.crpix = [50.0, 50.0]
    wcs.wcs.cdelt = [-0.11 / 3600.0, 0.11 / 3600.0]
    wcs.wcs.crval = [250.35, 36.49]
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]

    class FakeWCS:
        def world_to_pixel(self, coords):
            return wcs.world_to_pixel(coords)

        def pixel_to_world(self, x, y):
            return wcs.pixel_to_world(x, y)

        @property
        def pixel_shape(self):
            return (100, 100)

        @property
        def world_n_dim(self):
            return 2

        @property
        def pixel_n_dim(self):
            return 2

        def __getitem__(self, item):
            return self

    @contextmanager
    def fake_open_asdf(fname, mission=None, platform=None):
        tree = {
            "roman": {
                "data": np.ones((100, 100), dtype=np.float32),
                "err": np.full((100, 100), 0.5, dtype=np.float16),
                "dq": np.full((100, 100), 4, dtype=np.uint32),
                "dumo": np.full((100, 100), 0.1, dtype=np.float16),
                "meta": {
                    "wcs": FakeWCS(),
                    "exposure": {"mid_time": "2026-10-02T04:00:00"},
                    "observation": {"observation_id": "r0105501001001003001"},
                    "instrument": {"detector": "WFI02", "optical_element": "F146"},
                    "photometry": {
                        "conversion_megajanskys": 0.20976277,
                        "pixelarea_steradians": 2.7199976e-13,
                    },
                },
            }
        }
        yield tree

    monkeypatch.setattr(cutout_mod, "_open_asdf", fake_open_asdf)
    monkeypatch.setattr(cutout_mod, "_detect_platform", lambda: "local")
    monkeypatch.setattr(cutout_mod, "SlicedLowLevelWCS", lambda w, sl: w)
    monkeypatch.setattr(cutout_mod, "HighLevelWCSWrapper", lambda w: w)

    # Target 0: fully inside (pixel 49, 49); Target 1: partial overlap near edge (pixel 1, 1)
    edge_sky = wcs.pixel_to_world(1.0, 1.0)
    cubes, metas, gwcsss = cutout_mod.make_cutout(
        ["f1.asdf", "f2.asdf"],
        ra=[250.35, edge_sky.ra.deg],
        dec=[36.49, edge_sky.dec.deg],
        size=11,
        lite=False,
        n_workers=1,
    )

    assert len(cubes) == 2
    for c in cubes:
        assert isinstance(c, tuple) and len(c) == 4
        assert c[0].dtype == np.float32 and c[0].shape == (2, 11, 11)
        assert c[1].dtype == np.float16 and c[1].shape == (2, 11, 11)
        assert c[2].dtype == np.uint32 and c[2].shape == (2, 11, 11)
        assert c[3].dtype == np.float16 and c[3].shape == (2, 11, 11)

    # Photometry metadata from roman/meta/photometry is propagated to every row
    assert np.allclose(metas[0]["conversion_megajanskys"], 0.20976277)
    assert np.allclose(metas[0]["pixelarea_steradians"], 2.7199976e-13)

    # Partial-overlap target should have NaN in float planes and 1 (DO_NOT_USE) in uint32 dq
    assert np.isnan(cubes[1][0][0, 0, 0])
    assert cubes[1][2][0, 0, 0] == 1
    assert cubes[1][2][0, 5, 5] == 4

    out_asdf = tmp_path / "native_dtypes.asdf"
    save_to_asdf(cubes[0], metas[0], [None, None], str(out_asdf), n_workers=1)
    with asdf.open(out_asdf) as af:
        assert np.asarray(af["roman"]["data"]).dtype == np.float32
        assert np.asarray(af["roman"]["err"]).dtype == np.float16
        assert np.asarray(af["roman"]["dq"]).dtype == np.uint32
        assert np.asarray(af["roman"]["dumo"]).dtype == np.float16
