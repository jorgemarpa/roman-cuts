"""Tests for S3 routing in roman_cuts.com.io."""

from contextlib import contextmanager
from unittest.mock import MagicMock, patch

from roman_cuts.com.io import _open_asdf, build_stpubdata_s3_uri


def test_build_stpubdata_s3_uri():
    uri = build_stpubdata_s3_uri("some/dir/r0105501001001003001_0001_wfi02_f146_cal.asdf", 1055)
    assert uri == "s3://stpubdata/roman/public/1055/L2/r0105501001001003001_0001_wfi02_f146_cal.asdf"


def test_open_asdf_s3_precedes_mission_and_uses_anon_for_stpubdata():
    mock_mission = MagicMock()
    mock_fs = MagicMock()
    mock_file_handle = MagicMock()
    mock_af = MagicMock()

    @contextmanager
    def _fake_open(*args, **kwargs):
        yield mock_file_handle

    @contextmanager
    def _fake_asdf_open(*args, **kwargs):
        yield mock_af

    mock_fs.open.side_effect = _fake_open

    with (
        patch("roman_cuts.com.io._get_s3fs", return_value=mock_fs) as get_s3fs_mock,
        patch("roman_cuts.com.io.asdf.open", side_effect=_fake_asdf_open) as asdf_open_mock,
    ):
        with _open_asdf(
            "s3://stpubdata/roman/public/1055/L2/test_cal.asdf",
            mission=mock_mission,
            platform="smdc",
        ) as af:
            assert af is mock_af

    get_s3fs_mock.assert_called_once_with(True)
    mock_fs.open.assert_called_once_with("s3://stpubdata/roman/public/1055/L2/test_cal.asdf", "rb")
    asdf_open_mock.assert_called_once()
    mock_mission.read_product.assert_not_called()
