from __future__ import annotations

import logging
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest
from dbetto import AttrsDict
from dbetto.catalog import Catalog
from dbetto.time import unix_time

from legenddataflow.methods import ParsCatalog
from legenddataflow.methods.pars_loading import get_phy_par_files

log = logging.getLogger(__name__)

SPMS_RULES = {"dsp": "par_dsp_spms_templates", "hit": "par_hit_spms_calibration"}
P03_CONFIG = unix_time("20221118T000000Z")
P13_CONFIG = unix_time("20241210T225016Z")
CONFIG_DB = Catalog(
    {
        "all": [
            Catalog.Entry(
                P03_CONFIG,
                AttrsDict(
                    {
                        "snakemake_rules": {
                            "par_dsp_spms_templates": {},
                            "par_hit_spms_calibration": {},
                            "build_dsp": {},
                        }
                    }
                ),
            ),
            Catalog.Entry(
                P13_CONFIG, AttrsDict({"snakemake_rules": {"build_dsp": {}}})
            ),
        ],
        "xyz": [
            Catalog.Entry(
                P03_CONFIG, AttrsDict({"snakemake_rules": {"build_dsp": {}}})
            ),
        ],
    }
)


def test_match_pars_files():
    filelist1 = ["file1_step1_typeA", "file2_step2_typeB"]
    filelist2 = ["file3_step1_typeA", "file4_step3_typeC"]

    with patch(
        "legenddataflow.methods.pars_loading.ProcessingFileKey.get_filekey_from_pattern"
    ) as mock_get_filekey:
        mock_get_filekey.side_effect = [
            MagicMock(processing_step="step1", datatype="typeA"),
            MagicMock(processing_step="step2", datatype="typeB"),
            MagicMock(processing_step="step1", datatype="typeA"),
            MagicMock(processing_step="step3", datatype="typeC"),
        ]

        result1 = ParsCatalog.match_pars_files(filelist1, filelist2)

        assert result1 == ["file1_step1_typeA", "file3_step1_typeA"]


def test_get_par_file(tmp_path):
    overwrite_path = tmp_path / "overwrite"
    setup = {
        "paths": {
            "par": "/pars",
            "overwrite": str(overwrite_path),
            "det_status": "/det_status",
        }
    }
    timestamp = "20230101T000000Z"
    tier = "test_tier"
    # the overwrite validity file must exist for get_par_file to read it
    (overwrite_path / tier).mkdir(parents=True)
    (overwrite_path / tier / "validity.yaml").touch()

    catalog = ParsCatalog.get(
        [
            {"valid_from": "20230101T000000Z", "apply": ["file1.yaml", "file2.yaml"]},
        ]
    )
    log.debug(catalog)

    with (
        patch("legenddataflow.methods.pars_loading.pars_path") as mock_pars_path,
        patch(
            "legenddataflow.methods.pars_loading.get_pars_path"
        ) as mock_get_pars_path,
        patch(
            "legenddataflow.methods.pars_loading.par_overwrite_path"
        ) as mock_par_overwrite_path,
        patch(
            "legenddataflow.methods.pars_loading.cached_catalog_read"
        ) as mock_read_from,
        patch(
            "legenddataflow.methods.pars_loading.ParsCatalog.valid_for"
        ) as mock_valid_for,
        patch(
            "legenddataflow.methods.pars_loading.ParsCatalog.match_pars_files"
        ) as mock_match_pars_files,
    ):
        mock_pars_path.return_value = setup["paths"]["par"]
        mock_get_pars_path.return_value = setup["paths"]["par"]
        mock_par_overwrite_path.return_value = setup["paths"]["overwrite"]
        mock_read_from.return_value = ParsCatalog({"all": []})
        mock_valid_for.side_effect = [
            ["file3.yaml"],  # pars_files_overwrite
            None,  # run_overwrite
        ]
        mock_match_pars_files.return_value = (
            ["file1.yaml", "file2.yaml"],
            ["file3.yaml"],
        )

        result = ParsCatalog.get_par_file(catalog, setup, timestamp, tier)
        expected_result = [
            Path("/pars/file1.yaml"),
            Path("/pars/file2.yaml"),
            overwrite_path / tier / "file3.yaml",
        ]

        assert result == expected_result


def test_get_par_file_missing_overwrite_validity(tmp_path):
    setup = {"paths": {"par": "/pars", "overwrite": str(tmp_path / "overwrite")}}
    catalog = ParsCatalog.get(
        [{"valid_from": "20230101T000000Z", "apply": ["file1.yaml"]}]
    )

    with (
        patch("legenddataflow.methods.pars_loading.pars_path") as mock_pars_path,
        patch(
            "legenddataflow.methods.pars_loading.get_pars_path"
        ) as mock_get_pars_path,
        patch(
            "legenddataflow.methods.pars_loading.par_overwrite_path"
        ) as mock_par_overwrite_path,
    ):
        mock_pars_path.return_value = setup["paths"]["par"]
        mock_get_pars_path.return_value = setup["paths"]["par"]
        mock_par_overwrite_path.return_value = setup["paths"]["overwrite"]

        with pytest.raises(FileNotFoundError, match="par-overwrite validity file"):
            ParsCatalog.get_par_file(catalog, setup, "20230101T000000Z", "test_tier")


def test_get_par_file_out_of_cycle_tier(tmp_path):
    """When the tier pars path lies outside the cycle, the validity catalog is
    read from that path (through the catalog cache) instead of from self."""
    pars_dir = tmp_path / "external_pars"
    pars_dir.mkdir()
    (pars_dir / "validity.yaml").write_text(
        "- valid_from: 20230101T000000Z\n  apply:\n    - file1.yaml\n"
    )
    overwrite_dir = tmp_path / "overwrite" / "test_tier"
    overwrite_dir.mkdir(parents=True)
    (overwrite_dir / "validity.yaml").write_text(
        "- valid_from: 20230101T000000Z\n  apply:\n    - file3.yaml\n"
    )
    setup = {}

    with (
        patch("legenddataflow.methods.pars_loading.pars_path") as mock_pars_path,
        patch(
            "legenddataflow.methods.pars_loading.get_pars_path"
        ) as mock_get_pars_path,
        patch(
            "legenddataflow.methods.pars_loading.par_overwrite_path"
        ) as mock_par_overwrite_path,
    ):
        mock_pars_path.return_value = "/somewhere/else"
        mock_get_pars_path.return_value = str(pars_dir)
        mock_par_overwrite_path.return_value = str(tmp_path / "overwrite")

        catalog = ParsCatalog({"all": []})
        result = ParsCatalog.get_par_file(
            catalog, setup, "20230201T000000Z", "test_tier"
        )

    assert result == [pars_dir / "file1.yaml", overwrite_dir / "file3.yaml"]


def test_get_par_file_without_override(tmp_path):
    """With ``include_override=False`` only the par files are returned and no
    par-overwrite validity file is needed; the default requires it."""
    (tmp_path / "overrides" / "dsp").mkdir(parents=True)
    setup = {
        "paths": {
            "par": str(tmp_path / "par"),
            "par_dsp": str(tmp_path / "par" / "dsp"),
            "par_overwrite": str(tmp_path / "overrides"),
        }
    }
    catalog = ParsCatalog.get(
        [{"valid_from": "20230101T000000Z", "apply": ["file1.yaml"]}]
    )

    result = ParsCatalog.get_par_file(
        catalog, setup, "20230201T000000Z", "dsp", include_override=False
    )
    assert result == [tmp_path / "par" / "dsp" / "file1.yaml"]

    with pytest.raises(FileNotFoundError, match="par-overwrite validity file"):
        ParsCatalog.get_par_file(catalog, setup, "20230201T000000Z", "dsp")


def test_get_par_file_from_own_catalog_outside_cycle(tmp_path):
    """With ``from_validity_file=False`` the par files come from the catalog
    itself although ``paths.par_dsp`` lies outside ``paths.par``; the default
    reads the ``validity.yaml`` there."""
    par_dsp = tmp_path / "ref" / "par" / "dsp"
    par_dsp.mkdir(parents=True)
    (par_dsp / "validity.yaml").write_text(
        "- valid_from: 20230101T000000Z\n  apply:\n    - ref.yaml\n"
    )
    setup = {
        "paths": {
            "par": str(tmp_path / "cycle" / "par"),
            "par_dsp": str(par_dsp),
            "par_overwrite": str(tmp_path / "overrides"),
        }
    }
    catalog = ParsCatalog.get(
        [{"valid_from": "20230101T000000Z", "apply": ["own.yaml"]}]
    )

    own = ParsCatalog.get_par_file(
        catalog,
        setup,
        "20230201T000000Z",
        "dsp",
        include_override=False,
        from_validity_file=False,
    )
    assert own == [par_dsp / "own.yaml"]

    ref = ParsCatalog.get_par_file(
        catalog, setup, "20230201T000000Z", "dsp", include_override=False
    )
    assert ref == [par_dsp / "ref.yaml"]


@pytest.mark.parametrize(
    ("timestamp", "datatype", "gets_phy_pars"),
    [
        pytest.param("20230415T033517Z", "phy", True, id="phy"),
        pytest.param("20230415T033517Z", "tst", True, id="tst"),
        *[
            pytest.param("20230415T033517Z", datatype, False, id=datatype)
            for datatype in ("cal", "xtc", "fft", "pzc", "bkg", "pul")
        ],
        pytest.param("20250301T000000Z", "phy", False, id="phy-p13-config"),
        pytest.param("20230415T033517Z", "xyz", False, id="own-config-without-rule"),
    ],
)
@pytest.mark.parametrize("tier", ["dsp", "hit"])
def test_get_phy_par_files(tmp_path, tier, timestamp, datatype, gets_phy_pars):
    """Physics par files, without overrides, only where the config builds them."""
    setup = {
        "paths": {
            "par": str(tmp_path / "cycle" / "par"),
            "par_overwrite": str(tmp_path / "overrides"),
        }
    }
    for par_tier in ("dsp", "hit"):
        par_dir = tmp_path / "ref" / "par" / par_tier
        par_dir.mkdir(parents=True)
        (par_dir / "validity.yaml").write_text(
            "- valid_from: 20230101T000000Z\n  apply:\n    - ref.yaml\n"
        )
        setup["paths"][f"par_{par_tier}"] = str(par_dir)
        overrides = tmp_path / "overrides" / par_tier
        overrides.mkdir(parents=True)
        (overrides / "validity.yaml").write_text(
            "- valid_from: 20230101T000000Z\n  apply:\n    - override.yaml\n"
        )
    phy_catalog = ParsCatalog(
        {"all": [Catalog.Entry(unix_time("20230101T000000Z"), ["phy.yaml"])]}
    )

    result = get_phy_par_files(
        phy_catalog, setup, timestamp, datatype, tier, CONFIG_DB, SPMS_RULES[tier]
    )
    expected = [tmp_path / "ref" / "par" / tier / "phy.yaml"]
    assert result == (expected if gets_phy_pars else [])
