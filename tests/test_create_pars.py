from __future__ import annotations

from pathlib import Path

import pytest
import yaml
from dbetto import time
from legenddataflowscripts.workflow import subst_vars

import legenddataflow.methods.create_pars_keylist as cpk
from legenddataflow.methods import (
    FileKey,
    ParsKeyResolve,
    patterns,
)
from legenddataflow.methods.pars_loading import ParsCatalog

testprod = Path(__file__).parent / "dummy_cycle"

with (testprod / "config.yaml").open() as r:
    setup = yaml.safe_load(r)
subst_vars(setup, var_values={"_": str(testprod)})


def test_create_pars_keylist():
    key1 = FileKey("l200", "p00", "r000", "cal", "20230101T123456Z")
    assert ParsKeyResolve.entry_from_filekey(
        key1, {"cal": ["par_dsp"]}
    ).valid_from == time.unix_time("20230101T123456Z")
    key2 = FileKey("l200", "p00", "r000", "cal", "20230102T123456Z")
    assert ParsKeyResolve.match_keys(key1, key2) == key1
    key3 = FileKey("l200", "p00", "r000", "cal", "20230101T000000Z")
    assert ParsKeyResolve.match_keys(key1, key3) == key3
    assert ParsKeyResolve.generate_par_keylist([key1, key2, key3]) == [key3]
    pkey1 = ParsKeyResolve.entry_from_filekey(key1, {"cal": ["par_dsp"]})
    pkey2 = ParsKeyResolve.entry_from_filekey(
        FileKey("l200", "p00", "r000", "lar", "20230102T123456Z"), {"lar": "par_dsp"}
    )
    assert pkey2.file == [
        "lar/p00/r000/l200-p00-r000-lar-20230102T123456Z-par_dsp.yaml"
    ]
    ParsKeyResolve.match_entries(pkey1, pkey2)
    assert set(pkey2.file) == {
        "cal/p00/r000/l200-p00-r000-cal-20230101T123456Z-par_dsp.yaml",
        "lar/p00/r000/l200-p00-r000-lar-20230102T123456Z-par_dsp.yaml",
    }
    keylist = sorted(
        ParsKeyResolve.get_keys(
            "-*-*-*-cal",
            patterns.get_pattern_tier_daq(setup, extension="*", check_in_cycle=False),
        ),
        key=FileKey.get_unix_timestamp,
    )
    assert keylist == [
        FileKey("l200", "p00", "r000", "cal", "20230101T123456Z"),
        FileKey("l200", "p00", "r001", "cal", "20230202T004321Z"),
    ]

    keylist += ParsKeyResolve.get_keys(
        "-*-*-*-lar", patterns.get_pattern_tier_daq(setup, check_in_cycle=False)
    )
    keylist = sorted(keylist, key=FileKey.get_unix_timestamp)
    assert keylist == [
        FileKey("l200", "p00", "r000", "cal", "20230101T123456Z"),
        FileKey("l200", "p00", "r000", "lar", "20230110T123456Z"),
        FileKey("l200", "p00", "r001", "cal", "20230202T004321Z"),
    ]

    pkeylist = ParsKeyResolve.generate_par_keylist(keylist)
    assert pkeylist == keylist
    assert set(
        ParsKeyResolve.match_all_entries(
            pkeylist, {"cal": ["par_dsp"], "lar": ["par_dsp"]}
        )[1].file
    ) == {
        "cal/p00/r000/l200-p00-r000-cal-20230101T123456Z-par_dsp.yaml",
        "lar/p00/r000/l200-p00-r000-lar-20230110T123456Z-par_dsp.yaml",
    }


def test_apply_run_override_missing_all(tmp_path):
    overwrite_validity = tmp_path / "validity.yaml"
    overwrite_validity.write_text(
        yaml.dump(
            [
                {
                    "valid_from": "20230101T000000Z",
                    "apply": ["a.yaml"],
                    "category": "other",
                }
            ]
        )
    )
    hit_catalog = ParsCatalog({"all": []})
    with pytest.raises(ValueError, match="has no 'all' system entry"):
        ParsKeyResolve.apply_run_override(hit_catalog, {}, overwrite_validity)

    overwrite_validity.write_text(
        yaml.dump([{"valid_from": "20230101T000000Z", "apply": ["a.yaml"]}])
    )
    hit_catalog = ParsCatalog({"other": []})
    with pytest.raises(ValueError, match="par catalog passed to apply_run_override"):
        ParsKeyResolve.apply_run_override(hit_catalog, {}, overwrite_validity)


def test_get_par_catalog_keylist_memo():
    search_pattern = patterns.get_pattern_tier_daq(
        setup, extension="*", check_in_cycle=False
    )
    cpk._keylist_cache.clear()
    cat1 = ParsKeyResolve.get_par_catalog(
        "-*-*-*-cal", search_pattern, {"cal": ["par_dsp"]}
    )
    assert len(cpk._keylist_cache) == 1
    cat2 = ParsKeyResolve.get_par_catalog(
        "-*-*-*-cal", search_pattern, {"cal": ["par_hit"]}
    )
    # the filesystem scan is shared, but each name_dict gets its own catalog
    assert len(cpk._keylist_cache) == 1
    assert cat1 is not cat2
    assert [e.valid_from for e in cat1.entries["all"]] == [
        e.valid_from for e in cat2.entries["all"]
    ]
    assert any("par_dsp" in f for e in cat1.entries["all"] for f in e.file)
    assert any("par_hit" in f for e in cat2.entries["all"] for f in e.file)
    assert not any("par_hit" in f for e in cat1.entries["all"] for f in e.file)


def fkey(run, datatype, hour, period="p00"):
    """
    File key of a file taken on 1 January 2023.

    Parameters
    ----------
    run : str
        Run, e.g. ``"r000"``.
    datatype : str
        Data type, e.g. ``"cal"``.
    hour : int
        Hour of the timestamp.
    period : str, optional
        Period.

    Returns
    -------
    FileKey
        Key of the file.
    """
    return FileKey("l200", period, run, datatype, f"20230101T{hour:02d}0000Z")


def run_keys(run, n_files, first_hour, datatype="cal", period="p00"):
    """
    File keys of one run, one file per hour.

    Parameters
    ----------
    run : str
        Run, e.g. ``"r000"``.
    n_files : int
        Number of files.
    first_hour : int
        Hour of the first file.
    datatype : str, optional
        Data type.
    period : str, optional
        Period.

    Returns
    -------
    list of FileKey
        Keys in time order.
    """
    return [fkey(run, datatype, first_hour + i, period) for i in range(n_files)]


RESUMED_RUN = [
    fkey("r000", "cal", 0),
    fkey("r000", "cal", 1),
    fkey("r001", "cal", 2),
    fkey("r001", "cal", 3),
    fkey("r000", "cal", 4),
    fkey("r000", "cal", 5),
]


@pytest.mark.parametrize(
    ("keys", "expected"),
    [
        pytest.param(
            [
                fkey("r000", "cal", 0),
                fkey("r000", "cal", 1),
                fkey("r000", "lar", 2),
                fkey("r000", "lar", 3),
                fkey("r000", "cal", 4),
                fkey("r000", "lar", 5),
            ],
            [
                fkey("r000", "cal", 0),
                fkey("r000", "lar", 2),
                fkey("r000", "cal", 4),
                fkey("r000", "lar", 5),
            ],
            id="interleaved-cal-lar",
        ),
        pytest.param(
            RESUMED_RUN,
            [fkey("r000", "cal", 0), fkey("r001", "cal", 2), fkey("r000", "cal", 4)],
            id="resumed-run",
        ),
        pytest.param(
            [
                fkey("r000", "cal", 0),
                fkey("r000", "cal", 0),
                fkey("r000", "cal", 1),
                fkey("r001", "cal", 2),
                fkey("r001", "cal", 2),
            ],
            [fkey("r000", "cal", 0), fkey("r001", "cal", 2)],
            id="duplicates",
        ),
        pytest.param(
            [RESUMED_RUN[i] for i in (4, 1, 5, 2, 0, 3)],
            [fkey("r000", "cal", 0), fkey("r001", "cal", 2), fkey("r000", "cal", 4)],
            id="unsorted",
        ),
    ],
)
def test_generate_par_keylist_without_min_file_num(keys, expected):
    """Each change of run or data type in time starts a new key."""
    assert ParsKeyResolve.generate_par_keylist(keys) == expected


def test_drop_short_runs_keeps_short_first_run_of_each_period():
    keys = (
        run_keys("r000", 1, 0)
        + run_keys("r001", 3, 1)
        + run_keys("r002", 1, 4, period="p01")
        + run_keys("r003", 3, 5, period="p01")
    )
    assert ParsKeyResolve.drop_short_runs(keys, 3) == keys


def test_drop_short_runs_drops_short_middle_and_last_runs():
    r000 = run_keys("r000", 3, 0)
    r001 = run_keys("r001", 1, 3)
    r002 = run_keys("r002", 3, 4)
    r003 = run_keys("r003", 2, 7)
    assert ParsKeyResolve.drop_short_runs(r000 + r001 + r002 + r003, 3) == r000 + r002


def test_drop_short_runs_keeps_runs_with_exactly_min_file_num():
    r000 = run_keys("r000", 3, 0)
    r001 = run_keys("r001", 3, 3)
    r002 = run_keys("r002", 2, 6)
    assert ParsKeyResolve.drop_short_runs(r000 + r001 + r002, 3) == r000 + r001


def test_drop_short_runs_counts_duplicate_keys_once():
    r000 = run_keys("r000", 3, 0)
    r001 = [fkey("r001", "cal", 3)] * 3
    r002 = [fkey("r002", "cal", 4), fkey("r002", "cal", 4), fkey("r002", "cal", 5)]
    assert ParsKeyResolve.drop_short_runs(r000 + r001 + r002, 2) == r000 + r002


def test_drop_short_runs_decides_first_run_per_datatype():
    """The first lar run of the period is kept although cal data came first."""
    cal = run_keys("r000", 3, 0) + run_keys("r001", 3, 3)
    lar_r001 = run_keys("r001", 1, 6, datatype="lar")
    lar_r002 = run_keys("r002", 1, 7, datatype="lar")
    assert (
        ParsKeyResolve.drop_short_runs(cal + lar_r001 + lar_r002, 2) == cal + lar_r001
    )


@pytest.fixture
def phy_raw_pattern(tmp_path):
    """
    Raw-tier pattern over empty phy files.

    Runs r000 and r002 have three files each, r001 has one.

    Parameters
    ----------
    tmp_path : pathlib.Path
        Folder of the raw tier.

    Returns
    -------
    pathlib.Path
        Raw-tier file pattern.
    """
    pattern = patterns.get_pattern_tier(
        {"paths": {"tier_raw": str(tmp_path)}}, "raw", check_in_cycle=False
    )
    for key in (
        run_keys("r000", 3, 0, datatype="phy")
        + run_keys("r001", 1, 3, datatype="phy")
        + run_keys("r002", 3, 4, datatype="phy")
    ):
        path = Path(str(pattern).format(**key._asdict()))
        path.parent.mkdir(parents=True, exist_ok=True)
        path.touch()
    return pattern


def test_par_catalog_min_file_num_uses_previous_run(phy_raw_pattern):
    """Data in a run with too few files takes the par file of the run before."""
    catalog = ParsKeyResolve.get_par_catalog(
        "-*-*-*-phy", phy_raw_pattern, {"phy": ["par_dsp"]}, min_file_num=2
    )
    assert catalog.valid_for("20230101T033000Z") == [
        "phy/p00/r000/l200-p00-r000-phy-20230101T000000Z-par_dsp.yaml"
    ]
    assert catalog.valid_for("20230101T043000Z") == [
        "phy/p00/r002/l200-p00-r002-phy-20230101T040000Z-par_dsp.yaml"
    ]


def test_get_par_catalog_min_file_num_keeps_cached_keylist(phy_raw_pattern):
    """Dropping short runs does not change the cached keylist: a later call
    without ``min_file_num`` still sees the short run."""
    cpk._keylist_cache.clear()
    without_r001 = [time.unix_time(t) for t in ("20230101T000000Z", "20230101T040000Z")]
    with_r001 = [
        time.unix_time(t)
        for t in ("20230101T000000Z", "20230101T030000Z", "20230101T040000Z")
    ]
    for min_file_num, expected in (
        (2, without_r001),
        (None, with_r001),
        (2, without_r001),
    ):
        catalog = ParsKeyResolve.get_par_catalog(
            "-*-*-*-phy",
            phy_raw_pattern,
            {"phy": ["par_dsp"]},
            min_file_num=min_file_num,
        )
        assert [e.valid_from for e in catalog.entries["all"]] == expected
