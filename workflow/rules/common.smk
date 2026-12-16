"""
Helper functions for running data production
"""

from pathlib import Path
import json
import re
from legenddataflow.methods import patterns as patt
from legenddataflow.methods import cached_catalog_read
from legenddataflow.methods.pars_loading import get_phy_par_files
from dbetto.catalog import Catalog
from dbetto import TextDB, AttrsDict
from legenddataflowscripts.workflow import as_ro


def ro(path):
    return as_ro(config, path)


def get_blinding_curve_file(wildcards):
    """func to get the blinding calibration curves from the overrides"""
    par_files = cached_catalog_read(
        Path(patt.par_overwrite_path(config)) / "raw" / "validity.yaml"
    ).valid_for(wildcards.timestamp)
    if isinstance(par_files, str):
        return str(Path(patt.par_overwrite_path(config)) / "raw" / par_files)
    else:
        return [
            str(Path(patt.par_overwrite_path(config)) / "raw" / par_file)
            for par_file in par_files
        ]


def get_blinding_check_file(wildcards, raw_catalog):
    """func to get the right blinding check file"""
    if isinstance(raw_catalog, (str, Path)):
        par_files = cached_catalog_read(raw_catalog).valid_for(wildcards.timestamp)
    else:
        par_files = raw_catalog.valid_for(wildcards.timestamp)
    if isinstance(par_files, str):
        return Path(patt.get_pars_path(config, "raw")) / par_files
    else:
        return [
            Path(patt.get_pars_path(config, "raw")) / par_file for par_file in par_files
        ]


def set_last_rule_name(workflow, new_name):
    """Sets the name of the most recently created rule to be `new_name`.
    Useful when creating rules dynamically (i.e. unnamed).

    Warning
    -------
    This could mess up the workflow. Use at your own risk.
    """
    rules = workflow._rules
    last_key = next(reversed(rules))
    assert last_key == rules[last_key].name

    rules[new_name] = rules.pop(last_key)
    rules[new_name].name = new_name

    if workflow.default_target == last_key:
        workflow.default_target = new_name

    if last_key in workflow._localrules:
        workflow._localrules.remove(last_key)
        workflow._localrules.add(new_name)

    workflow.check_localrules()


def get_input_par_file(
    config,
    tier,
    wildcards=None,
    name=None,
    timestamp=None,
    allow_none=False,
    overwrite=True,
    extension="yaml",
):
    allow_none = config.get("allow_none_par", False) or allow_none
    par_overwrite_file = Path(patt.par_overwrite_path(config)) / tier / "validity.yaml"
    pars_files_overwrite = cached_catalog_read(par_overwrite_file).valid_for(
        wildcards.timestamp if wildcards is not None else timestamp,
        category=(
            wildcards.datatype
            if wildcards is not None and hasattr(wildcards, "datatype")
            else "all"
        ),
    )
    if name is None:
        fullname = f""
    else:
        fullname = f"{name}"
    if overwrite:
        fullname = f"{fullname}-overwrite.yaml"
    else:
        fullname = f"{fullname}.{extension}"

    out_files = []
    for pars_file in pars_files_overwrite:
        if fullname in str(pars_file):
            out_files.append(Path(patt.par_overwrite_path(config)) / tier / pars_file)

    if (
        len(out_files) == 0 and not allow_none
    ):  # | (hasattr(wildcards, "datatype") & (wildcards.datatype != "phy")))
        raise ValueError(
            f"Could not find name: {fullname} in {pars_files_overwrite} for {wildcards}"
        )
    else:
        return out_files


def get_search_pattern(config, tier):
    """
    This func gets the search pattern for the relevant tier passed.
    """
    if tier == "daq":
        return patt.get_pattern_tier_daq_unsorted(config, extension="*")
    elif tier == "daq_compress":
        return [
            patt.get_pattern_tier_daq_unsorted(config, extension="*"),
            patt.get_pattern_tier_daq(config, extension="*", check_in_cycle=False),
        ]
    elif tier == "raw":
        return patt.get_pattern_tier_daq(config, extension="*", check_in_cycle=False)
    else:
        return patt.get_pattern_tier(config, "raw", check_in_cycle=False)


def get_table_name(metadata, config, datatype, timestamp, detector, tier):
    if isinstance(metadata, (str, Path)):
        chmap = metadata.channelmap(timestamp, system=datatype)
    elif isinstance(metadata, Catalog):
        chmap = metadata.valid_for(timestamp, system=datatype)
    else:
        raise ValueError(
            f"metadata must be a string or a Catalog object, not {type(metadata)}"
        )
    if isinstance(detector, tuple):
        if detector[0] == "default":
            return config.table_format[tier].format(
                ch=chmap[detector[1].channel].daq.rawid
            )
        return config.table_format[tier].format(ch=chmap[detector[0]].daq.rawid)
    return config.table_format[tier].format(ch=chmap[detector].daq.rawid)


def get_all_channels(channelmap, timestamp, datatype):
    if isinstance(channelmap, (str, Path)):
        channelmap = TextDB(channelmap, lazy=True)

    if isinstance(channelmap, TextDB):
        chmap = channelmap.channelmaps.on(timestamp, system=datatype)
    else:
        chmap = channelmap.valid_for(timestamp, system=datatype)

    channels = sorted(chmap)

    if len(channels) == 0:
        print("WARNING: No channels found")  # noqa: T201

    return channels


def get_table_mapping(channelmap, timestamp, datatype, tier):
    if isinstance(channelmap, (str, Path)):
        channelmap = TextDB(channelmap, lazy=True)
    channel_dict = channelmap.valid_for(timestamp, system=datatype)
    detectors = get_all_channels(channelmap, timestamp, datatype)
    return json.dumps(
        {
            detector: f"ch{channel_dict[detector].daq.rawid:07}/{tier}"
            for detector in detectors
        }
    )


def get_alias(channelmap, timestamp, datatype, tier):
    if isinstance(channelmap, (str, Path)):
        channelmap = TextDB(channelmap, lazy=True)
    channel_dict = channelmap.valid_for(timestamp, system=datatype)
    detectors = get_all_channels(channelmap, timestamp, datatype)
    return json.dumps(
        {
            f"ch{channel_dict[detector].daq.rawid:07}/{tier}": f"{tier}/{detector}"
            for detector in detectors
        }
    )


def get_raw_alias(channelmap, timestamp, datatype):
    """Get the raw alias for the given channelmap, timestamp, and datatype."""
    if isinstance(channelmap, (str, Path)):
        channelmap = TextDB(channelmap, lazy=True)
    channel_dict = channelmap.valid_for(timestamp, system=datatype)
    detectors = get_all_channels(channelmap, timestamp, datatype)
    return json.dumps(
        [
            {
                f"ch{channel_dict[detector].daq.rawid:07}/raw": f"raw/{detector}"
                for detector in detectors
            },
            {
                f"ch{channel_dict[detector].daq.rawid:07}/raw": f"{detector}/raw"
                for detector in detectors
            },
        ]
    )


def strip_channel_wildcard_constraint(files):
    if isinstance(files, str):
        files = [files]
    return [re.sub(r"\{channel,[^}]+\}", "{channel}", file) for file in files]


def get_threads(wildcards):
    if config.get("multiprocess", False):
        mode = config.get("multiprocess_mode", "max_usage")
        if mode == "max_usage":
            return min(config.get("max_processes", 50), workflow.cores)
        elif mode == "single":
            return min(
                len(
                    get_table_mapping(
                        channelmap_textdb,
                        wildcards.timestamp,
                        wildcards.datatype,
                        "raw",
                    )
                ),
                workflow.cores,
                64,
            )
    else:
        return 1


def _make_tier_input_pars_file(
    wildcards, cal_catalog, cal_tier, phy_catalog, phy_tier, rule_name
):
    """
    Get the par files of a tier build.

    Parameters
    ----------
    wildcards : snakemake.io.Wildcards
        Wildcards of the job, with ``timestamp`` and ``datatype``.
    cal_catalog : ParsCatalog
        Catalog of the par files from calibration data.
    cal_tier : str
        Tier of the calibration par files.
    phy_catalog : ParsCatalog
        Catalog of the SiPM par files from physics data.
    phy_tier : str
        Tier of the SiPM par files.
    rule_name : str
        Config rule that builds the SiPM par files.

    Returns
    -------
    list
        Calibration par files, their overrides, then the SiPM par files.
    """
    return cal_catalog.get_par_file(
        config, wildcards.timestamp, cal_tier
    ) + get_phy_par_files(
        phy_catalog,
        config,
        wildcards.timestamp,
        wildcards.datatype,
        phy_tier,
        dataflow_configs_texdb,
        rule_name,
    )


def _make_input_pars_file(wildcards):
    """Get the par files of ``build_dsp``."""
    return _make_tier_input_pars_file(
        wildcards,
        dsp_par_catalog,
        "dsp",
        phy_dsp_par_catalog,
        "dsp",
        "par_dsp_spms_templates",
    )


def _make_hit_input_pars_file(wildcards):
    """Get the par files of ``build_hit``."""
    return _make_tier_input_pars_file(
        wildcards,
        hit_par_catalog,
        "hit",
        phy_hit_par_catalog,
        "hit",
        "par_hit_spms_calibration",
    )


def _make_psp_input_pars_file(wildcards):
    """Get the par files of ``build_psp``, with the SiPM templates of dsp."""
    return _make_tier_input_pars_file(
        wildcards,
        psp_par_catalog,
        "psp",
        phy_dsp_par_catalog,
        "dsp",
        "par_dsp_spms_templates",
    )


def _make_pht_input_pars_file(wildcards):
    """Get the par files of ``build_pht``."""
    return _make_tier_input_pars_file(
        wildcards,
        pht_par_catalog,
        "pht",
        phy_pht_par_catalog,
        "pht",
        "par_hit_spms_calibration",
    )


def check_filelist_length(wildcards, wildcard_overrides):
    wildcards = AttrsDict(dict(wildcards))
    for key, value in wildcard_overrides.items():
        wildcards[key] = value
    return get_filelist_full_wildcards(
        wildcards,
        config,
        get_pattern_tier(config, "raw", check_in_cycle=False),
        "raw",
        ignore_keys_file=Path(det_status) / "ignored_daq_cycles.yaml",
        analysis_runs_file=Path(det_status) / "runlists.yaml",
    )


def get_config_files(config_db, timestamp, datatype, channel, rule_name, field):
    if isinstance(config_db, (str, Path)):
        config_db = TextDB(config_db, lazy=True)
    rule_dict = config_db.valid_for(timestamp, system=datatype)["snakemake_rules"][
        rule_name
    ]["inputs"][field]
    if channel in rule_dict:
        return ro(rule_dict[channel])
    elif "__default__" in rule_dict:
        return ro(rule_dict["__default__"])
    else:
        raise ValueError(f"{channel} not in config")


def get_log_config(config_db, timestamp, datatype, rule_name):
    if isinstance(config_db, (str, Path)):
        config_db = TextDB(config_db, lazy=True)
    return ancient(
        ro(
            config_db.valid_for(timestamp, system=datatype)["snakemake_rules"][
                rule_name
            ]["options"]["logging"]
        )
    )
