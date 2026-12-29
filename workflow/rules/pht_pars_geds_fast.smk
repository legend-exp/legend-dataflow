"""
This file serves as an override for the normal pht pars building where all
the rules are done in one step to minimize i/o.
"""

from pathlib import Path
from legenddataflow.methods import ParsKeyResolve, ParsCatalog
from legenddataflow.methods.paths import filelist_path, config_path, metadata_path
from legenddataflow.methods.patterns import (
    get_pattern_pars_tmp_channel,
    get_pattern_plts_tmp_channel,
    get_pattern_log_channel,
    get_pattern_plts,
    get_pattern_tier,
    get_pattern_pars_tmp,
    get_pattern_log,
    get_pattern_pars,
)
from legenddataflowscripts.workflow import execenv_pyexe, set_last_rule_name

pht_fast_rules = {}
for key, dataset in part.datasets.items():
    for partition in dataset.keys():
        tstamp = part.get_timestamp(pht_par_catalog, partition, key, tier="pht")
        if tstamp == "20000101T000000Z":
            continue
        if key == "default":

            def dsp_table_name(wildcards, tstamp=tstamp):
                return get_table_name(
                    channelmap_textdb,
                    config,
                    "cal",
                    tstamp,
                    wildcards.channel,
                    "dsp",
                )

        else:
            dsp_table_name = get_table_name(
                channelmap_textdb,
                config,
                "cal",
                tstamp,
                key,
                "dsp",
            )

        rule:
            input:
                files=part.get_filelists(partition, key, intier),
                pulser_files=[
                    file.replace("par_pht", "par_tcm")
                    for file in part.get_par_files(
                        pht_par_catalog,
                        partition,
                        key,
                        tier="pht",
                        name="pulser_ids",
                    )
                ],
                ecal_file=part.get_par_files(
                    pht_par_catalog,
                    partition,
                    key,
                    tier="pht",
                    name="energy_cal",
                ),
                eres_file=part.get_par_files(
                    pht_par_catalog,
                    partition,
                    key,
                    tier="pht",
                    name="energy_cal_objects",
                    extension="pkl",
                ),
                inplots=part.get_plt_files(
                    pht_par_catalog,
                    partition,
                    key,
                    tier="pht",
                    name="energy_cal",
                ),
            output:
                hit_pars=[
                    temp(file)
                    for file in part.get_par_files(
                        pht_par_catalog,
                        partition,
                        key,
                        tier="pht",
                    )
                ],
                partcal_results=[
                    temp(file)
                    for file in part.get_par_files(
                        pht_par_catalog,
                        partition,
                        key,
                        tier="pht",
                        name="objects",
                        extension="pkl",
                    )
                ],
                plot_file=[
                    temp(file)
                    for file in part.get_plt_files(
                        pht_par_catalog,
                        partition,
                        key,
                        tier="pht",
                    )
                ],
            log:
                part.get_log_file(
                    pht_par_catalog,
                    partition,
                    key,
                    "pht",
                    time,
                    name="par_pht_fast",
                ),
            wildcard_constraints:
                channel=part.get_wildcard_constraints(partition, key),
            group:
                "par-pht"
            resources:
                mem_swap=len(part.get_filelists(partition, key, intier)) * 12,
                runtime=300,
            params:
                datatype="cal",
                channel="{channel}" if key == "default" else key,
                timestamp=part.get_timestamp(
                    pht_par_catalog, partition, key, tier="pht"
                ),
                dsp_table_name=dsp_table_name,
                configs=config_path(config),
                meta=metadata_path(config),
            shell:
                execenv_pyexe(config, "par-geds-pht-fast") + "--log {log} "
                "--configs {params.configs} "
                "--metadata {params.meta} "
                "--datatype {params.datatype} "
                "--timestamp {params.timestamp} "
                "--inplots {input.inplots} "
                "--channel {params.channel} "
                "--table-name {params.dsp_table_name} "
                "--fit-results {output.partcal_results} "
                "--eres-file {input.eres_file} "
                "--hit-pars {output.hit_pars} "
                "--plot-file {output.plot_file} "
                "--ecal-file {input.ecal_file} "
                "--pulser-files {input.pulser_files} "
                "--input-files {input.files}"

        set_last_rule_name(workflow, f"{key}-{partition}-par_pht_fast")
        slow_rule = workflow._rules[f"{key}-{partition}-build_pht_lq_calibration"]
        if key in pht_fast_rules:
            pht_fast_rules[key] += [list(workflow.rules)[-1], slow_rule]
        else:
            pht_fast_rules[key] = [list(workflow.rules)[-1], slow_rule]


# Merged energy and a/e supercalibrations to reduce number of rules as they have same inputs/outputs
# This rule builds the a/e calibration using the calibration dsp files for the whole partition
rule par_pht_fast:
    input:
        files=(
            Path(filelist_path(config))
            / f"all-{{experiment}}-{{period}}-{{run}}-cal-{intier}.filelist",
        ),
        pulser_files=get_pattern_pars_tmp_channel(config, "tcm", "pulser_ids"),
        ecal_file=get_pattern_pars_tmp_channel(config, "pht", "energy_cal"),
        eres_file=get_pattern_pars_tmp_channel(
            config, "pht", "energy_cal_objects", extension="pkl"
        ),
        inplots=get_pattern_plts_tmp_channel(config, "pht", "energy_cal"),
    output:
        hit_pars=temp(get_pattern_pars_tmp_channel(config, "pht")),
        partcal_results=temp(
            get_pattern_pars_tmp_channel(config, "pht", "objects", extension="pkl")
        ),
        plot_file=temp(get_pattern_plts_tmp_channel(config, "pht")),
    log:
        get_pattern_log_channel(config, "par_pht_fast", time),
    group:
        "par-pht"
    resources:
        mem_swap=50,
        runtime=300,
    params:
        datatype="cal",
        channel="{channel}",
        timestamp="{timestamp}",
        dsp_table_name=lambda wildcards: get_table_name(
            channelmap_textdb,
            config,
            "cal",
            wildcards.timestamp,
            wildcards.channel,
            "dsp",
        ),
        configs=config_path(config),
        meta=metadata_path(config),
    shell:
        execenv_pyexe(config, "par-geds-pht-fast") + "--log {log} "
        "--configs {params.configs} "
        "--metadata {params.meta} "
        "--datatype {params.datatype} "
        "--timestamp {params.timestamp} "
        "--channel {params.channel} "
        "--table-name {params.dsp_table_name} "
        "--inplots {input.inplots} "
        "--fit-results {output.partcal_results} "
        "--eres-file {input.eres_file} "
        "--hit-pars {output.hit_pars} "
        "--plot-file {output.plot_file} "
        "--ecal-file {input.ecal_file} "
        "--pulser-files {input.pulser_files} "
        "--input-files {input.files}"


fallback_pht_rule = list(workflow.rules)[-1]
slow_fallback = workflow._rules["build_pht_lq_calibration"]

rule_order_list = []
ordered = OrderedDict(pht_fast_rules)
if "default" in ordered:  # no HPGe partitions without cal raw files
    ordered.move_to_end("default")
for key, items in ordered.items():
    rule_order_list += [item.name for item in items]
rule_order_list.append(fallback_pht_rule.name)
rule_order_list.append(slow_fallback.name)
workflow._ruleorder.add(*rule_order_list)  # [::-1]
