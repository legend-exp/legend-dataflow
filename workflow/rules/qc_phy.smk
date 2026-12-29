"""
Helper rule for building qc using physics data where fft data is not available
"""

from legenddataflow.methods import ParsKeyResolve, ParsCatalog
from legenddataflow.methods.paths import filelist_path, config_path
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
from legenddataflow.scripts.flow.build_chanlist import (
    get_par_chanlist,
    get_plt_chanlist,
)

intier = config.get("pht_intier", "psp")

qc_pht_rules = {}
for key, dataset in part.datasets.items():
    for partition in dataset.keys():

        rule:
            input:
                phy_files=part.get_filelists(partition, key, intier, datatype="phy"),
            output:
                hit_pars=[
                    temp(file)
                    for file in part.get_par_files(
                        pht_par_catalog,
                        partition,
                        key,
                        tier="pht",
                        name="qcphy",
                    )
                ],
                plot_file=[
                    temp(file)
                    for file in part.get_plt_files(
                        pht_par_catalog,
                        partition,
                        key,
                        tier="pht",
                        name="qcphy",
                    )
                ],
            log:
                part.get_log_file(
                    pht_par_catalog,
                    partition,
                    key,
                    "pht",
                    time,
                    name="par_pht_qc_phy",
                ),
            wildcard_constraints:
                channel=part.get_wildcard_constraints(partition, key),
            group:
                "par-pht"
            resources:
                mem_swap=len(part.get_filelists(partition, key, intier)) * 20,
                runtime=300,
            params:
                datatype="cal",
                channel="{channel}" if key == "default" else key,
                timestamp=part.get_timestamp(
                    pht_par_catalog, partition, key, tier="pht"
                ),
                configs=ro(config_path(config)),
                dsp_table_name=lambda wildcards: get_table_name(
                    channelmap_textdb,
                    config,
                    "cal",
                    wildcards.timestamp,
                    wildcards.channel,
                    intier,
                ),
                pulser_name="PULS01/dsp",
                baseline_name="BSLN01/dsp",
            shell:
                execenv_pyexe(config, "par-geds-pht-qc-phy") + "--log {log} "
                "--datatype {params.datatype} "
                "--timestamp {params.timestamp} "
                "--channel {params.channel} "
                "--configs {params.configs} "
                "--table-name {params.dsp_table_name} "
                "--plot-path {output.plot_file} "
                "--save-path {output.hit_pars} "
                "--phy-files {input.phy_files} "
                "--pulser-name {params.pulser_name} "
                "--baseline-name {params.baseline_name} "
                "--metadata {meta} "

        set_last_rule_name(workflow, f"{key}-{partition}-build_pht_qc_phy")
        if key in qc_pht_rules:
            qc_pht_rules[key].append(list(workflow.rules)[-1])
        else:
            qc_pht_rules[key] = [list(workflow.rules)[-1]]


rule build_pht_qc_phy:
    input:
        phy_files=(
            Path(filelist_path(config))
            / f"all-{{experiment}}-{{period}}-{{run}}-phy-{intier}.filelist",
        ),
    output:
        hit_pars=temp(get_pattern_pars_tmp_channel(config, "pht", "qcphy")),
        plot_file=temp(get_pattern_plts_tmp_channel(config, "pht", "qcphy")),
    log:
        get_pattern_log_channel(config, "pars_pht_qc_phy", time),
    group:
        "par-pht"
    resources:
        mem_swap=60,
        runtime=300,
    params:
        datatype="cal",
        channel="{channel}",
        timestamp="{timestamp}",
        configs=ro(config_path(config)),
        dsp_table_name=lambda wildcards: get_table_name(
            channelmap_textdb,
            config,
            "cal",
            wildcards.timestamp,
            wildcards.channel,
            intier,
        ),
        pulser_name="PULS01/dsp",
        baseline_name="BSLN01/dsp",
    shell:
        execenv_pyexe(config, "par-geds-pht-qc-phy") + "--log {log} "
        "--datatype {params.datatype} "
        "--timestamp {params.timestamp} "
        "--channel {params.channel} "
        "--configs {params.configs} "
        "--table-name {params.dsp_table_name} "
        "--plot-path {output.plot_file} "
        "--save-path {output.hit_pars} "
        "--phy-files {input.phy_files} "
        "--pulser-name {params.pulser_name} "
        "--baseline-name {params.baseline_name} "
        "--metadata {meta} "


fallback_qc_rule = list(workflow.rules)[-1]

rule_order_list = []
ordered = OrderedDict(qc_pht_rules)
if "default" in ordered:  # no HPGe partitions without cal raw files
    ordered.move_to_end("default")
for key, items in ordered.items():
    rule_order_list += [item.name for item in items]
rule_order_list.append(fallback_qc_rule.name)
workflow._ruleorder.add(*rule_order_list)  # [::-1]


rule build_plts_pht_phy:
    input:
        lambda wildcards: get_plt_chanlist(
            config,
            f"all-{wildcards.experiment}-{wildcards.period}-{wildcards.run}-cal-{wildcards.timestamp}-channels",
            "pht",
            det_status_textdb,
            channelmap_textdb,
            system="geds",
            name="qcphy",
        ),
    output:
        get_pattern_plts(config, "pht", "qc_phy"),
    log:
        str(get_pattern_log(config, "plts_pht_qc_phy_merge", time)).replace(
            "{datatype}", "phy"
        ),
    group:
        "merge-pht"
    shell:
        execenv_pyexe(config, "merge-channels") + "--input {input} "
        "--output {output} "


rule build_pars_pht_phy:
    input:
        infiles=lambda wildcards: get_par_chanlist(
            config,
            f"all-{wildcards.experiment}-{wildcards.period}-{wildcards.run}-cal-{wildcards.timestamp}-channels",
            "pht",
            det_status_textdb,
            channelmap_textdb,
            system="geds",
            name="qcphy",
        ),
        plts=get_pattern_plts(config, "pht", "qc_phy"),
    output:
        get_pattern_pars(config, "pht", name="qc_phy", check_in_cycle=check_in_cycle),
    log:
        str(get_pattern_log(config, "pars_pht_qc_phy_merge", time)).replace(
            "{datatype}", "phy"
        ),
    group:
        "merge-pht"
    shell:
        execenv_pyexe(config, "merge-channels") + "--input {input.infiles} "
        "--output {output} "
