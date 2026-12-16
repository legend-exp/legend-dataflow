"""DSP parameter generation for SiPM data"""

from pathlib import Path

from legenddataflow.methods import patterns as patt
from legenddataflow.methods.paths import config_path
from legenddataflowscripts.workflow import execenv_pyexe
from legenddataflow.scripts.flow.build_chanlist import get_chanlist


rule build_pars_dsp_tau_spms:
    input:
        raw_file=get_pattern_tier(config, "raw", check_in_cycle=False),
        pardb=lambda wildcards: get_input_par_file(
            config, wildcards=wildcards, tier="dsp", allow_none=True
        ),
    output:
        patt.get_pattern_pars(config, "dsp", name="spms", datatype="{datatype}"),
    log:
        patt.get_pattern_log(config, "pars_spms", time),
    benchmark:
        patt.get_pattern_benchmark(config, "pars_spms", time)
    wildcard_constraints:
        datatype=r"\b(?!cal\b|xtc\b)\w+\b",
    group:
        "par-dsp"
    params:
        timestamp="{timestamp}",
        datatype="{datatype}",
        channels=lambda wildcards: get_chanlist(
            wildcards.timestamp,
            wildcards.datatype,
            det_status_textdb,
            channelmap_textdb,
            system="spms",
        ),
        raw_table_names=lambda wildcards: [
            get_table_name(
                channelmap_textdb,
                config,
                wildcards.datatype,
                wildcards.timestamp,
                channel,
                "raw",
            )
            for channel in get_chanlist(
                wildcards.timestamp,
                wildcards.datatype,
                det_status_textdb,
                channelmap_textdb,
                system="spms",
            )
        ],
        configs=ro(config_path(config)),
    shell:
        f'{execenv_pyexe(config, "par-spms-dsp-trg-thr-multi")} '
        "--config-path {params.configs} "
        "--raw-file {input.raw_file} "
        "--dsp-db {input.pardb} "
        "--datatype {params.datatype} "
        "--timestamp {params.timestamp} "
        "--sipm-names {params.channels} "
        "--raw-table-names {params.raw_table_names} "
        "--output-file {output} "
        "--logfile {log} "


rule build_pars_dsp_spms_templates:
    input:
        raw_files=os.path.join(
            filelist_path(config), "all-{experiment}-{period}-{run}-phy-raw.filelist"
        ),
        tcm_files=os.path.join(
            filelist_path(config), "all-{experiment}-{period}-{run}-phy-tcm.filelist"
        ),
    output:
        dsp_pars=temp(get_pattern_pars_tmp_channel(config, "dsp", datatype="phy")),
        template_file=temp(
            get_pattern_pars_tmp_channel(
                config, "dsp", extension="lh5", datatype="phy"
            )
        ),
        plots=temp(get_pattern_plts_tmp_channel(config, "dsp", datatype="phy")),
    log:
        get_pattern_log_channel(config, "pars_dsp_spms_templates", time, datatype="phy"),
    wildcard_constraints:
        channel=r"S\d{3}",
    group:
        "par-dsp-spms"
    resources:
        runtime=300,
    params:
        config_file=lambda wildcards: get_config_files(
            dataflow_configs_texdb,
            wildcards.timestamp,
            "phy",
            wildcards.channel,
            "par_dsp_spms_templates",
            "settings",
        ),
        processing_chain=lambda wildcards: get_config_files(
            dataflow_configs_texdb,
            wildcards.timestamp,
            "phy",
            wildcards.channel,
            "par_dsp_spms_templates",
            "processing_chain",
        ),
        selection_chain=lambda wildcards: get_config_files(
            dataflow_configs_texdb,
            wildcards.timestamp,
            "phy",
            wildcards.channel,
            "par_dsp_spms_templates",
            "selection_chain",
        ),
        log_config=lambda wildcards: get_log_config(
            dataflow_configs_texdb,
            wildcards.timestamp,
            "phy",
            "par_dsp_spms_templates",
        ),
        raw_table_name=lambda wildcards: get_table_name(
            channelmap_textdb,
            config,
            "phy",
            wildcards.timestamp,
            wildcards.channel,
            "raw",
        ),
        channel="{channel}",
    shell:
        execenv_pyexe(config, "par-spms-dsp-templates") + "--log {log} "
        "--log-config {params.log_config} "
        "--template-config {params.config_file} "
        "--processing-chain {params.processing_chain} "
        "--selection-chain {params.selection_chain} "
        "--table-name {params.raw_table_name} "
        "--channel {params.channel} "
        "--raw-files {input.raw_files} "
        "--tcm-files {input.tcm_files} "
        "--template-output {output.template_file} "
        "--plot-path {output.plots} "
        "--par-output {output.dsp_pars}"


rule build_plts_dsp_spms:
    input:
        lambda wildcards: get_plt_chanlist(
            config,
            f"all-{wildcards.experiment}-{wildcards.period}-{wildcards.run}-phy-{wildcards.timestamp}-channels",
            "dsp",
            det_status_textdb,
            channelmap_textdb,
            system="spms",
            datatype="phy",
        ),
    output:
        patterns.get_pattern_plts(config, "dsp", datatype="phy"),
    group:
        "merge-spms-dsp"
    shell:
        execenv_pyexe(config, "merge-channels") + "--input {input} "
        "--output {output} "


rule build_pars_dsp_spms_db:
    input:
        lambda wildcards: get_par_chanlist(
            config,
            f"all-{wildcards.experiment}-{wildcards.period}-{wildcards.run}-phy-{wildcards.timestamp}-channels",
            "dsp",
            det_status_textdb,
            channelmap_textdb,
            system="spms",
            datatype="phy",
        ),
    output:
        temp(
            patterns.get_pattern_pars_tmp(
                config,
                "dsp",
                datatype="phy",
            )
        ),
    group:
        f"merge-spms-dsp"
    shell:
        execenv_pyexe(config, "merge-channels") + "--input {input} "
        "--output {output} "


rule build_pars_dsp_spms:
    input:
        in_files=lambda wildcards: get_par_chanlist(
            config,
            f"all-{wildcards.experiment}-{wildcards.period}-{wildcards.run}-phy-{wildcards.timestamp}-channels",
            "dsp",
            det_status_textdb,
            channelmap_textdb,
            system="spms",
            extension="lh5",
            datatype="phy",
        ),
        in_db=(
            patterns.get_pattern_pars_tmp(
                config,
                "dsp",
                datatype="phy",
            )
        ),
        plts=patterns.get_pattern_plts(config, "dsp", datatype="phy"),
    output:
        out_file=patterns.get_pattern_pars(
            config,
            "dsp",
            datatype="phy",
            extension="lh5",
            check_in_cycle=check_in_cycle,
        ),
        out_db=(
            patterns.get_pattern_pars(
                config, "dsp", datatype="phy", check_in_cycle=check_in_cycle
            )
        ),
    group:
        f"merge-spms-dsp"
    run:
        shell_string = (
            execenv_pyexe(config, "merge-channels") + "--output {output.out_file} "
            "--input {input.in_files} "
        )
        shell_string += "--in-db {input.in_db} " "--out-db {output.out_db} "
        shell(shell_string)
