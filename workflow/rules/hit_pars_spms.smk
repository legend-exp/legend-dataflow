"""HIT parameter generation for SiPM data"""

from pathlib import Path

from legenddataflow.methods import patterns as patt
from legenddataflow.methods.paths import config_path
from legenddataflowscripts.workflow import execenv_pyexe, set_last_rule_name
from legenddataflow.scripts.flow.build_chanlist import get_chanlist


def build_spms_calibration_rules(tier, intier):
    """
    Add the rules that build the SiPM pe calibration of a tier from physics data.

    Parameters
    ----------
    tier : str
        Tier of the par files, ``hit`` or ``pht``.
    intier : str
        Tier of the input data files, ``dsp`` or ``psp``.
    """

    rule:
        input:
            dsp_files=os.path.join(
                filelist_path(config),
                "all-{experiment}-{period}-{run}-phy-" + f"{intier}.filelist",
            ),
            tcm_files=os.path.join(
                filelist_path(config),
                "all-{experiment}-{period}-{run}-phy-tcm.filelist",
            ),
            raw_files=os.path.join(
                filelist_path(config),
                "all-{experiment}-{period}-{run}-phy-raw.filelist",
            ),
        output:
            hit_pars=temp(get_pattern_pars_tmp_channel(config, tier, datatype="phy")),
            plots=temp(get_pattern_plts_tmp_channel(config, tier, datatype="phy")),
        log:
            get_pattern_log_channel(
                config, f"pars_{tier}_spms_calibration", time, datatype="phy"
            ),
        wildcard_constraints:
            channel=r"S\d{3}",
        group:
            f"par-{tier}-spms"
        resources:
            runtime=300,
        params:
            config_file=lambda wildcards: get_config_files(
                dataflow_configs_texdb,
                wildcards.timestamp,
                "phy",
                wildcards.channel,
                "par_hit_spms_calibration",
                "config",
            ),
            log_config=lambda wildcards: get_log_config(
                dataflow_configs_texdb,
                wildcards.timestamp,
                "phy",
                "par_hit_spms_calibration",
            ),
            dsp_table_name=lambda wildcards: get_table_name(
                channelmap_textdb,
                config,
                "phy",
                wildcards.timestamp,
                wildcards.channel,
                intier,
            ),
            channel="{channel}",
        shell:
            execenv_pyexe(config, "par-spms-hit-calibration") + "--log {log} "
            "--log-config {params.log_config} "
            "--cal-config {params.config_file} "
            "--table-name {params.dsp_table_name} "
            "--channel {params.channel} "
            "--dsp-files {input.dsp_files} "
            "--tcm-files {input.tcm_files} "
            "--pulser-files {input.raw_files} "
            "--plot-path {output.plots} "
            "--par-output {output.hit_pars}"

    set_last_rule_name(workflow, f"build_pars_{tier}_spms_calibration")

    rule:
        input:
            lambda wildcards: get_plt_chanlist(
                config,
                f"all-{wildcards.experiment}-{wildcards.period}-{wildcards.run}-phy-{wildcards.timestamp}-channels",
                tier,
                det_status_textdb,
                channelmap_textdb,
                system="spms",
                datatype="phy",
            ),
        output:
            patterns.get_pattern_plts(config, tier, datatype="phy"),
        group:
            f"merge-spms-{tier}"
        shell:
            execenv_pyexe(config, "merge-channels") + "--input {input} "
            "--output {output} "

    set_last_rule_name(workflow, f"build_plts_{tier}_spms")

    rule:
        input:
            infiles=lambda wildcards: get_par_chanlist(
                config,
                f"all-{wildcards.experiment}-{wildcards.period}-{wildcards.run}-phy-{wildcards.timestamp}-channels",
                tier,
                det_status_textdb,
                channelmap_textdb,
                system="spms",
                datatype="phy",
            ),
            plts=patterns.get_pattern_plts(config, tier, datatype="phy"),
        output:
            patterns.get_pattern_pars(
                config,
                tier,
                datatype="phy",
                check_in_cycle=check_in_cycle,
            ),
        group:
            f"merge-spms-{tier}"
        shell:
            execenv_pyexe(config, "merge-channels") + "--input {input.infiles} "
            "--output {output} "

    set_last_rule_name(workflow, f"build_pars_{tier}_spms")


build_spms_calibration_rules("hit", "dsp")
