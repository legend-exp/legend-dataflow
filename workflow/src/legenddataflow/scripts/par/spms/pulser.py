"""
Test-pulser events of a SiPM channel, found through the TCM.

Many SiPMs pick up the test pulser as about one isolated pulse per pulser
event, at an amplitude that depends on the SiPM. The TCM gives the row of
the pulser channel in each event, and the pulser signal decides, as for
``coincident.puls`` in the evt tier. TCM multiplicity cannot be used in phy
data, where every event holds all channels.
"""

from __future__ import annotations

import re
from pathlib import Path

import awkward as ak
import lh5
import numpy as np


def read_filelist(arg) -> list[str]:
    """
    File names from a ``.filelist`` file, or the given list, sorted.

    Parameters
    ----------
    arg : list of str
        One ``.filelist`` path, or file names.

    Returns
    -------
    list of str
        Sorted file names.
    """
    if len(arg) == 1 and arg[0].endswith(".filelist"):
        with Path(arg[0]).open() as f:
            arg = f.read().splitlines()
    return sorted(arg)


def file_key(file) -> str:
    """
    File key of a tier file: its file name before ``-tier``.

    Parameters
    ----------
    file : str
        Path of a tier file.

    Returns
    -------
    str
        File key, e.g. ``l200-p04-r000-phy-20230415T033517Z``.
    """
    return Path(file).name.split("-tier")[0]


def pulser_rows(table_name, files, tcm_files, pulser_files, settings):
    """
    Mask over the rows of ``table_name`` in ``files``, true for pulser events.

    Parameters
    ----------
    table_name : str
        Channel table, e.g. ``ch1052802/dsp`` or ``ch1052802/raw``.
    files : list of str
        Files holding ``table_name``.
    tcm_files : list of str
        TCM files, matched to ``files`` by file key.
    pulser_files : list of str
        Files holding ``settings["pulser_table"]``, matched the same way.
    settings : dict
        ``pulser_table``, ``pulser_field`` and ``pulser_min``: an event is a
        pulser event if ``pulser_field`` of the pulser channel is above
        ``pulser_min``.

    Returns
    -------
    numpy.ndarray
        Bool mask, one entry per row of ``table_name`` over all ``files``.

    Raises
    ------
    ValueError
        If a file has no TCM or pulser file, or the TCM rows of the pulser and
        the channel have different timestamps.
    """
    tcms = {file_key(f): f for f in tcm_files}
    pulsers = {file_key(f): f for f in pulser_files}
    rawid = int(re.search(r"\d+", table_name).group())
    p_table = settings["pulser_table"]
    p_rawid = int(re.search(r"\d+", p_table).group())
    masks = []
    for f in files:
        key = file_key(f)
        if key not in tcms or key not in pulsers:
            msg = f"no TCM or pulser file for {key}"
            raise ValueError(msg)
        tcm = lh5.read("hardware_tcm_1", tcms[key])
        keys, rows = tcm.table_key.view_as("ak"), tcm.row_in_table.view_as("ak")
        p_row = ak.to_numpy(ak.fill_none(ak.firsts(rows[keys == p_rawid]), -1))
        c_row = ak.to_numpy(ak.fill_none(ak.firsts(rows[keys == rawid]), -1))
        both = (p_row >= 0) & (c_row >= 0)
        puls = lh5.read(
            p_table, pulsers[key], field_mask=[settings["pulser_field"], "timestamp"]
        )
        ts = lh5.read(f"{table_name}/timestamp", f).nda
        if not np.allclose(
            puls["timestamp"].nda[p_row[both]], ts[c_row[both]], rtol=0, atol=1e-6
        ):
            msg = (
                f"{key}: TCM rows of {p_table} and {table_name} are not the same events"
            )
            raise ValueError(msg)
        mask = np.zeros(len(ts), dtype=bool)
        mask[c_row[both]] = (
            puls[settings["pulser_field"]].nda[p_row[both]] > settings["pulser_min"]
        )
        masks.append(mask)
    return np.concatenate(masks)
