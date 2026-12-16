"""
This module uses the time validity resolving in calibcatalog
to determine the par and par overwrite for a particular timestamp
"""

from __future__ import annotations

from pathlib import Path

from dbetto.catalog import Catalog

from .catalog_cache import cached_catalog_read
from .FileKey import ProcessingFileKey

# from .patterns import
from .paths import get_pars_path, par_overwrite_path, pars_path


class ParsCatalog(Catalog):
    @staticmethod
    def match_pars_files(filelist1: list, filelist2: list) -> tuple[list, list]:
        """
        Takes 2 filelists and matches the files based on the processing step and datatype
        If the processing step and datatype are the same, the file in filelist1
        is replaced by the file in filelist2

        Parameters
        ----------

        filelist1 : list
            List of files to be overridden
        filelist2 : list
            List of files to override with

        Returns
        -------

        filelist : list
            List of files
        """
        if filelist2 is None or len(filelist2) == 0:
            return filelist1 if filelist1 is not None else []
        if filelist1 is None or len(filelist1) == 0:
            return filelist2 if filelist2 is not None else []
        for file2 in filelist2:
            fk2 = ProcessingFileKey.get_filekey_from_pattern(file2)
            for j, file1 in enumerate(filelist1):
                fk1 = ProcessingFileKey.get_filekey_from_pattern(file1)
                if (
                    fk1.processing_step == fk2.processing_step
                    and fk1.datatype == fk2.datatype
                ):
                    filelist1[j] = file2
                    if len(filelist2) > 1:
                        filelist2.remove(file2)
                    else:
                        filelist2 = []
        return filelist1

    def get_par_file(
        self,
        setup: dict,
        timestamp: str,
        tier: str,
        include_override=True,
        from_validity_file=True,
    ) -> list:
        """
        Takes the par file and par overwrite file for a particular timestamp
        combines the two lists, applying the overwrite files to the par files
        return the list of par files

        Parameters
        ----------
        setup : dict
            Setup dictionary of paths
        timestamp : str
            Timestamp
        tier : str
            Tier of the processing step
        include_override : bool, optional
            If ``False``, no par-overwrite files are added and the overwrite
            validity file is not needed. Default ``True``.
        from_validity_file : bool, optional
            If ``True`` and the par files of ``tier`` are taken from another
            production, they are looked up in that production's
            ``validity.yaml``. If ``False``, they always come from this
            catalog, for catalogs that are not written to ``validity.yaml``.
            Default ``True``.

        Returns
        -------
        list
            List of par files
        """
        allow_none = setup.get("allow_none_par", False)
        if from_validity_file and pars_path(setup) not in get_pars_path(setup, tier):
            par_file = Path(get_pars_path(setup, tier)) / "validity.yaml"
            if not par_file.is_file():
                msg = f"validity file {par_file} for tier {tier!r} does not exist"
                raise FileNotFoundError(msg)
            catalog = cached_catalog_read(par_file)
            pars_files = catalog.valid_for(timestamp, allow_none=allow_none)
        else:
            pars_files = self.valid_for(timestamp, allow_none=allow_none)
        if pars_files is None:
            pars_files = []

        if include_override:
            par_overwrite_file = (
                Path(par_overwrite_path(setup)) / tier / "validity.yaml"
            )
            if not par_overwrite_file.is_file():
                msg = (
                    f"par-overwrite validity file {par_overwrite_file} for tier "
                    f"{tier!r} does not exist"
                )
                raise FileNotFoundError(msg)
            overwrite_catalog = cached_catalog_read(par_overwrite_file)
            pars_files_overwrite = overwrite_catalog.valid_for(
                timestamp, allow_none=allow_none
            )
        else:
            pars_files_overwrite = []
        if pars_files_overwrite is None:
            pars_files_overwrite = []

        pars_files = [Path(get_pars_path(setup, tier)) / file for file in pars_files]
        pars_files_overwrite = [
            Path(par_overwrite_path(setup)) / tier / file
            for file in pars_files_overwrite
        ]
        pars_files += pars_files_overwrite
        return pars_files


def get_phy_par_files(
    phy_catalog: ParsCatalog,
    setup: dict,
    timestamp: str,
    datatype: str,
    tier: str,
    config_db: Catalog,
    rule_name: str,
) -> list:
    """
    Get the par files built from physics data, if the config builds them.

    Parameters
    ----------
    phy_catalog : ParsCatalog
        Catalog of the par files built from physics data.
    setup : dict
        Setup dictionary of paths.
    timestamp : str
        Timestamp of the data file.
    datatype : str
        Data type of the data file.
    tier : str
        Tier of the par files.
    config_db : Catalog
        Dataflow config database pre-compiled with
        :func:`legenddataflowscripts.workflow.pre_compile_catalog`, whose
        entries are the merged config dictionaries.
    rule_name : str
        Config rule that builds the par files.

    Returns
    -------
    list
        Par files of ``tier`` from ``phy_catalog``, without overrides. Empty
        for calibration-like data types, and when the config valid at
        ``timestamp`` has no ``rule_name`` rule.
    """
    if datatype in ("cal", "xtc", "fft", "pzc", "bkg", "pul"):
        return []
    if rule_name not in config_db.valid_for(timestamp, datatype)["snakemake_rules"]:
        return []
    return phy_catalog.get_par_file(
        setup, timestamp, tier, include_override=False, from_validity_file=False
    )
