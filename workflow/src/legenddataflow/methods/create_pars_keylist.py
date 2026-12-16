"""
This module creates the validity files used for determining the time validity of data
"""

from __future__ import annotations

import logging
from collections import Counter
from pathlib import Path

import numpy as np
from dbetto import Props, time

from .catalog_cache import cached_catalog_read
from .FileKey import FileKey, ProcessingFileKey, compile_filepattern_regex
from .pars_loading import ParsCatalog
from .patterns import par_validity_pattern

log = logging.getLogger(__name__)

# keylists gathered by get_par_catalog, shared between the per-tier catalog
# builds (dsp/hit/psp/pht all glob the same raw tier); cached lists must not
# be mutated
_keylist_cache: dict[tuple, list] = {}


class ParsKeyResolve(ParsCatalog):
    @staticmethod
    def match_keys(key1, key2):
        if (
            key1.experiment == key2.experiment
            and key1.period == key2.period
            and key1.run == key2.run
            and key1.datatype == key2.datatype
        ):
            if key1.get_unix_timestamp() < key2.get_unix_timestamp():
                return key1
            return key2
        return key2

    @classmethod
    def entry_from_filekey(cls, filekey, name_dict):
        return cls.Entry(
            time.unix_time(filekey.timestamp),
            filekey.get_path_from_filekey(
                par_validity_pattern(), processing_step=name_dict, ext="yaml"
            ),
        )

    @staticmethod
    def drop_short_runs(keys, min_file_num):
        """
        Remove the keys of runs that have too few files.

        Parameters
        ----------
        keys : list of FileKey
            File keys sorted by timestamp.
        min_file_num : int
            Runs with fewer files than this are removed. The first run of
            each period is always kept, so that data at the start of a period
            never takes its par files from an earlier period.

        Returns
        -------
        list of FileKey
            The remaining keys, in input order.
        """
        run_sizes = Counter(
            (key.experiment, key.period, key.run, key.datatype) for key in set(keys)
        )
        first_runs = {}
        for key in keys:
            first_runs.setdefault((key.experiment, key.period, key.datatype), key.run)
        return [
            key
            for key in keys
            if run_sizes[(key.experiment, key.period, key.run, key.datatype)]
            >= min_file_num
            or first_runs[(key.experiment, key.period, key.datatype)] == key.run
        ]

    @staticmethod
    def generate_par_keylist(keys, min_file_num=None):
        """
        Reduce file keys to the keys that start a new par file validity.

        Parameters
        ----------
        keys : list of FileKey
            File keys of the data files.
        min_file_num : int, optional
            If given, runs with fewer files than this get no key of their own
            and use the par files of the run before, see
            :meth:`drop_short_runs`.

        Returns
        -------
        list of FileKey
            The earliest key each time the run or data type changes, sorted by
            timestamp.
        """
        keys = sorted(keys, key=FileKey.get_unix_timestamp)
        if min_file_num is not None:
            keys = ParsKeyResolve.drop_short_runs(keys, min_file_num)
        keylist = []
        keylist.append(keys[0])
        for key in keys[1:]:
            matched_key = ParsKeyResolve.match_keys(keylist[-1], key)
            if matched_key not in keylist:
                keylist.append(matched_key)
            else:
                pass
        return keylist

    @staticmethod
    def match_entries(entry1, entry2):
        datatype2 = ProcessingFileKey.get_filekey_from_filename(
            Path(entry2.file[0]).name
        ).datatype
        for entry in entry1.file:
            if (
                ProcessingFileKey.get_filekey_from_filename(Path(entry).name).datatype
                == datatype2
            ):
                pass
            else:
                entry2.file.append(entry)

    @staticmethod
    def match_all_entries(entrylist, name_dict):
        out_list = []
        out_list.append(ParsKeyResolve.entry_from_filekey(entrylist[0], name_dict))
        for entry in entrylist[1:]:
            new_entry = ParsKeyResolve.entry_from_filekey(entry, name_dict)
            ParsKeyResolve.match_entries(out_list[-1], new_entry)
            out_list.append(new_entry)
        return out_list

    @staticmethod
    def get_keys(keypart, search_pattern, ignore_keys=None):
        d = FileKey.parse_keypart(keypart)
        if Path(search_pattern).suffix == ".*":
            search_pattern = Path(search_pattern).with_suffix(".{ext}")
            wildcard_dict = dict(ext="*", **d._asdict())
        else:
            wildcard_dict = d._asdict()

        tier_pattern_rx = compile_filepattern_regex(str(search_pattern))
        key = FileKey.get_filekey_from_pattern(search_pattern, search_pattern)
        fn_glob_pattern = key.get_path_from_filekey(search_pattern, **wildcard_dict)[0]
        p = Path(fn_glob_pattern)
        parts = p.parts[p.is_absolute() :]
        files = Path(p.root).glob(str(Path(*parts)))
        keys = []
        for f in files:
            m = tier_pattern_rx.match(str(f))
            if m is not None:
                d = m.groupdict()
                if "ext" in d:
                    d.pop("ext")
                key = FileKey(**d)
                if ignore_keys is None:
                    keys.append(key)
                if ignore_keys is not None and key.name not in ignore_keys:
                    keys.append(key)
        return keys

    @classmethod
    def apply_run_override(cls, hit_par_catalog, name_dict, run_overwrite_validity):
        run_overwrite_catalog = cached_catalog_read(run_overwrite_validity)

        if "all" not in run_overwrite_catalog.entries:
            msg = (
                f"run-override validity file {run_overwrite_validity} has no "
                "'all' system entry"
            )
            raise ValueError(msg)
        if "all" not in hit_par_catalog.entries:
            msg = "par catalog passed to apply_run_override has no 'all' system entry"
            raise ValueError(msg)

        for i, entry in enumerate(run_overwrite_catalog.entries["all"]):
            if len(entry.file) != 0:
                # check if common timestamp and remove old if this is the case
                if entry.valid_from in np.array(
                    [h.valid_from for h in hit_par_catalog.entries["all"]]
                ):
                    place = np.where(
                        entry.valid_from
                        == np.array(
                            [h.valid_from for h in hit_par_catalog.entries["all"]]
                        )
                    )[0][0]
                    hit_par_catalog.entries["all"].pop(place)

                # append override entry to dict
                hit_par_catalog.entries["all"].append(
                    ParsKeyResolve.Entry(
                        entry.valid_from,
                        FileKey.from_string(entry.file[0]).get_path_from_filekey(
                            par_validity_pattern(),
                            processing_step=name_dict,
                            ext="yaml",
                        ),
                    )
                )

                # look for bisections i.e. if run override covers multiple runs
                valid_froms = np.array(
                    [h.valid_from for h in hit_par_catalog.entries["all"]]
                )
                if i != len(run_overwrite_catalog.entries["all"]) - 1:
                    next_timestamp = run_overwrite_catalog.entries["all"][
                        i + 1
                    ].valid_from
                    bisections = np.where(
                        (valid_froms > entry.valid_from)
                        & (valid_froms < next_timestamp)
                    )[0]
                    if len(bisections) != 0:
                        for b in bisections[::-1]:
                            hit_par_catalog.entries["all"].pop(b)

        sorted_catalog = sorted(
            hit_par_catalog.entries["all"], key=lambda x: x.valid_from
        )

        # remove nextdoor entries with same file
        pops = []
        for i, _entry in enumerate(sorted_catalog[:-1]):
            if sorted_catalog[i].file == sorted_catalog[i + 1].file:
                pops.append(i + 1)
        for p in pops[::-1]:
            sorted_catalog.pop(p)

        return cls({"all": sorted_catalog})

    @classmethod
    def get_par_catalog(
        cls,
        keypart,
        search_patterns,
        name_dict,
        run_overwrite_validity=None,
        ignore_keys_file=None,
        min_file_num=None,
    ):
        if isinstance(keypart, str):
            keypart = [keypart]
        if isinstance(search_patterns, str | Path):
            search_patterns = [search_patterns]

        if ignore_keys_file is not None:
            ignore_keys = Props.read_from(ignore_keys_file)
            ignore_keys = ignore_keys["unprocessable"] + ignore_keys["removed"]
        else:
            ignore_keys = None

        cache_key = (
            tuple(keypart),
            tuple(str(p) for p in search_patterns),
            tuple(ignore_keys) if ignore_keys is not None else None,
        )
        keylist = _keylist_cache.get(cache_key)
        if keylist is None:
            keylist = []
            for search_pattern in search_patterns:
                for keypar in keypart:
                    keylist += ParsKeyResolve.get_keys(
                        keypar, search_pattern, ignore_keys
                    )
            _keylist_cache[cache_key] = keylist

        if len(keylist) != 0:
            keys = sorted(keylist, key=FileKey.get_unix_timestamp)
            keylist = ParsKeyResolve.generate_par_keylist(keys, min_file_num)
            entrylist = ParsKeyResolve.match_all_entries(keylist, name_dict)
            if run_overwrite_validity is not None:
                return ParsKeyResolve.apply_run_override(
                    cls({"all": entrylist}), name_dict, run_overwrite_validity
                )
            return cls({"all": entrylist})

        msg = (
            f"pars catalog: no keys found matching {keypart} for "
            f"files {search_patterns} with names {name_dict}"
        )
        log.warning(msg)
        entrylist = []
        return cls({"all": entrylist})
