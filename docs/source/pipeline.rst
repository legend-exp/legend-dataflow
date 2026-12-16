Pipeline Overview
=================

Introduction
------------

The legend-dataflow pipeline transforms raw digitiser data into physics-ready event
data through a sequence of processing stages called *tiers*. Each tier builds on the
previous one, progressively applying calibrations and higher-level reconstruction.

The pipeline has two interleaved tracks:

1. **Calibration parameter generation** – derives per-channel calibration parameters
   from dedicated calibration runs (``cal`` datatype). The SiPM parameters come from
   physics runs instead.
2. **Data processing** – applies those parameters to both calibration and physics data
   (``phy`` datatype).

For each tier, parameter generation must complete before the corresponding data
processing step. Parameters are stored in YAML files alongside validity windows that
record which runs they apply to.


Data Format
-----------

All tier data are stored in `LH5 <https://legend-pydataobj.readthedocs.io>`_ (LEGEND
HDF5) format. Within each file, data are organised by channel using the table naming
convention specified in ``table_format`` in the configuration, for example:

- ``ch{ch:07d}/raw`` – raw waveform data for channel ``ch``
- ``ch{ch:07d}/dsp`` – DSP-processed data for channel ``ch``
- ``{grp}/evt`` – event-level data for detector group ``grp``

File names follow the pattern::

   {experiment}-{period}-{run}-{datatype}-{timestamp}-tier_{tier}.lh5


File Key Structure
------------------

Files are identified by *file keys* composed of:

- **experiment** – the experiment name (e.g. ``l200``)
- **period** – data-taking period (e.g. ``p03``)
- **run** – run number within the period (e.g. ``r001``)
- **datatype** – ``cal`` (calibration) or ``phy`` (physics)
- **timestamp** – UTC timestamp of the DAQ cycle (``YYYYMMDDTHHMMSSZ`` format)

The Snakemake target label (e.g. ``all-l200-p03-r001-phy``) selects a set of file
keys via the runlist defined in the ``legend-datasets`` repository.


Calibration Groupings and Partitions
--------------------------------------

Some calibration parameters are more stable when derived from multiple runs together
rather than a single run. The *partition* concept groups runs that share the same
calibration parameters (e.g. because detector conditions were stable across those
runs).

Partition assignments are defined in ``cal_groupings.yaml`` in the ``legend-datasets``
repository and loaded by the ``CalGrouping`` class. Rules with ``part`` in their name
(e.g. ``psp``, ``pht``) operate at partition level.

For physics-like data, SiPM channels are the exception. In psp they take the pulse
templates of a physics run, the same file as in dsp. In pht they take a calibration
in photoelectrons (pe) built from the physics-run files of the tier set by
``pht_intier`` (see `PHT tier`_).


Processing Tiers
----------------

RAW tier
~~~~~~~~~

**Rule file:** ``rules/raw.smk``

Converts raw DAQ files to LH5 format:

- **ORCA format** (``build_raw_orca``) – decodes data from ORCA.
- **FCIO format** (``build_raw_fcio``) – decodes data from FLASHCAM
  used for some special data taking.
- **Blinding** (``build_raw_blind``) – removes events with any hit within 25keV of Qbb, it
  uses the daqenergy estimator to do this. The blinding is checked in each calibration using
  ``rules/blinding_check.smk`` to verify the parameters are still valid. If any channels fail the
  processing will stop until a new calibration is put in. The calibrations are all stored in
  ``legend-dataflow-overrides`` under ``raw``.

The helper rules in ``rules/blinding_calibration.smk`` can be used to derive all the
daqenergy calibration coefficients.

Each raw file preserves the waveform data and DAQ metadata for all channels recorded
in that DAQ cycle.

TCM tier
~~~~~~~~~

**Rule file:** ``rules/tcm.smk``

Builds the *Time Coincidence Map* (TCM), which provides cross-channel timing
alignment information. It also identifies pulser events (artificial periodic signals
injected for monitoring) via ``build_pulser_ids``, which are used to track detector
stability.

DSP tier
~~~~~~~~~

**Rule files:** ``rules/dsp.smk``, ``rules/dsp_pars_geds.smk``,
``rules/dsp_pars_spms.smk``

*Parameter generation* (per channel):

- **HPGe detectors** (from calibration data) – derives optimal digital filter
  parameters for energy reconstruction: pole-zero correction, energy filter shaping,
  charge trapping correction. Each channel is optimised independently.
- **SiPM detectors** (from physics data) – ``par-spms-dsp-templates`` builds pulse
  templates for each ``phy`` run. Several SiPMs share one DAQ channel, so a channel
  gets one template per pulse shape. The step reads the raw and TCM files of the run
  and leaves out the pulser events found through the TCM. It also sets the fit
  threshold. The older trigger-threshold rule ``build_pars_dsp_tau_spms``
  (``par-spms-dsp-trg-thr-multi``) is still in ``rules/dsp_pars_spms.smk``, but no
  other rule reads its output.

*Data processing:*

Applies the per-channel DSP parameters to all raw data, producing DSP-tier files
containing quantities such as:

- Uncalibrated energy estimates
- Baseline and pile-up flags
- Waveform shape parameters

The SiPM DSP fits every waveform with the templates of its channel (processors in
``scripts/par/spms/dsp/sipms_fit.py``) and gives the amplitude, start time and
template number of every pulse. Two more amplitudes are computed for each fitted
pulse: ``energy_hc`` (hypercurrent: the maximum of the smoothed current at the pulse
time) and ``energy_dplms`` (an optimal linear filter, DPLMS). The template step also
optimises their parameters. Data types other than ``cal``, ``xtc``, ``fft``, ``pzc``,
``bkg`` and ``pul`` take the SiPM template parameters of the latest ``phy`` run at
their timestamp, without overrides. This needs the SiPM rule in the dataflow config of
the data file, which the configs of p13 and later do not have (see
`Parameter Catalogs`_).

PSP tier
~~~~~~~~~

**Rule files:** ``rules/psp.smk``, ``rules/psp_pars_geds.smk``

The *Partition-level DSP* (PSP) tier re-derives DSP parameters by averaging over all
calibration runs within a partition. This improves parameter stability for detectors
with sufficient statistics across multiple runs. The averaged parameters are then
applied to data to produce PSP-tier files with the same structure as DSP.

SiPM channels are not averaged. Data types other than ``cal``, ``xtc``, ``fft``,
``pzc``, ``bkg`` and ``pul`` take the SiPM templates of the latest ``phy`` run at
their timestamp, without overrides. This needs the SiPM rule in the dataflow config of
the data file, which the configs of p13 and later do not have (see
`Parameter Catalogs`_). The templates come from the same par file as in dsp.

HIT tier
~~~~~~~~~

**Rule files:** ``rules/hit.smk``, ``rules/hit_pars_geds.smk``,
``rules/hit_pars_spms.smk``

*Parameter generation* (per-channel, from calibration data):

- **Energy calibration** – fits gamma-ray peaks to establish the conversion from ADC
  counts to energy in keV.
- **Pulse shape discrimination (PSD)** – derives parameters for separating signal-like
  events from backgrounds based on waveform shape.

*SiPM parameter generation* (per channel, from physics data):

- **pe calibration** (``par-spms-hit-calibration``) – calibrates each template of a
  channel in pe, from the 1 pe and 2 pe peaks of isolated pulses in one ``phy`` run.
  It also sets a threshold per template. Pulser events are left out through the TCM.

*Data processing:*

Applies calibration and PSD parameters, producing HIT-tier files with calibrated
energies and PSD quantities for each detector channel.

The SiPM pe calibration defines these hit fields:

.. list-table::
   :header-rows: 1

   * - Field
     - Content
   * - ``energy_in_pe_fit``, ``energy_in_pe_hc``, ``energy_in_pe_dplms``
     - Pulse amplitude in pe, from the DSP fields ``energy``, ``energy_hc`` and
       ``energy_dplms``
   * - ``is_valid_hit_fit``, ``is_valid_hit_hc``, ``is_valid_hit_dplms``
     - True if the pulse is above the threshold of its template
   * - ``energy_in_pe``, ``is_valid_hit``
     - Aliases of the fields of the first entry of ``energy_fields`` in the
       calibration config: the ``hc`` fields by default

The ``outputs`` list of the SiPM hit config chooses which fields are written. The
aliases keep the old SiPM field names, so the evt configs work unchanged. Data types
other than ``cal``, ``xtc``, ``fft``, ``pzc``, ``bkg`` and ``pul`` take the SiPM pe
calibration of the latest ``phy`` run at their timestamp, without overrides. This
needs the SiPM rule in the dataflow config of the data file, which the configs of p13
and later do not have (see `Parameter Catalogs`_).

PHT tier
~~~~~~~~~

**Rule files:** ``rules/pht.smk``, ``rules/pht_pars_geds.smk``,
``rules/pht_pars_geds_fast.smk``, ``rules/hit_pars_spms.smk``

The *Partition-level HIT* (PHT) tier is the most complex calibration stage. It derives
advanced analysis parameters at partition level:

- **Quality control** (``qc``) – channel-level data quality flags
- **Physics QC** (``qc_phy``) – event-level quality cuts for physics analysis
- **Partition energy calibration** (``ecal_part``) – refined energy calibration using
  the full partition statistics
- **A/E** (``aoe``) – calibration of A/E
- **Log-quality** (``lq``) – calibration of late charge (LQ)

A fast mode (``pht_pars_geds_fast.smk``) is available which streamlines these steps by
only loading the data in once.

*SiPM parameter generation* (per channel, from physics data):

- **pe calibration** – the same step and config (``par_hit_spms_calibration``) as in
  the HIT tier, run on the ``phy`` files of the tier set by ``pht_intier`` (default
  ``psp``). The function ``build_spms_calibration_rules`` in
  ``rules/hit_pars_spms.smk`` adds the rules ``build_pars_pht_spms_calibration``,
  ``build_plts_pht_spms`` and ``build_pars_pht_spms``.

Data types other than ``cal``, ``xtc``, ``fft``, ``pzc``, ``bkg`` and ``pul`` take the
SiPM pe calibration of the latest ``phy`` run at their timestamp, without overrides.
This needs the SiPM rule in the dataflow config of the data file, which the configs
of p13 and later do not have (see `Parameter Catalogs`_). The calibration reads the
``pht_intier`` files of the whole run. A pht target of a single physics file
therefore needs every psp file of its run (with the default ``pht_intier``) and
builds those that are missing.

ANN tier
~~~~~~~~~

**Rule file:** ``rules/ann.smk``

Applies artificial neural network (ANN) cuts to data from coaxial HPGe detectors.
As these detectors can't use the standard PSD parameters. The ANN
produces both run-level (``ann``) and partition-level (``pan``) outputs.

EVT tier
~~~~~~~~~

**Rule file:** ``rules/evt.smk``

Builds *event-level* data by combining information across all detector channels:

- **Cross-talk correction** – corrects for cross-talk between channels
- **Quality Cut Flags** – checks all waveforms are valid in an event
- **Liquid Argon Coincidence** – checks for coincident light in the LAr system

The EVT tier produces both run-level (``evt``) and partition-level (``pet``) outputs.

SKM tier
~~~~~~~~~

**Rule file:** ``rules/skm.smk``

The *skim* tier applies the final physics event selection, removing pulser and forced triggers and
keeping only events that pass all quality cuts. This produces compact files suitable for
physics analysis.


Parameter Catalogs
------------------

Calibration parameters are tracked through *parameter catalogs* – YAML files that
record which parameter set is valid for which time range. At the start of each
Snakemake run, validity catalog files are written to:

- ``{par_path}/dsp/validity.yaml``
- ``{par_path}/hit/validity.yaml``
- ``{par_path}/psp/validity.yaml``
- ``{par_path}/pht/validity.yaml``

These catalogs are used during data processing to look up the correct parameters for
each file's timestamp. The ``ParsKeyResolve`` class (in
``methods/create_pars_keylist.py``) and ``ParsCatalog`` class (in
``methods/pars_loading.py``) implement catalog resolution.

The SiPM parameters from ``phy`` data have their own run-level catalogs:

- ``phy_dsp_par_catalog`` (``rules/dsp.smk``): the SiPM templates, read by dsp and psp;
- ``phy_hit_par_catalog`` (``rules/hit.smk``): the SiPM pe calibration, read by hit;
- ``phy_pht_par_catalog`` (``rules/pht.smk``): the SiPM pe calibration, read by pht.

The three catalogs work the same way:

- They use ``min_file_num=10``: a ``phy`` run with fewer than 10 files (about 10 h)
  gets no entry and uses the parameters of the run before. The first run of each period
  always gets its own entry.
- A run that resumes after another run gets a second entry, from its first file
  after the break.
- They are not written to ``{par_path}/{tier}/validity.yaml``. The cycle's own
  catalogs choose the SiPM par file, also when the tier's par path points to another
  production. The file is then looked for in that par path: ``par_dsp`` for dsp and
  psp, ``par_hit`` for hit, ``par_pht`` for pht. Snakemake builds par files only
  inside the cycle. So a cycle that rebuilds psp files of physics data while
  ``par_dsp`` points at another production stops with a missing-input error, unless
  that production holds the same SiPM par files. The same holds for pht and
  ``par_pht``.

A tier build reads the calibration par files, then their overrides, then the SiPM par
file of the physics run. A later file overrides values from an earlier one.

A tier build reads the SiPM par file only when two conditions hold
(``get_phy_par_files`` in ``methods/pars_loading.py``):

- the data type is not ``cal``, ``xtc``, ``fft``, ``pzc``, ``bkg`` or ``pul``
  (physics data here includes ``ssc``, ``lac`` and the other special runs);
- the dataflow config of the data file, for its data type at its timestamp, has the
  rule that builds the par file: ``par_dsp_spms_templates`` for dsp and psp,
  ``par_hit_spms_calibration`` for hit and pht.

The dataflow configs of p13 and later have neither rule, so these periods are
processed as before the SiPM template fit.

The config check above reads the config at the timestamp of the data file. The rules
that build the SiPM par files read the ``phy`` config at the timestamp of the catalog
entry. Switch the SiPM rules on or off only at a period boundary: the first run of
each period always has its own entry, so the two configs then agree. One case
remains. A physics-like file (e.g. ``ssc``) that comes before the first ``phy`` file
of its period, or lies in a period without ``phy`` files, takes the entry of an
earlier period. If the SiPM rules were switched on at that boundary, its build stops
on a config without the rule.


Channel Merging
---------------

**Rule file:** ``rules/channel_merge.smk``

After per-channel parameter generation, individual channel parameter files and
diagnostic plots are merged into single combined files per tier. This simplifies
downstream handling and allows the full detector array's parameters to be reviewed
in one place.


Blinding
--------

**Rule files:** ``rules/blinding_calibration.smk``, ``rules/blinding_check.smk``

To prevent analysis bias, events in the ``0νββ`` signal region of interest are
energy-blinded before physics analysis. The blinding procedure:


1. Validates the curve (``blinding_check.smk``)
2. Remove all events within 25 keV of Qbb for ``phy`` data (``raw.smk``)

Blinding is applied early in the pipeline so that all downstream tiers see only
blinded data.


Processing Flow Summary
-----------------------

The following diagram summarises the dependency structure of the main processing stages:

.. code-block:: text

                         DAQ files (ORCA / FCIO)
                                  |
                           [raw.smk] RAW
                                  |
                           [tcm.smk] TCM
                          /              \
                         /                \
          [dsp_pars_geds] DSP params       [psp_pars_geds] PSP params
   phy -> [dsp_pars_spms] SiPM templates   [dsp_pars_spms] SiPM templates <- phy
                         \                /
                          \              /
                       [dsp.smk] DSP   [psp.smk] PSP
                          /              \
                         /                \
              [hit_pars_geds] HIT params  [pht_pars_geds] PHT params
       phy -> [hit_pars_spms] SiPM pe calibration
                                          [hit_pars_spms] SiPM pe calibration <- phy
                         \                /
                          \              /
                       [hit.smk] HIT   [pht.smk] PHT
                                |              |
                         [ann.smk] ANN  [pan.smk] PAN
                                |              |
                         [evt.smk] EVT  [pet.smk] PET
                                 \             /
                                  \           /
                                  [skm.smk] SKM

``phy ->`` and ``<- phy`` mark the SiPM parameters, which come from physics data. All
other parameters come from calibration data. DSP and PSP read the same SiPM templates;
HIT and PHT each have their own SiPM pe calibration.
