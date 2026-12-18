# WATERHYPERNET -- Wiggles: the L1A delivery

## Goal

Finish the wiggles work on Kevin's L1A delivery (224 sequences, received
2026-11-09), in three parts:

- **Part A (Phase 0b).**  Fit the E and L spectral response functions (SRFs)
  on native grids, test their stability, settle the open items of the
  provisional G0, and rebuild the SRF table from L1A.  Ends at the **final
  gate G0**.
- **Part B (Phase 3).**  Recompute ρw with the three interpolation methods
  (`linear`, `ruddick2023`, `srf`) on a held-out half of the sequences and
  compare the reduction of the line-region ρw'' excess with the Phase 1
  prediction.  Ends at **gate G3**.
- **Part C.**  The final SRF table from all sequences, the technical note,
  the code hand-over and a reply to Kevin and Joel.

This doc replaces the unexecuted prompts of two older docs: tasks 9-14 of
`wiggles_phase0_prompts.md` and tasks 1-12 of `wiggles_phase3_prompts.md`.
Those are marked deprecated there.  Scope and decisions are in
`wiggles_prompts.md`, Q&A "Picking up #1" to "#3", with JXP's answers.

## Conventions

- `ocean14`.  Run via `conda run -n ocean14 python ...`; `conda activate` fails
  non-interactively.
- **Model.** Use Opus 5.5 (`claude-opus-5-5`) for this work, including any
  subagents (pass `model: opus`).
- **JXP runs git.**  Claude does not run any state-changing git command.
- Run scripts **from the repository root** so `hypernet` imports resolve.
- Run `pytest -q` after each step where relevant.  **156 passed on
  2026-12-15.**  The archive-dependent tests skip themselves when `$OS_COLOR`
  is not mounted, the OSOAA ones when the exe is missing.
- **Tier 2** -- every analysis task needs `$OS_COLOR`.  Do **not** unset it.
- Any calculation goes into a script on disk, not into the chat.
- **The data rule (JXP, 2026-12-15).**  Kevin's delivery is unreleased and
  must not be shared with Anthropic beyond what the analysis needs.
  - Read the delivered files only through scripts on disk.  Print counts,
    attribute names, fit results and summary statistics.  Never print or
    paste spectra or long arrays into the conversation.
  - No uploads: no artifacts, cloud documents, remote or cloud agents, and
    no external request that carries the data.  Local subagents are fine and
    follow the same rule.
  - Per-sequence tables of derived results (FWHM, offsets, metrics) are
    committed as before.
  - Figures of derived quantities may be opened and checked.  For figures
    that plot the spectra themselves, see Setup question (d).
- Data intermediates go **outside** the repo, under
  `$OS_COLOR/hypernet/wiggles/phase0/` (Part A) and
  `$OS_COLOR/hypernet/wiggles/phase3/` (Part B).  Only figures and small
  tables are committed.
- **Script names.**  The existing `hypernet/wiggles/phase0b_*.py` scripts are
  refreshed in place.  New Part A scripts take the prefix `l1a_`, and Part B
  scripts `phase3_`.  Run them as `python -m hypernet.wiggles.<name>`.
  Reusable code goes in the flat modules.  Committed figures go in
  `hypernet/wiggles/figs/l1a/` and `figs/phase3/`.
- **Keep what you replace.**  When a committed product changes
  (`srf_table.csv`, `wavescale_window_pattern.csv`, `phase0_*.csv`), keep
  the previous version alongside as `<name>_pre_l1a.<ext>` and report the
  differences row by row.
- **The interim report is frozen.**  Do not edit
  `reports/wiggles_interim_report.md`.  New numbers go into the gate reports
  and then the technical note.
- **No correspondence** is drafted before task 21.
- Every `.md` in `docs/` is published.  Gate reports stay in
  `claude_prompts/wiggles/`.
- Ask questions in the Q&A section below; log completed work under `## Logs`,
  dated, including what you learned.

## Context

### Where things are

- **Decisions:** `claude_prompts/wiggles/wiggles_prompts.md`, Q&A "Picking
  up #1", "#2" and "#3" and their Logs (2026-12-15).  Read these first.
- **State before this doc:** `claude_prompts/wiggles/gate_G0.md`
  (provisional; its last two sections list the open issues and what the L1A
  must confirm), `gate_G1.md`, `phase2_exit.md`, and
  `reports/wiggles_interim_report.md` (frozen).
- **Plan:** `docs/wiggles_planning.md` §4 (gates), §5 (data request), §7
  (deliverables) and §9 (risks).
- **The delivery:** `$OS_COLOR/WATERHYPERNET/Wavelengths/wiggles_L1_L2A/`.
  - Layout: `<SITE>/SEQ<yyyymmddThhmmss>/` with one L1A_IRR, L1A_RAD,
    L1C_ALL and L2A_REF file each, plus `manifest.csv` (columns `row,
    priority, optional, site, sequence_time, azimuth, seq_dir, L1A_IRR,
    L1A_RAD, L1C_ALL, L2A_REF, status, notes`) and a copy of the request.
  - 224 sequences, all `OK`: 150 primary and 74 spare.  Processor version
    2.1.0.  Sites BEFR 30, GAIT 29, MAFR 45, THFR 30, VEIT 90.
  - `whn_l1a.find_products()` finds 900 files under `Wavelengths/`: these 896
    plus the four of the September VEIT sample (2026-06-04), which is not one
    of the 224.
- **First look** (`wavecal/delivery_examine.py`, 2026-12-15; per-sequence
  table at `$OS_COLOR/hypernet/wiggles/phase0/delivery_examine.csv`):

  | request row | instrument | n | SZA (°) | E px / L px |
  |---|---|---:|---|---|
  | BEFR 122302 | 122302 | 30 | 21-71 | 1538 / 1539 |
  | THFR 122302 | 122302 | 30 | 25-74 | 1538 / 1539 |
  | VEIT 122304 pre-recal | 122304 | 30 | 25-73 | 1536 / 1538 |
  | VEIT 122304 post-recal | 122304 | 30 | 23-72 | 1536 / 1538 |
  | VEIT 122305 | 122305 | 30 | 29-73 | 1535 / 1536 |
  | MAFR 121231 | 121231 | 33 | 23-71 | 1538 / 1538 |
  | MAFR 122303 | 122303 | 12 | 23-38 | 1537 / 1538 |
  | GAIT 121222 pre-recal | 121222 | 10 | 28-56 | 1538 / 1538 |
  | GAIT 121222 post-recal | 121222 | 10 | 27-57 | 1538 / 1538 |
  | GAIT 120242 | 120242 | 9 | 23-51 | 1539 / 1540 |

  - **Grids.**  Every delivered E grid equals `labcal.grid_for(instrument,
    'E')` to ≤ 2.5e-5 nm, and every L grid to ≤ 4e-5 nm.  So the processor
    epoch is confirmed for E on all seven instruments.
  - **L1C from L1A.**  `whn_l1a.check_against_l1c` on all 224: E (linear
    interpolation of the time-interpolated E) median 6e-5, worst 3e-4; Lu
    exact; Ld median 2e-5, worst 8e-4 (maximum relative difference over
    400-900 nm).
  - **Scans.**  6 E, 6 Lu, 6 Ld and 6 L1C scans in every sequence.
  - **Sky classes** (L1A): 165 clear, 29 cloudy, 3 overcast, 27 broken.
    `ed_cv_750` has a median of 0.38 % and a maximum of 6.6 %.
  - **Not in the files:** a water-vapour column (the attributes hold system
    pressure, relative humidity and temperature only), L1A uncertainties,
    and a real `bandwidth` (3.0 nm everywhere).  L1C has the `u_rel_*`
    variables.  The cal-file attribute bug is on every sequence.
- **Calibration files.**  None were delivered.  The public
  `hypernets_processor` (`main` = `9a12819a`) holds
  `hypernets_processor/calibration/calibration_files/HYPSTAR_cal/hypstar_<sn>/HYPERNETS_CAL_HYPSTAR_<sn>_{RAD,IRR}_v2.1.nc`
  for all seven instruments.  The data name v2.3, which we do not expect to
  receive.
- **Joel's answers:** `correspondence/joel_2026nov6_responses.md`.
  - He keeps the older wavelength polynomials on purpose; differences of
    0.1 nm are "within the uncertainty" of the lab scale.
  - There is no 2025 wavelength epoch for 121222.
  - The lamp sits 2 cm from the diffuser, on axis; angular effects were not
    studied.  So the lab cannot say what the E SRF shape is in sunlight.
- **Code this touches:**
  - `hypernet/whn_l1a.py`: `find_products`, `sequence_table`,
    `match_request`, `load_l1a_irr`, `load_l1a_rad`, `load_l1c`, `load_l2a`,
    `interp_in_time`, `check_against_l1c`, `sky_index`, `sky_class`.
  - `hypernet/whn_srf.py`: `fit_sequence`, `fit_files`, `models_table`.
  - `hypernet/srf.py`: `fit_srf_template` (`shape` in gauss / pvoigt /
    supergauss), `fit_template_windows`, `SRFModel`.
  - `hypernet/srfcal.py`: `calibrate_srf` (low-blue thresholds, untested on
    real low-sun E), `fit_wavelength_scale`, `load_window_pattern`,
    `scale_or_fallback`.
  - `hypernet/srftable.py`: `SOURCE_RANK` (`phase0b_l1a` ranks first),
    `srf_for`, `scale_for`, `method_for`, `TABLE_IS_DEFAULT`,
    `APPLY_CENTROID_OFFSET`.
  - `hypernet/edinterp.py`: `interpolate_ed_to_l`, `propagate_ed_to_l`,
    `choose_method`, `SRF_THRESHOLD` (0.15 nm).
  - `hypernet/emod.py`: `emod_for(sza, pwv_mm)`, `PWV_GRID` (7.5, 15, 30 mm),
    `build_emod` (takes `pwv_mm` and `pressure_hpa`); the range is
    380-1000 nm.
  - `hypernet/labcal.py`: `PROCESSOR_EPOCH`, `CROP_EPOCH`, `grid_for`,
    `srf_shape_for`.
  - `hypernet/snippets/interpolate_wav_srf.py`: `InterpolationWavSRF`.
- **Scripts written before the delivery** (2026-09-29, never run on more
  than the VEIT sample, and older than the lab work):
  `hypernet/wiggles/phase0b_index.py`, `phase0b_fit_all.py`,
  `phase0b_stability.py`, `phase0b_budget.py`, `phase0b_calfiles.py`.  They
  need: own grids (no proxy), the shaped E, the scale fit, and the split
  column of task 1.
- **Scripts to reuse:** `phase2_srf_table.py`, `phase2_wavescale.py`,
  `phase2_veit_check.py`, `phase2_shape_check.py`,
  `phase0e_release2_wiggles.py` (the ρw line metrics on L2),
  `phase1_twin.py` (line and away masks, second differences) and
  `phase1_prediction.csv` (the yardstick for G3).
- **PANTHYR:** VEIT_P L2 files are in `$OS_COLOR/WATERHYPERNET/RELEASE_2`
  (`hypernet.whn_explore.build_index`, `load_spectrum`).
- **Papers:** `context/papers/ruddick2023.pdf`, `ruddick2006.pdf`.

### Decisions already made (do not reopen without a reason)

- **Hold-out.**  Gate G3 is scored on sequences that took no part in
  building the SRF table, the E shape, the scale fallbacks or the window
  pattern.  Within each request row, sequences are sorted by time and
  alternate between `cal` and `test`.  Today's table and window pattern
  were fitted on Release 2 files of all 224 sequences, so both are rebuilt
  from the `cal` half.  The final table (Part C) uses everything.
- **Thin rows.**  120242 (9) and 122303 (12) are split like the others and
  flagged "low statistics".  The G3 verdict rests on the other five
  instruments.
- **Clear sky for the table.**  The SRF table is built from `clear`
  sequences.  G3 is scored on every class and reported by class.
- **The E-shape rule is fixed before the data are examined** (task 8).  The
  shape is chosen from the fit to the solar lines in native E, never from
  the ρw residual.  JXP confirms the choice at G0.
- **The 0.15 nm threshold** applies to the Gaussian-equivalent E width,
  also on rows whose correction uses a flat-topped SRF.  The
  `method_sensitive` and `delta_fwhm_l1a_est` columns are dropped.
- **Water vapour** is fitted per sequence from E.  In the snippet the fit is
  **off by default**.  With it off, or when it fails, the water bands (720,
  820 and 936 nm) use linear interpolation.  The analysis runs both ways.
- **Gate G3 (2026-12-16).**  `srf` is accepted on 120242, 122302 and 122304,
  with 122304's miss (51 % against a minimum of 54 %) stated in the report and
  the technical note.  The limits are not changed.  121222, 121231, 122303 and
  122305 keep the processor's linear interpolation with **no** wavelength-scale
  correction.
- **O₂-A and O₂-B stay on linear interpolation** (JXP, Q&A Task 19); `o2='srf'`
  is an option of the snippet.
- **Scan by scan.**  ρw is recomputed per water scan, as the processor does
  (E interpolated in time to each scan), not from the mean E.
- **Cal files:** the public v2.1 `.nc` files.
- **Carried from the old Phase 3 doc:** the Ring check and the PANTHYR
  control stay.  Extending the model irradiance to 350-1100 nm is deferred;
  the ~290 edge pixels stay on linear interpolation.
- **Asks #3-#5 of the interim report** (hardware difference, stray light,
  processor integration) may be dropped.  Do not assume RBINS will wire the
  snippet.

### Dependencies

- Part B does not start until JXP has answered the Q&A entry of task 11
  (the final G0).
- Task 10 needs tasks 3, 7, 8 and 9.  Task 12 needs task 10.  Tasks 13-17
  need task 12.  Task 19 needs gate G3.  The note (task 20) needs task 19.
- If a task shows that an earlier decision cannot hold (for example, too few
  clear `cal` sequences on an instrument), say so in Q&A and wait.

## Prompts

### Setup

0. Read the Context above, Q&A "Picking up #1" to "#3" in
   `wiggles_prompts.md`, `gate_G0.md`, `gate_G1.md`, `phase2_exit.md`, the
   deprecated tasks in the Phase 0 and Phase 3 docs, and the five
   `phase0b_*.py` scripts in full.  Then put your questions in Q&A below.
   Cover at least:
   - (a) the exact recomposition of ρw from the L1C and L2A terms (task 12):
     which per-scan variables are reused unchanged (`water_leaving_radiance`,
     `rhof`, `epsilon`), and how L2A averages the scans (`n_valid_scans`,
     `quality_flag`);
   - (b) the numerical form of the E-shape rule of task 8, if you would
     change the default written there;
   - (c) how you will fit water vapour (task 9): which bands, and how the
     model depends on the column between the cached `PWV_GRID` values;
   - (d) figures that plot spectra from the delivery (task 17's before/after
     panels).  Default: write them, verify them numerically, do not open
     them, and ask JXP to look;
   - (e) anything in the `phase0b_*.py` scripts you would rewrite rather
     than refresh.

   Do not write code yet.  Log your work.

0b. I have answered the questions in the Q&A section below.  Read my responses and see if you need to ask any further questions.  If so, ask another round of questions.  Do not write code yet. Log your work.

### Part A -- Phase 0b on the delivery

1. **Index and split.**  Refresh `phase0b_index.py` and run it on the
   delivery.
   - Match every sequence to its request row; carry instrument, cal dates,
     SZA, water type, and the sky index from L1A (`ld_ed_750`, `ed_cv_750`,
     `sky`).
   - Add the column `split` (`cal` / `test`): within each request row, sort
     by `sequence_time` and alternate, starting with `cal`.
   - Outputs: `$OS_COLOR/hypernet/wiggles/phase0/request_index.parquet`; the
     committed `hypernet/wiggles/phase0_delivery_summary.csv` (per request
     row: counts by priority, split and sky class); and the committed
     `hypernet/wiggles/l1a_split.csv` (row, site, sequence_time, split, sky).
   - Report the number of clear `cal` sequences per instrument and
     calibration period.  Where it is below 3, add that group's `cloudy`
     `cal` sequences and flag the group.  If it is still below 3, stop and
     ask.

   Log your work.

2. **The E epochs are verified.**  In `labcal.PROCESSOR_EPOCH`, set `E` to
   `verified` for the six instruments marked `inferred_L`, and update the
   comments (120242's 1539-px E window is confirmed).  Add a Tier-2 test:
   one delivered sequence per instrument reproduces `grid_for` for E and L
   to ≤ 1e-4 nm.  Log your work.

3. **SRF fits on native grids.**  Refresh `phase0b_fit_all.py` and run it on
   all 224 sequences, with `--per-scan`.
   - HSRS template fits of the mean E, Ld and Lu, each on its own grid, with
     the wavelength-scale fit (shift + stretch) alongside.
   - For E: Gaussian, super-Gaussian with the lab p, and super-Gaussian with
     p free.  For Ld and Lu: Gaussian, plus a free-p fit as a check.
   - State what is used as the per-pixel error (the scan scatter is now
     available).
   - Outputs: `line_fits.parquet`, `template_fits.parquet` and
     `srf_models.parquet` under `$OS_COLOR/hypernet/wiggles/phase0/`, keyed
     by request row, instrument, cal period, sequence and split.
   - Compare with the Release 2 L2 rows of `srf_table.csv`, row by row.  The
     tolerance is 0.07 nm on FWHM_E.  Committed table
     `hypernet/wiggles/l1a_vs_l2_fwhm.csv`.

   Log your work.

4. **Stability.**  Refresh `phase0b_stability.py` and run it.
   - FWHM at 400, 500, 600 and 700 nm and the L − E centroid offset against
     SZA, `ld_ed_750`, month and time, per instrument, with the spread
     against 0.2 nm.
   - The pairs: 122304 and 121222 before and after recalibration; 122302 at
     BEFR and THFR; the two-instrument sites.
   - New with L1A: the scan-to-scan spread; the `broken` class against the
     rest; Ld against Lu; and low-sun E in the blue, which tests
     `calibrate_srf`'s thresholds (S/N 100, 0.05 nm).
   - Committed `hypernet/wiggles/phase0_stability*.csv` and figures.

   Log your work.

5. **The H1/H2 budget.**  Refresh `phase0b_budget.py` and run it: per
   sequence and line, the H1 and H2 contributions against the measured ρw''
   excess, summarised by instrument and water type.  Compare with the L2
   result of Phase 0 task 8f (narrow-E instruments 2-3× the others at
   Ca H/K and the G band).  Log your work.

6. **The public cal files.**  Fetch the 14 v2.1 files (path under Context)
   at commit `9a12819a` to `$OS_COLOR/WATERHYPERNET/cal_v2.1/` and record
   their SHA-256 in the Logs.  The request must name nothing but the public
   repository path.  Refresh `phase0b_calfiles.py`: list variables and
   attributes, and report what they hold on wavelengths (do the coefficients
   match `lab_wl_coefs.csv`?), `bandwidth` or anything SRF-like, and the
   calibration dates.  Say whether anything explains the 122304 E jump of
   +0.03 nm at its recalibration.  Log your work.

7. **The common window pattern (time-boxed: this one task).**
   `hypernet/wiggles/l1a_window_pattern.py`, on the `cal` half.  About 80 %
   of the 0.12 nm rms per-window pattern is unexplained.  The native E on
   seven instruments allows tests that L2 did not:
   - Does native E show the pattern on its own, and scan by scan?
   - **Wavelength or pixel?**  The instruments' grids differ by up to two
     pixels.  A pattern fixed in wavelength points at the reference spectrum
     or the atmosphere; one fixed in pixel points at the detector.
   - Does it depend on air mass, the fitted water vapour or the sky class
     (telluric lines, or the Ring effect in Ld)?
   - Rebuild the pattern from the `cal` half alone, for use in Part B, and
     report its difference from `wavescale_window_pattern.csv`.
   - State what was ruled out and what remains.  Do not open a second task
     for it; an unexplained remainder goes to the technical note as an open
     item.

   Log your work.

8. **O₂-A against air mass, then the E shape.**
   `hypernet/wiggles/l1a_shape.py`, on the clear `cal` sequences of the
   narrow-E instruments (122302, 122304, 120242).
   - **First, O₂-A.**  On the VEIT sample the lab-shaped E improved the
     solar lines but made O₂-A and O₂-B worse.  Apply `srf` with a Gaussian E
     and with the lab-shaped E, and regress the O₂-A and O₂-B residuals in
     Ld / Ed_L on air mass.  A residual that grows with air mass is the
     model irradiance (pressure, line shape); a constant one is the SRF.  If
     it is the model, the O₂ bands take no part in the shape choice.
   - **Then the shape,** from the solar-line windows of native E only
     (task 3's fits).  Default rule, per instrument and calibration period:
     - Gaussian unless the median χ²_sg / χ²_g is below 0.5;
     - otherwise the field median p if it differs from the lab p by more
       than twice its standard error, and the lab p if not.
   - Report the choice per instrument, with the numbers, and what it would
     have been under the other two candidates.  Do not look at ρw in this
     task.

   Log your work.

9. **Water vapour from E.**  Add a per-sequence water-vapour fit (default
   name `fit_pwv` in `hypernet/emod.py`, or per the Setup answer) with
   tests on synthetic spectra.  Run it on all 224 sequences:
   `hypernet/wiggles/l1a_pwv.py`.
   - Report the fitted column, its uncertainty and the failure rate by sky
     class and SZA, and check it against season and site for plausibility.
   - Show what it does to the 936 nm band on the `cal` half (the fixed
     15 mm made `srf` worse there on VEIT).

   Log your work.

10. **The SRF table from L1A (`cal` half).**  Update `phase2_srf_table.py`
    and `phase2_wavescale.py` to read task 3's `srf_models.parquet`.
    - Write the `cal`-half table to
      `hypernet/data/srf_table_cal.csv`, with `source = phase0b_l1a`: clear
      `cal` sequences, the E shape from task 8, the scale fallbacks, and
      ΔFWHM and `method` on Gaussian-equivalent widths.  Drop
      `method_sensitive` and `delta_fwhm_l1a_est`.
    - Write the `cal`-half window pattern from task 7 alongside it.
    - Leave `srf_table.csv` unchanged until task 19.
    - Report each row against the L2 row it will replace and against the
      lab.  Flag any class flip, and 122303 in particular (lab −0.02,
      L2 field 0.17).

    Log your work.

11. **The final gate G0.**  Rewrite `claude_prompts/wiggles/gate_G0.md` as
    the final report, keeping the provisional one as
    `gate_G0_provisional.md`.
    - Evaluate (a), (b) and (c) of plan §4 with the numbers of tasks 1-10,
      and tick or reopen each item of the provisional report's "What the L1A
      delivery must still confirm".
    - Give the per-instrument SRF summary and what it means for the code
      (`TABLE_IS_DEFAULT`, `APPLY_CENTROID_OFFSET`).
    - In Q&A, ask JXP to confirm: the E shape per narrow-E instrument, the
      class of 122303, and any proposed edit to `docs/wiggles_planning.md`
      §4.  Apply plan edits only on approval.
    - **Stop here until JXP answers.**

    Log your work.

### Part B -- Phase 3 on the test half

12. **Recompute ρw.**  `hypernet/wiggles/phase3_recompute.py`, with the
    `cal`-half table, pattern and scale fallbacks of task 10.
    - Per water scan: Ed on the L grid with the three methods, from E
      interpolated in time to that scan, with the model irradiance at the
      sequence SZA.  Then ρw = π Lw / Ed_L with the L1C terms unchanged, per
      the Setup answer (a), and the L2A average.
    - `linear` must reproduce the L1C and L2A reflectance to the processor's
      precision on every sequence.  Flag those that do not, and do not
      score them.
    - Run it on all 224 sequences, with the split carried through.  Run
      `srf` on every instrument, also where the table says `linear`, as a
      diagnostic.  Run the water-vapour fit on and off.
    - One parquet per sequence under `$OS_COLOR/hypernet/wiggles/phase3/rhow/`
      and a manifest.

    Log your work.

13. **Metrics.**  Promote the metric helpers into
    `hypernet/wiggle_metrics.py` (`second_difference`, `line_mask`,
    `rms_in_out`, `corr_with_ed`), with tests on synthetic input.
    `hypernet/wiggles/phase3_metrics.py`: per sequence and method,
    - the rms of ρw'' within ±5 nm of the ten lines and away from them, at
      h = 1 nm (h = 5 nm as a secondary), and the observable excess
      √(rms²_line − rms²_away);
    - corr(ρw'', Ed''/Ed) over 400-700 nm;
    - the O₂-A, Hα and water-band windows separately.

    Committed summary `hypernet/wiggles/phase3_metrics.csv` by instrument,
    water type, sky class and split.  The gains should not depend on the sky
    class; if they do, plot them against `ld_ed_750`.  Log your work.

14. **Feature preservation.**  `hypernet/wiggles/phase3_features.py`: the
    683 nm fluorescence peak (height and ρw'' over 670-700 nm) at VEIT, GAIT
    and MAFR; the pure-water shoulders above 600 nm; and the smoothness
    floor (the rms of ρw'' away from the lines must not fall below the
    `linear` value).  Table and figure.  Log your work.

15. **Ring check.**  `hypernet/wiggles/phase3_ring.py`: regress the `srf`
    residual at each line on ρ_f·Ld/Lu, per sequence and line, with
    `ld_ed_750` as a covariate.  A significant positive slope means the Ring
    effect is in the residual.  Report it; do not model it.  Table and
    figure.  Log your work.

16. **PANTHYR control.**  `hypernet/wiggles/phase3_panthyr.py`: take the
    VEIT_P L2 spectra nearest in time to the VEIT_H sequences (same day,
    within one hour where possible), compute the same ρw'' metrics, and
    compare with VEIT_H before and after correction.  Table and figure.  Log
    your work.

17. **Measured against predicted.**  `hypernet/wiggles/phase3_vs_prediction.py`,
    on the `test` half.
    - Per instrument: the measured reduction of the line-region ρw'' excess
      for `ruddick2023` and `srf`, against the Phase 1 prediction at that
      instrument's ΔFWHM (60-75 % at 0.5 nm; the noise row for single
      sequences), per line and overall.
    - The same on the `cal` half, labelled in-sample, to show what the
      hold-out costs.
    - The residual correlation with Ed''/Ed after correction.  Because shape
      errors hardly show in that correlation, also judge against the
      super-Gaussian rows of Phase 2 task 9b.
    - Whether the `srf` residuals concentrate at the window-pattern
      wavelengths (415, 505, 565, 605 and 665 nm).
    - The figure set: by-instrument summary, the 683 nm control, the
      PANTHYR comparison, and ρw and ρw'' before and after for one clear,
      one dark and one turbid sequence (Setup answer (d) applies).

    Log your work.

18. **Gate G3.**  Write `claude_prompts/wiggles/gate_G3.md`.
    - Evaluate plan §4's criterion on the `test` half: the reduction against
      the prediction, per instrument and for "most sequences"; any change in
      the control regions; the residual correlation with Ed''/Ed.
    - The verdict rests on 122302 and 122304 (narrow-E, 30 test sequences
      each) for the gain, and on 121222, 121231 and 122305 for "no harm".
      120242 and 122303 are reported and flagged "low statistics".
    - Say what the water-vapour option buys, and whether it should stay off
      by default.
    - Propose edits to `docs/wiggles_planning.md` §4 in Q&A; apply them only
      on approval.
    - **Stop here until JXP answers.**

    Log your work.

### Part C -- final products

19. **The final table and the snippet.**
    - Rebuild `hypernet/data/srf_table.csv` and
      `wavescale_window_pattern.csv` from all clear sequences, keeping the
      previous files as `_pre_l1a`.  Rows are no longer `provisional`.  Each
      row carries its provenance (which sequences, which cal period).
    - Switch the wavelength-scale correction off for `linear` instruments,
      in the snippet and in `product` (gate G3).  A test shows that they
      reproduce `InterpolationWavLinear` exactly.
    - Remove the step where `srf` meets linear interpolation, worst at 684 nm:
      blend over a few nm or move the edges (Q&A "Task 12", question 3).
    - Rerun task 13's metrics with the final table on all sequences,
      labelled in-sample, and report the difference from the hold-out
      scores.
    - Add the optional water-vapour fit to `InterpolationWavSRF` (off by
      default; linear interpolation in the water bands when it is off or
      fails), with tests.  Unwired, the snippet must still reproduce
      `InterpolationWavLinear` exactly.
    - Rerun `phase2_veit_check.py`: the September VEIT sample is outside the
      224 and serves as one more independent check.

    Log your work.

20. **The technical note.**
    - **20a, outline.**  Propose in Q&A: the section order (diagnosis,
      twin experiment, in-situ before and after, uncertainty budget, code),
      the figures and tables, and the destination.  The note holds results
      derived from Kevin's unreleased L1A, and every `.md` in `docs/` is
      public, so offer both `docs/` and `reports/` and let JXP choose.  Its
      readers are Kevin, Joel and the HYPERNETS team.  Do not write it yet.
    - **20b, write it** after JXP approves the outline.  It stands on its
      own: a reader who has not seen the interim report must be able to
      follow it.  Check every number against the committed tables with a
      script, as `lab_report_check.py` did, and every figure link.  Leave
      authorship as a placeholder.

    Log your work.

21. **Doc strings and docs**  Before I pass along the new snippet code, 
I wish for us to improve the docs.  Please:
   - Improve the docstrings in `hypernet/snippets/interpolate_wav_srf.py` to be more descriptive and informative.  In particular, define each input and output variables on their own line and indicate the expected data type.
   Make sure to do so for every function in the module.
   - Create a new doc file named `docs/wiggles_interpolate.md` and describe the purpose of the snippet, how it works, and how to use it.  Include a simple example of how to use the snippet.

   Log your work.

22. **Code/docs for new instruments**  Now add to the `docs/wiggles_interpolate.md` file a section describing how one would incorportate a new instrument so that it can be used with the snippet.

23. **Hand-over and reply.**
    - Check that every deliverable of plan §7 is in `hypernet/` with tests,
      that `pytest -q` passes, and that the snippet's docstring tells a
      processor maintainer what to wire, without assuming anyone will.
    - Draft one reply to Kevin and Joel as plain text in `correspondence/`
      (JXP sends it): thanks for the data, the E-grid confirmation, the
      headline result, and the note attached.  Also explain which files 
      from this Repo would be needed to drop into the existing processor
      to make it use the new snippet.  Include the script to 
      add a new instrument.
      #3-#5 of the interim report stay in 

    Log your work.

24. **Tech note edits**  Kevin has reviewed the Tech Note and has questions and suggested
edits.  You can read his comments in the file `correspondence/kevin_tech_note_comments.md`.
Please review those and then create a new prompt doc named `claude_prompts/wiggles/tech_note_edits.md` that mirrors this one but will work on the edits.
Have it include any questions that you have at the onset. We will then
generate a series of prompts and execute them.
Use Fable.  Log your work.

## Q&A

### Setup #0 -- 2026-12-15 (Opus 5.5)

I read everything task 0 lists, plus the public processor's reflectance,
averaging and quality-check code at `9a12819a`.  No code was written and
nothing was fitted.

**Three things in this doc need your decision before task 1**, because the
test as written cannot give a useful answer:

- **The E-shape rule (question 2)** would almost certainly return
  "Gaussian", whatever the true shape is.
- **The O₂-A test (question 3)** would show a trend with air mass even if
  our model were perfect.
- **The "no harm" check on the E ≈ L instruments (question 4)** would not
  test what the snippet does there.

Each question has a default; "defaults" accepts them all.

1. **(a) How ρw is rebuilt (task 12).**  In the public code, for each water
   scan:
   - Lw = Lu − ρ_F Ld.  It does not involve Ed, so
     `water_leaving_radiance` and `rhof` are reused unchanged.
   - Ed is averaged per E series (flagged scans left out) and interpolated
     in wavelength.  It is then divided by cos(SZA), interpolated in time to
     the scan, and multiplied by the scan's cos(SZA).
     `whn_l1a.interp_in_time` leaves out the cosine, which may explain part
     of the 6e-5 median mismatch with L1C.
   - `reflectance_nosc` = π Lw / Ed_L.
   - `reflectance` = `reflectance_nosc` − ε, where ε comes from
     `reflectance_nosc` at 780 and 870 nm.  **So ε depends on Ed and cannot
     be reused unchanged.**  It is one number per scan, so it shifts ρw but
     leaves ρw'' alone.
   - L2A is the plain mean, over the unflagged scans, of the per-scan
     reflectances.  A scan is dropped for any of seven flags (`bad_pointing`,
     `outliers`, `L0_threshold`, `L0_discontinuity`, `rhof_angle_missing`,
     `temp_variability_irr`, `temp_variability_rad`).  `n_valid_scans`
     counts those kept.

   One caution: the delivered L1C has four variables the public code I read
   does not write (`epsilon_NIR`, `_NIRC`, `_SWIR`, `_SWIRC`).  The delivered
   version (2.1.0) is therefore newer, and its ε may be computed differently.

   *Default: follow the public code, with the cosine, and recompute ε for
   each method.  Check every step against L1C and L2A first.  If ε does not
   reproduce, score on `reflectance_nosc`, whose ρw'' is the same, and say
   so.  A sequence counts as reproduced if Ed_L agrees to 1e-4 over
   400-900 nm and the rms difference in ρw'' is below 1 % of the rms of ρw''
   itself.*

>A. Yes, use that default

2. **(b) The E-shape rule (task 8): I would change it.**  The threshold
   χ²_sg / χ²_g < 0.5 was set on lamp lines, which are isolated and very
   bright.  Solar windows are blends, and errors in the reference spectrum
   dominate their χ².  On the September VEIT sample, which is not in the
   delivery:
   - the median ratio was 0.89 with p free;
   - with the lab p it was about 1 (χ²_ν 3.59 against 3.60);
   - yet the weighted mean p was 2.23 ± 0.03, so the fit does see a
     flat-topped shape.

   A wrong "Gaussian" is costly.  In the Phase 2 twin, a Gaussian correction
   of a lab-shaped E recovered only 49-63 % of the error, against 100 % with
   the right shape.

   *Default, per instrument and calibration period, on the clear `cal`
   sequences and the solar windows only:*
   - *fit one p shared by all windows and sequences, from the summed χ²;*
   - *take its 95 % interval from a bootstrap over windows and sequences;*
   - *Gaussian if the interval contains 2; the lab p if it contains the lab
     p but not 2; otherwise the field p;*
   - *if it contains both 2 and the lab p, the data cannot decide: use the
     lab p and flag the row;*
   - *first run the same fit on synthetic E with p = 2 and with the lab p,
     at the real noise, to show the rule can tell them apart.*

   The old rule's answer is reported alongside.

    >A. Yes, use this default

3. **The O₂-A test (task 8): I would change what is regressed.**  Skylight
   and the direct beam cross different amounts of O₂, so Ld / Ed has a real
   O₂-A feature that grows with air mass.  The regression as written would
   blame the model for it.  Two more points:
   - `emod_for` rounds the SZA to 5°, which is up to about 13 % in air mass
     near 70°.  That would itself create a trend.
   - The shape fit already excludes the O₂ bands, so this test cannot change
     the shape.  What it can decide is how the product treats O₂-A.

   *Default: regress the structure left in E / Emod on E's own grid, with no
   Ld involved, using the exact SZA.  Report the Ld / Ed_L change relative to
   `linear` as a secondary result.  If the model is at fault, the O₂-A and
   O₂-B pixels use linear interpolation, like the water bands.*

>A. Ok, that is a fine default.

4. **A fourth method in Part B.**  On the E ≈ L instruments the snippet
   runs `linear` **with** the wavelength-scale correction of E and L.  That
   is not the processor's `linear`, which has none.  As written, G3's "no
   harm" instruments would only compare the processor with itself.
   *Default: keep `linear` as the processor's method and the baseline, and
   add `linear_scaled`, which is what we ship on 121222, 121231, 122303 and
   122305.  "No harm" is judged on `linear_scaled`.*

>A. Yes, do this

5. **(c) The water-vapour fit (task 9).**
   *Default:*
   - *Fit one effective column per sequence to the mean E, jointly over
     715-735, 810-840 and 925-965 nm.  Each band gets its own linear
     continuum and a small wavelength shift.*
   - *The three cached columns (7.5, 15 and 30 mm) are too coarse to
     interpolate between.  Compute the model at about nine columns from 2.5
     to 60 mm at the exact SZA, convolve each with the E SRF, and
     interpolate the log of the result smoothly in √PWV.*
   - *The fit fails if its error exceeds 15 %, if it sits at an end of the
     range, or if the 820 and 936 nm bands alone disagree by more than 30 %.*
   - *`emod_for` gains an option to use the fitted column exactly.  Today it
     would round it back to one of the three.*
   - *"Linear in the water bands" means 700-745, 785-845 and 890-1000 nm.*

   Under cloud the light path is not the model's, so the column is an
   effective one there.  The plausibility check uses clear sequences.

>A. The default is fine.

6. **(d) Figures of delivered spectra.**  *Default: yours.  I write them,
   check them by script (files written, curves present, finite values, axis
   ranges), do not open them, and list them for you to look at.*

>A. Yes, that is fine but we will include them in the Report.

7. **(e) The `phase0b_*.py` scripts.**  *Default: rewrite one and refresh
   four.*

   | script | plan |
   |---|---|
   | `phase0b_fit_all.py` | **Rewrite.**  It only does Gaussian fits, one sequence at a time; its per-scan mode has no template fits; it has no scale fit |
   | `phase0b_index.py` | Refresh: add `split`; drop the L2B sky fallback; keep the September VEIT sample in the index but out of both halves |
   | `phase0b_stability.py` | Refresh: add scan-level spread, the `broken` class and low-sun E |
   | `phase0b_budget.py` | Refresh lightly: new index and fits |
   | `phase0b_calfiles.py` | Refresh: the v2.1 folder, and a check of the coefficients against `lab_wl_coefs.csv` |

   One addition to task 3: Phase 0 found that cloud appears to narrow Ld
   when the veil (an additive filling-in term) is held at zero.  So I would
   also fit Ld and Lu with the veil free, as a diagnostic for the sky-class
   comparison in task 4.

>A. That is fine, and do add the diagnostic.

8. **What counts as passing G3.**  Plan §4 says "by the amount Phase 1
   predicts, on most sequences", with no tolerance.  It is better fixed now
   than after we see the numbers.
   *Default, on the `test` half:*
   - *122302 and 122304: the median reduction of the line-region excess is
     at least three quarters of the Phase 1 `realistic` prediction at that
     instrument's ΔFWHM, and at least 80 % of sequences improve;*
   - *121222, 121231 and 122305: the median excess under `linear_scaled` is
     no more than 5 % above `linear`;*
   - *all five: the rms of ρw'' away from the lines changes by less than
     5 %.*

   These percentages are my judgement, not derived from anything.  Change
   them freely.

>A. Let's try these and reconsider them if we fail.

**What I will do without asking further**

- Use the exact SZA for the fits and tests of Part A.  In Part B, use
  `emod_for` as the snippet does, so that G3 scores what we ship.
- Use the flattened scan scatter as the per-pixel error.  On VEIT it gave
  χ²_ν ≈ 4 for E, so errors on fitted quantities are scaled by √χ²_ν.
- Copy the processor files I relied on into `context/hypernets_processor/`
  at task 12, next to the ones already there.

### Setup #0b -- 2026-12-15 (Opus 5.5)

Your answers settle questions 1, 2, 4, 5 and 7 of Setup #0.  I then checked
the defaults you accepted against the committed twin tables, and **two of
mine were wrong** (questions 1 and 2 below).  Your answer on figures raises a
third question.  "Defaults" accepts all three.  Only question 3 could wait:
it matters from task 17.

1. **G3, the "away from the lines" limit (Setup #0, question 8).**  I
   proposed that the rms of ρw'' away from the lines change by less than 5 %.
   A perfect correction would fail that.  The "away" region still holds many
   weaker solar lines, and `srf` rightly cleans those up too.  In the noisy
   twin for 122304 (`phase1_twin_metrics.csv`, case vii) the away level
   falls from 1.11e-4 to 0.97e-4, a drop of 13 %.  Task 14's smoothness
   floor ("must not fall below the `linear` value") has the same flaw.

   *Default:*
   - *a rise of more than 5 % fails, on all five instruments;*
   - *a fall is allowed down to 5 % below what the twin predicts for that
     instrument.  A larger fall means we are smoothing real structure, and
     fails;*
   - *task 14's floor uses the same limit.*

   **Which lines count.**  The O₂ and water bands may end up on linear
   interpolation, where the reduction is zero by construction.
   *Default: score the five solar lines between 400 and 900 nm together
   (G band, Hβ, Mg b, Na D, Hα), and Ca H/K separately.  The O₂ and water
   bands are reported, not scored.  I rerun the Phase 1 prediction for this
   set of lines before any test sequence is scored.*

   For scale, the existing `realistic` prediction (all lines within
   400-900 nm) is a 53 % reduction at ΔFWHM 0.4 nm and 62 % at 0.5 nm.
   Three quarters of that is about 40 % and 46 %.

2. **The O₂-A test (Setup #0, question 3).**  Taking Ld out was right, but
   the logic is still flawed.  The doc says a residual that grows with air
   mass is the model's fault and a constant one is the SRF's.  But an SRF
   error also leaves more structure when the band is deeper, and the band
   deepens with air mass.  Both explanations grow.

   *Default, on the `cal` half:*
   - *for each sequence, compute from the model how much structure an SRF
     error would leave in O₂-A at that air mass (the chosen shape against
     the other candidates, and the width ± its error);*
   - *divide the observed structure in E / Emod by it.  A ratio that stays
     constant with air mass points at the SRF.  One that drifts by more than
     3σ points at the model;*
   - *the product uses linear interpolation in O₂-A and O₂-B if the model is
     at fault, or if the structure left there is larger than the
     `srf` − `linear` difference it is meant to correct.*

3. **Where the figures of delivered spectra live (Setup #0, question 6).**
   I read "the Report" as the technical note (task 20), since the interim
   report is frozen.  Sending the note to Kevin and Joel is no problem.  But
   committing those figures to the GitHub repository, or placing them in
   `docs/`, could publish spectra that are still unreleased.

   *Default: I write them outside the repo, under
   `$OS_COLOR/hypernet/wiggles/phase3/figs_spectra/`, and the note takes them
   from there.  They enter the repo or `docs/` only once Kevin agrees, which
   you would ask him.  Figures of derived quantities are committed as
   usual.*

>A. Defaults are fine, for all three questions.  (JXP, in the conversation,
2026-12-15; entered by Claude.)

**How I read your answer on the G3 percentages.**  "Try these and
reconsider them if we fail" means that the gate report first gives the
verdict against the numbers fixed here, pass or fail.  Any later change of
threshold is yours, and is labelled as made after seeing the result.

**A consequence of the new E-shape rule.**  If it picks the field p, the E
widths must be refitted with p held at that value, because width and p trade
off.  I will do that refit in task 10, on the `cal` half.

>A. I accept all of the defaults.  

### Task 3 -- 2026-12-15 (Opus 5.5)

1. **How should task 10 combine the 10 nm windows into FWHM(λ)?**  The SRF
   table takes the median width per window over the clear sequences, then fits
   the quadratic with window errors of 1.25 MAD / √n (the 1.4826-scaled MAD).
   With 3-8 sequences
   those errors are themselves very noisy.  A window whose few values happen
   to agree gets a very large weight and pulls the curve.

   - Sequence by sequence, the L1A and L2 widths agree to ≤ 0.011 nm in every
     group.  The fitted curves still differ by up to 0.073 nm for E, 0.090 nm
     for Ld, and 0.11 nm for the 3-6-sequence `cal` groups.
   - With equal window weights those become 0.027, 0.033 and 0.063 nm.
   - ΔFWHM of 120242 on its 3 `cal` sequences is 0.56 nm with the table's
     weights and 0.38 nm with equal ones.

   The `cal`-half table has fewer sequences than the Release 2 one, so this
   matters more there.  I saw this after the comparison, so it is a post hoc
   change of method and yours to decide.  It uses no ρw and no `test`-only
   result.

   *Default: equal window weights in task 10, with the covariance scaled by
   the residuals as now.  The table's current weighting is reported alongside.
   The alternative is to keep the current weights.*

>A. Yes, equal window weights is best.

### Task 4 -- 2026-12-15 (Opus 5.5)

1. **`calibrate_srf`'s error limit of 0.05 nm is too strict.**  This is the
   optional per-sequence SRF fit, not the table the snippet uses by default.
   It flags a spectrum `low_blue_signal` if the blue S/N is below 100, or if
   the error of FWHM(410 nm) exceeds 0.05 nm.
   - On the delivery the error limit flags 45 of 225 sequences (20 %).  All
     have a blue S/N above 300, and their widths scatter no more than the
     others' (0.026 against 0.024 nm).  None is off by more than 0.07 nm.
     The error there is the misfit to the reference, not a lack of light.
   - The S/N limit is never reached: the lowest real S/N is 308, at SZA up
     to 74°.  With noise added to the 30 lowest-sun E, FWHM(410) moves by
     0.034 nm rms at S/N 100 and 0.072 nm at S/N 50.  So 100 is a sound
     limit.
   - A limit of 0.07 nm, the accuracy FWHM_E needs, would flag 2.7 %.

   I chose 0.07 after seeing these numbers.  I have not changed the code.

   *Default: keep S/N 100 and raise the error limit from 0.05 to 0.07 nm.*

>A. Yes, keep S/N 100 and raise the error limit from 0.05 to 0.07 nm.

### Task 7 -- 2026-12-15 (Opus 5.5)

1. **Should the wavelength-scale fit include water vapour in its reference?**
   Part of the window pattern is water vapour absorption that bare HSRS lacks,
   so that part changes from day to day and a fixed pattern cannot follow it.
   - With each spectrum's own water vapour (and O₂, O₃) in the reference, the
     scatter left after removing the matching pattern falls from 0.130 to
     0.111 nm (E) and from 0.156 to 0.132 nm (Ld), about 15 %.
   - It makes the scale fit depend on the water-vapour fit of task 9.
   - Both patterns are in `wavescale_window_pattern_cal.csv` (`pattern` and
     `pattern_telluric`), so nothing needs refitting to switch.

   *Default: keep bare HSRS with `pattern` in Part B.  The scale error (H3)
   changes what is left of the wiggles by ≤ 1 % (task 5), so the gain is not
   worth the dependence.*

>A. Agreed, go with your default

### Task 8 -- 2026-12-15 (Opus 5.5)

Both questions come from results seen after the rules were fixed.  Neither
uses ρw.  Both affect task 10 or Part B, not task 9.

1. **One E shape for 122304, or two?**  The rule works per calibration period
   and gives the lab shape (p = 2.76) before the recalibration and the field
   shape (p = 2.44) after it.
   - The two field values agree: 2.49 and 2.44.  The first period's interval
     includes the lab value by only 0.004 (2.761 against 2.757).
   - The lab finds no change of shape either (2.76 and 2.80).
   - Both periods together give 2.46, interval 2.25-2.71, which excludes the
     lab value.
   - The choice changes the model E by 0.06-0.07 % rms in the solar windows.
     Using a Gaussian instead would change it by 0.12 %.

   *Default: one spectrometer, one shape: the field p of 2.46 for both
   periods.  The alternative is to keep the rule's answer as it stands.*

>A. Yes, use the default.

2. **O₂-A and O₂-B: is linear interpolation really right there?**  The rule we
   agreed (Setup #0b, question 2) says yes, on both of its criteria.  I now
   think its second criterion, which I proposed, is a poor one.
   - It compares all the structure left in E / model (5.8 % rms in O₂-A) with
     the correction.  But `srf` carries that structure over to the L grid, so
     a wrong band depth mostly cancels.
   - A direct test, on model spectra whose O₂ depth is wrong by the amount
     the data show: the error of `srf` is 0.19 (O₂-A) and 0.26 (O₂-B) of the
     error of `linear`, and `srf` is better in all 47 sequences.  This is
     optimistic, since 2-4 % of structure stays in O₂-A after the depth is
     fitted.
   - In the measured Ld / Ed, `srf` leaves about 0.8 of `linear`'s structure
     in O₂-A and 0.9 in O₂-B.

   *Default: Part B runs the O₂ bands both ways, as for the water bands, and
   reports them separately.  They are not scored in G3 either way.  Until you
   decide after G3, the product follows the agreed rule: linear.*

>A. Ok, run both ways and report them separately.

### Task 9 -- 2026-12-16 (Opus 5.5)

1. **The "bands disagree" test of the water-vapour fit rejects humid days, not
   bad fits.**  The agreed rule (Setup #0, question 5) fails a fit if the 820
   and 936 nm bands alone differ by more than 30 %.
   - It fails 46 of 224 sequences (21 %), and it is the only criterion that
     fails any.
   - The 936 nm band always asks for more water: 1.24 times as much in the
     median, from 1.12 on dry days to 1.30 on humid ones.  So the failures go
     from 0 of 21 on the driest days to half of the most humid.
   - Compared with that usual 1.24 instead of with 1, no sequence differs by
     more than 30 %.

   *Default: compare the ratio with 1.24 (`cal` half, clear), same 30 %.  This
   is set after seeing the result and uses no ρw.  I have not changed the
   code.*

>A. Use your default

### Task 11 -- 2026-12-16 (Opus 5.5)

The final gate G0 (`gate_G0.md`) passes.  Part B waits for these three answers.

1. **The E shape of each narrow-E instrument.**  A Gaussian is excluded on all
   three.  p is the flatness (2 is a Gaussian).

   | instrument | field p (95 %) | lab p | proposed |
   |---|---|---:|---|
   | 120242 | 2.49 (2.33-2.69), 3 sequences | 2.53 | lab, 2.53 |
   | 122302 | 2.80 (2.62-2.98), 24 sequences | 2.93 | lab, 2.93 |
   | 122304, both periods | 2.46 (2.25-2.71), 20 sequences | 2.76, 2.80 | field, 2.46 |

   *Default: as proposed.  This is what `srf_table_cal.csv` holds.*

>A.  Go with as proposed

2. **The class of 122303: `linear`, from its own data?**  L1A gives ΔFWHM
   0.05 ± 0.03 nm, the lab −0.02, and the threshold is 0.15.  It stays below
   0.09 whichever sequence is left out.  The old L2 value of 0.17 came from
   noisy window weights.

   *Default: `linear`, and no lab override in the L1A tables.*

>A. Go with your default

3. **Edits to `docs/wiggles_planning.md` §4** (a published page).  Not applied.

   a. *Phase 0, first bullet.*  Replace "its exponent from the lab and checked
      against the field" with:

      > its exponent from the lab, or from the field where the field fit
      > excludes the lab value

   b. *Gate G0 (b).*  Say what "spread" means.  Replace "spread across SZA, sky
      and season below ~0.2 nm" with:

      > standard deviation across SZA, sky and season below ~0.2 nm

   c. *Gate G0 (c).*  After "on some instrument", add:

      > (after removing the window pattern common to all instruments)

   d. *Gate G0, last sentence* ("A provisional evaluation ... waits for the
      L1A.").  Replace with:

      > The final evaluation from the L1A (`claude_prompts/wiggles/gate_G0.md`,
      > 2026-12-16) passes (a) per instrument, with `srf` on 120242, 122302 and
      > 122304 and `linear` on the other four, and passes (b). It triggers (c)
      > on 121231; the wavelength-scale correction handles it and is applied to
      > every instrument.

   Edits b and c are made after seeing the results.  The numbers behind b:
   the standard deviations pass (≤ 0.195 nm), while the full range of single-
   sequence curves does not (up to 0.96 nm), because of fit noise.  For c:
   with the pattern left in, 8 of the 9 Ld groups and 2 of the 9 E groups
   exceed 0.1 nm, not only 121231.  The action would be the same.

   *Default: apply all four.*

>A.  Apply all four

### Task 12 -- 2026-12-16 (Opus 5.5)

Three choices about what gate G3 scores.  Please settle them before task 13
computes any ρw'' comparison.  I have compared no ρw'' between methods so far.

1. **Two sequences miss the reproduction limit by a hair.**  The limit on Ed is
   1e-4 over 400-900 nm (Setup #0, question 1).  I read it as an rms.  Then
   222 of 224 pass; THFR 2026-01-28 09:15 (`test`) and VEIT 122305 2025-04-28
   06:00 (`cal`) give 1.02e-4 and 1.04e-4.  Read as the largest single pixel,
   25 sequences fail.
   - Nearly all of it is one flat factor per sequence, which does not affect the
     wiggles.  The rest is at most 2.3e-5.
   - ρw'' is reproduced to 0.3 % or better on all 224, against a limit of 1 %.

   *Default: apply the 1e-4 to Ed after removing the flat factor.  All 224 are
   then scored.*

>A. Yes, the default is fine

2. **Which wavelength scale is scored?**
   - *Per sequence:* the sequence's own fit where its error is ≤ 0.03 nm, else the
     period median.  This is what task 12 asks for.
   - *Period median only:* what the snippet does when the processor calls it,
     since nothing fits a scale there.

   On the narrow-E instruments (`cal` half) the two differ by 0.01 % of Ed in
   the median and 0.12 % at most, against a correction of 0.43-0.50 %.  So I
   expect little difference.

   *Default: score the first, as written, and report the second beside it.*

>A. Yes, score the first, as written, and report the second beside it.

3. **Switching to linear interpolation leaves steps in the spectrum.**  In the
   agreed product, the water bands and O₂-A/B use linear interpolation and the
   rest uses `srf`.  Where the two meet, Ed jumps: by 0.38 % at 684 nm, 0.15 %
   at 890 and 0.09 % at 700 nm (medians, narrow-E, `cal`), and by ≤ 0.06 % at
   the other edges.
   - A jump like that makes a false spike in ρw''.  The one at 684 nm falls on
     the chlorophyll fluorescence peak, which task 14 must show unchanged.
   - This comes from our rule, not from `srf`, which is smooth there.

   *Default:*
   - *G3 scores `srf` without any switching, and leaves the water and O₂
     regions (with 2 nm on each side) out of both the line and the
     away-from-lines pixels.  The score then does not depend on how those
     bands are treated.  The Phase 1 prediction is rerun with the same pixels;*
   - *the switching itself is fixed in task 19, by blending over a few nm or by
     moving the edges to where the two methods agree.*

>A. Ok, use the default

### Task 13 -- 2026-12-16 (Opus 5.5)

One question.  It does not hold up tasks 14-16, but I need it for task 17.

1. **The "no harm" test does not work on 121231.**  The rule says the median
   excess under `linear_scaled` may be at most 5 % above `linear`.  In turbid
   water (MAFR) the solar lines hardly stand out: the rms of ρw'' near them is
   1.03 times the level away from them, and 4 of the 16 `test` sequences have
   no excess at all.  The excess is then a small difference of two large
   numbers.
   - *As the rule is written, 121231 fails:* +19 %, with a 95 % interval from
     −3 % to +122 %.
   - *The rms near the lines itself does not change:* a ratio of 1.000, with
     an interval from 1.00 to 1.01.

   *Default: the gate report gives the fail first, as the rule stands.  Beside
   it, it gives the change of the rms near the lines, labelled as chosen after
   seeing the data.  You decide at the gate which one counts.*

>A. Ok, the default is fine

### Task 15 -- 2026-12-16 (Opus 5.5)

One question, on wording for the gate report (task 18).  Tasks 16 and 17 do not
need it.

1. **The Ring test comes out positive, but I do not think it is the Ring effect.**
   The task says that a significant positive slope means the Ring effect is in
   the residual.  The slope is significant at three of six lines (Ca H/K, the
   G band and Mg b).  Two things speak against that reading:
   - *The slope is far too large.*  Reflected sky can leave at most the
     line-filling that the sky itself has, and Ld shows less than about 2 % more
     than Ed.  The slopes are 0.22 to 0.70.
   - *It disappears when a rival is allowed for.*  A small additive light in Lu
     that is a fixed share of Ed, such as Raman scattering in the water or stray
     light, gives the same pattern.  With such a term in the fit, no line is
     significant.

   *Default: the gate report gives the positive test as written, and says that it
   does not show the Ring effect, for these two reasons.  Nothing is modelled.*

>A. Ok, the default is fine

### Task 18 -- 2026-12-16 (Opus 5.5)

The report is `gate_G3.md`.  **As the rule was fixed, G3 is not passed.**  Two of
the checks fail: 122304 loses 51 % of its line excess against a minimum of 54 %, and
the scale correction alone raises the excess of 121231 by 19 % against a limit of
5 %.  Everything else passes.  Four questions; Part C waits for the first three.

1. **122304: is `srf` accepted?**  All 30 `test` sequences improve and nothing else
   is harmed, but the gain is 3 points short.  Looked at afterwards, at most 59 %
   was possible, because 122305 at the same site keeps an excess with no SRF
   mismatch at all.
   - *A. Accept it, with the miss on record.*
   - *B. Revisit its E shape first.*  This could gain about 8 points at most, and
     tuning the shape on ρw'' would use up the `test` half.
   - *C. Leave 122304 on `linear`.*

   *Default: A.  The fixed minimum is not changed; the report and the technical
   note both say that it was missed.*

>A. Accept it, with the miss on record

2. **The four E ≈ L instruments: drop the scale correction?**  You were to decide
   which measure counts for 121231: the excess (+19 %, fail) or the rms near the
   lines (+0.5 %).  I now suggest a third way.  The scale correction raises that
   rms in 70 of their 95 sequences, by 0.2-1.3 % in the median, and gains nothing.
   Without it these instruments keep the current product exactly, and no harm is
   possible.
   - This changes a decision of gate G0, which applies the scale to every
     instrument.  On the narrow-E instruments it stays, since `srf` needs it.
   - I had given the rms change as 1.000 in "Task 13".  The table says 1.005.

   *Default: drop it on 121222, 121231, 122303 and 122305, in task 19.*

>A. Drop it on 121222, 121231, 122303 and 122305, in task 19

3. **Water vapour stays off by default?**  The fit changes the water bands by −2 to
   +4 % in single sequences, with no net gain.

   *Default: yes.  Task 19 still adds it as an option, with a note that it did not
   help here.*

>A. Yes, water vapour stays off by default

4. **Edits to `docs/wiggles_planning.md` §4.**  This page is public.  Not applied.
   They assume the defaults above.

   *(a) Gate G3, first sentence.*  Replace "(the noise row of
   `hypernet/wiggles/phase1_prediction.csv`, observable excess √(rms²_line −
   rms²_away) of ρw'' at h = 1 nm; e.g. 60–75 % at ΔFWHM 0.5 nm, ≈ 0 below
   0.1 nm)" with:

   > (the `realistic` rows of `hypernet/wiggles/phase3_prediction.csv`, observable
   > excess √(rms²_line − rms²_away) of ρw'' at h = 1 nm over five solar lines;
   > 66 % at ΔFWHM 0.4 nm, 73 % at 0.5 nm, 8 % at 0.1 nm; the gate asks for three
   > quarters of it)

   *(b) Metrics.*  Replace "corr(ρw'', Ed''/Ed), which should go to ~0" with:

   > corr(ρw'', Ed''/Ed) against the model irradiance, which should go to ~0
   > (against the measured Ed it stays near −0.2 even without an SRF mismatch)

   *(c) Metrics.*  Replace "the spectrum must not become smoother than the
   away-from-lines floor" with:

   > away from the lines the spectrum must not become smoother than the twin
   > experiment predicts, within 5 %

   *(d) Metrics, after the PANTHYR sentence.*  Add:

   > At 10 nm it cannot resolve the wiggles, so it can show harm but cannot confirm
   > the correction.

   *(e) After the Gate G3 paragraph.*  Add:

   > **Phase 3 outcome (2026-12-16):** G3 was not fully met. On the hold-out half,
   > `srf` removes 64 % of the line excess on 122302 (predicted 65 %), 56 % on
   > 120242 (4 sequences) and 51 % on 122304, where the minimum was 54 %.
   > Every sequence with an excess improves on these three. `ruddick2023` removes
   > none of it. The fluorescence peak and the water shoulders do not change. A
   > structure common to both instruments at VEIT, of unknown origin, limits what
   > 122304 can gain to about 59 %. `srf` is accepted for the three instruments
   > with this miss on record. On the other four the wavelength-scale correction
   > brought no gain (and failed the no-harm limit on 121231), so they keep linear
   > interpolation unchanged. Water vapour is not fitted by default.

   *(f) Gate G0, last sentence.*  Replace "the wavelength-scale correction handles
   it and is applied to every instrument" with:

   > the wavelength-scale correction handles it. After Phase 3 it is applied only
   > where `srf` is used

   *Default: apply (a) to (f).*

>A. Apply (a) to (f)

### Task 19 -- 2026-12-16 (Opus 5.5)

One question.  Task 20a (the outline) does not depend on it.

1. **O₂-A and O₂-B: linear or `srf`?**  You left this open until after G3 (Q&A
   "Task 8", question 2).  Until you decide, the snippet uses linear there.
   Roughness of ρw'' in each band with `srf`, relative to linear (`test` half,
   hold-out):

   | | O₂-A | O₂-B | sequences that improve (A / B) |
   |---|---:|---:|---:|
   | 122302 (30) | 0.71 | 0.70 | 97 / 100 % |
   | 120242 (4) | 0.94 | 0.89 | 75 / 100 % |
   | 122304 (30) | 0.99 | 0.99 | 57 / 57 % |

   - *For `srf`:* a clear gain on 122302, and no instrument is worse in the median.
   - *Against:* nothing is gained on 122304, where the worst tenth of the sequences
     gets 17-29 % rougher or more.  We also know that the model absorbs too much O₂
     (task 8).

   *Default: keep linear.  `srf` there stays available as `o2='srf'`.*

>A. Let's stay linear

### Task 20a -- 2026-12-16 (Opus 5.5)

**Proposed outline of the technical note.**  Nothing of it is written yet.  Please
change anything; questions follow at the end.

**Working title:** *Spectral wiggles in WATERHYPERNET water reflectance: cause,
correction and test on 224 HYPSTAR sequences.*

**The message, in four sentences.**  On three of seven instruments the irradiance
channel sees the solar lines more sharply than the radiance channel, by 0.4-0.5 nm,
and that makes most of their wiggles.  Putting Ed on the radiance grid with both
measured response functions removes half to two thirds of the wiggles near the solar
lines; interpolating with the irradiance response alone removes none.  On the other four
instruments the present linear interpolation is already right.  One of the two
main test instruments missed the target we had set beforehand, and the note says so.

**Form.**  About 10 pages, 8 figures, 5 tables.  Detail that only a maintainer needs
goes to the appendices.  Task numbers, gate names and prompt files do not appear; a "gate"
becomes "the criterion we fixed before the test".

| § | Section | What it says | Figures and tables |
|---|---|---|---|
| | Summary | The four sentences with numbers, and what we suggest to the HYPERNETS team | |
| 1 | The problem | What a wiggle is; how ρw is formed from two channels; the two candidate causes (pixel grid, response functions) | **Fig. 1:** one sequence at a solar line: E, L and their ratio (model irradiance, no measured data) |
| 2 | Data | 224 L1A sequences, 5 sites, 7 instruments; Release 2; Joel's lamp data; how the sequences were split into a half to calibrate and a half to test | **Table 1:** sequences per instrument and site |
| 3 | Diagnosis | Response functions from the solar lines; agreement with the lab; flat-topped E; stable over sun angle, sky and recalibration; share of the wiggles each cause explains | **Fig. 2:** FWHM(λ) of E and L, narrow-E against E ≈ L.  **Fig. 3:** share explained by each cause.  **Table 2:** widths, differences and method per instrument (the final table) |
| 4 | The correction | One formula, three methods; model irradiance; wavelength scale; bands left on linear | **Table 3:** the methods and what each assumes |
| 5 | What to expect: the twin experiment | Simulated scenes with known truth; predicted gain against the width difference; what a wrong shape or scale costs | **Fig. 4:** predicted reduction against ΔFWHM |
| 6 | Test on real data | 6.1 the criterion, fixed beforehand.  6.2 the result, the miss included.  6.3 before and after.  6.4 real features unchanged.  6.5 why 122304 falls short (found afterwards) | **Fig. 5:** measured against predicted, with the criterion.  **Fig. 6:** ρw and ρw'' before and after, three sequences (clear, dark, turbid).  **Fig. 7:** the 683 nm peak and the smoothness check.  **Table 4:** hold-out score per instrument, all seven |
| 7 | Uncertainty | What is propagated into Ed, near and away from the lines; what is not in the budget | **Fig. 8:** u(Ed) against wavelength by source.  **Table 5:** the budget |
| 8 | Using it | What the processor change is, and how it behaves without it; which instruments change; options that are off | Short code block |
| 9 | Limits and open questions | See below | |
| A | Appendix: the window pattern | The 0.12 nm structure common to all instruments, removed but not fully explained | 1 figure |
| B | Appendix: checks that decided nothing | Water vapour, O₂ bands, the Ring effect, PANTHYR | |
| C | Appendix: reproducing it | Scripts, tables, data location | |

**§9, limits, stated plainly:**
- 122304 gained 51 % against a target of 54 %; structure common to two instruments at
  VEIT, cause unknown, limits it to about 59 %;
- 121231 failed the no-harm test of the wavelength-scale correction, so that
  correction is not applied to the four E ≈ L instruments;
- 120242 rests on few sequences (5 for the table, 4 for the test);
- widths beyond 865 nm are extrapolated;
- nothing independent confirms the corrected ρw, because PANTHYR is too coarse;
- why three instruments have a narrower E is unknown.

**Two things need work before the text:**
- *The uncertainty budget exists for the September VEIT sequence only.*  In 20b I would
  run it on the narrow-E instruments with the final table.  It leaves out the choice of
  window weights, the flat-top exponent and errors in the O₂ model; I would estimate
  those separately and list them.
- *The figures.*  The existing ones are working figures with our own labels.  I would
  redraw all of them in one script, `hypernet/wiggles/note_figures.py`.

**Questions**

1. **Where does the note live?**  One thing to know first: `docs/provenance.md` calls the
   GitHub repository public.  So `reports/` is public too, as soon as you push.  It is only
   less visible than the website.
   - *A. `reports/wiggles_technical_note.md`.*  Not on the website.  It can move to
     `docs/` once Kevin and Joel agree.
   - *B. `docs/` now.*  On the public website straight away, before they have seen it.
   - *C. Outside git* until they agree, and sent as a file.

   *Default: A, but not pushed until Kevin and Joel have read it and agreed.*

>A. A, and I will push it before sharing with Kevin and Joel.  And will update it after they read it as need be.

2. **Figure 6 shows delivered spectra.**  You said they go into the report.  Kevin's L1A is
   unreleased, though, and a pushed figure is public.  The same holds for a figure that is
   already committed, `figs/phase2/veit_three_methods.png`, from Kevin's September
   sample.
   - *Default: Figure 6 is in the note Kevin and Joel get.  I keep the image file outside
     git until Kevin says it may be public, and the reply in task 21 asks him, also about
     the September figure.  As before, I write it and do not open it.*

>A. Ok, we will not push Figure 6 yet.  I can share that separately with them. But do generate it

3. **How much do we say about the missed target?**  *Default: in the summary, in §6.2 and
   in §9, with the fixed number, and the explanation marked as found afterwards.*

>A. This is fine

4. **Length and depth.**  *Default: about 10 pages with three appendices.  The alternative is
   4 pages for the HYPERNETS team and a longer supplement.*

>A.  10 pages is ok, provided the Summary is extensive.  Folks will mainly read that and look at the Figures.

5. **Requests to RBINS in the note?**  Asks #3-#5 of the interim report (hardware, stray
   light, processor) may be dropped.  *Default: the note makes no requests.  §8 says what the
   change would be and §9 names the open questions; any request goes in the reply, which you
   decide in task 21.*

>A.  The default is fine

### Task 21 -- 2026-12-16 (Opus 5.5)

Q1.  `docs/wiggles_interpolate.md` goes on the public website when it is pushed to the
branch Read the Docs builds.  Its section "What to expect" gives the three held-out scores
from the technical note (64, 51 and 56 %), which rest on Kevin's unreleased delivery.  May
they be public before Kevin and Joel have seen them?  *Default*: the section stays in the
page, and you push the page only after the reply (now Task 23) is sent.

>A. Default is fine.

## Logs

### 2026-12-15 -- Doc created (Fable)

- Written from `wiggles_prompts.md`, Q&A "Picking up #1" to "#3", after
  JXP's answers.  Nothing here has been run.
- Tasks 9-14 of `wiggles_phase0_prompts.md` and tasks 1-12 of
  `wiggles_phase3_prompts.md` are deprecated in favour of this doc.

### 2026-12-15 -- Setup #0 (Opus 5.5)

- Read the Context above, "Picking up #1" to "#3", `gate_G0.md`,
  `gate_G1.md`, `phase2_exit.md`, the deprecated tasks of the Phase 0 and
  Phase 3 docs, Joel's answers and the five `phase0b_*.py` scripts in full.
  Also read `whn_l1a.py`, `whn_srf.py`, `emod.py`, `srfcal.py`,
  `srftable.py`, the snippet, `phase2_srf_table.py` and
  `phase2_wavescale.py`, and parts of `srf.py` and `edinterp.py`.
- Wrote "Setup #0" in the Q&A: eight questions, each with a default.
- **No code was written, nothing was fitted and no tests were run.**
- Data handling:
  - The only delivered files opened were the four of one VEIT sequence,
    through `inventory()` of the existing `wavecal/delivery_examine.py`.  It
    printed dimensions, variable and attribute names and a few attribute
    values.
  - Seven public processor files (and the file list) were fetched from GitHub at
    `9a12819a` to a temporary folder.  The requests named only the public
    repository paths.
- Learned:
  - ε (the NIR similarity correction) is computed from Ed_L, so it changes
    with the interpolation method.  It does not affect ρw'';
  - L2A is the mean of the per-scan reflectances over scans without any of
    seven flags;
  - the processor interpolates E / cos(SZA) in time, which
    `whn_l1a.interp_in_time` does not;
  - the delivered L1C has `epsilon_NIR`, `_NIRC`, `_SWIR` and `_SWIRC`,
    which the public code read here does not write, so version 2.1.0 is
    ahead of the public repository;
  - the 0.5 χ² threshold of the E-shape rule comes from lamp lines.  The
    VEIT solar fit gave 0.89, so the rule would return "Gaussian" almost
    regardless of the shape;
  - Ld / Ed has a real O₂-A feature that depends on air mass, so it cannot
    isolate a model error;
  - `emod_for` rounds both the SZA and the water-vapour column;
  - the snippet's `linear` applies the wavelength-scale correction, unlike
    the processor's.
- Next: JXP's answers, then task 1.

### 2026-12-15 -- Setup #0b (Opus 5.5)

- Read JXP's answers to Setup #0.  All eight defaults are accepted, with two
  additions: the figures of delivered spectra go into "the Report", and the
  G3 percentages are to be reconsidered if we fail.
- Checked the accepted defaults against `phase1_twin_metrics.csv`,
  `phase1_prediction.csv` and the code that wrote them.
- Wrote "Setup #0b" in the Q&A: three further questions, each with a
  default, and two readings of the answers.
- **No code was written, nothing was run and no delivered file was opened.**
  The task text above is unchanged.  Where it differs from the Q&A (tasks 8,
  9, 12, 14, 17 and 18), the Q&A answers take precedence.
- Learned:
  - a perfect `srf` correction also lowers ρw'' away from the ten lines, by
    13 % in the noisy 122304 twin, so a two-sided 5 % limit would fail it;
  - the twin's `all` score covers only 400-900 nm.  It leaves out H₂O
    936 nm and nearly all of Ca H/K, which need their own score;
  - structure left by an SRF error in O₂-A also grows with air mass, so
    growth alone does not implicate the model.
- Next: JXP's answers, then task 1.  Task 1 depends on none of the three
  questions.

### 2026-12-15 -- Task 1: index and split (Opus 5.5)

- JXP accepted all three defaults of Setup #0b in the conversation; recorded
  in the Q&A.
- Refreshed `hypernet/wiggles/phase0b_index.py` and ran it:
  - new `assign_split`, `table_set` and `halves`;
  - dropped the L2B sky fallback;
  - the parquet gains `split`, `in_table` (the sequences the `cal`-half SRF
    table is built from) and `table_flag`.  Tasks 3-10 should use these.
- **Matching: 224 of 224, all complete.**  No instrument, calibration-date or
  azimuth mismatches.  The cal-file attribute bug is on every sequence.  The
  VEIT sample of 2026-06-04 is indexed as `extra`, with split `none`.
- **Split:** 113 `cal` and 111 `test`.

  | split | clear | cloudy | overcast | broken | all |
  |---|---:|---:|---:|---:|---:|
  | cal | 83 | 17 | 1 | 12 | 113 |
  | test | 82 | 12 | 2 | 15 | 111 |

- **Clear `cal` sequences per instrument and calibration period.**  Every
  group has at least 3, so no cloudy sequences were added and nothing is
  flagged:

  | instrument | RAD cal date | clear `cal` | SZA (°) |
  |---|---|---:|---|
  | 120242 | 2024-11-08 | **3** | 31-51 |
  | 121222 | 2021-10-05 | **3** | 37-47 |
  | 121222 | 2025-03-25 | 4 | 27-57 |
  | 121231 | 2021-10-05 | 13 | 26-71 |
  | 122302 (BEFR + THFR) | 2023-01-27 | 24 | 22-69 |
  | 122303 | 2023-01-27 | 6 | 23-38 |
  | 122304 | 2023-01-27 | 8 | 25-73 |
  | 122304 | 2024-11-08 | 12 | 23-71 |
  | 122305 | 2023-01-27 | 10 | 29-73 |

- Outputs: `request_index.parquet` (outside the repo), and the committed
  `phase0_delivery_summary.csv` and `l1a_split.csv`.  The old summary, which
  predates the delivery and shows zero delivered, is kept as
  `phase0_delivery_summary_pre_l1a.csv`.
- New `hypernet/tests/test_l1a_split.py` (3 tests).  `pytest -q`: 159 passed.
- Learned:
  - 120242 and 121222 (2021) sit exactly at the minimum of 3.  If one of
    those fits fails in task 3, the group falls below it, and the cloudy
    sequences (2 each) are the reserve;
  - the halves are similar but not identical.  The largest differences in
    median SZA are at GAIT 121222 (54° against 41° after the recalibration,
    46° against 39° before);
  - 10 of the 111 `test` sequences share a day and request row with a `cal`
    one, so they are not fully independent.  Task 17 can check that leaving
    them out does not change the result.
- Next: task 2.

### 2026-12-15 -- Task 2: the E epochs are verified (Opus 5.5)

- `labcal.PROCESSOR_EPOCH`: `E` is now `verified` on the six instruments that
  were `inferred_L`.  The comments there and at `CROP_EPOCH` give the
  evidence, including 120242's 1539-px E window.
- `hypernet/data/lab_wl_coefs.csv` carries the same flag in its
  `processor_status` column.  I changed those six values in place; the
  coefficients are untouched.  No `_pre_l1a` copy was kept, because no number
  changed.
- Noted in the docstring of `lab_inversion_check.py` that the E epochs have
  since been verified directly.  Its code and results are unchanged.
- New Tier-2 test `test_grid_for_reproduces_delivered_l1a` in
  `test_labcal.py`.  It takes the first sequence of each of the ten request
  rows, not just one per instrument, so both calibration periods of 121222
  and 122304 are covered.  It checks the pixel count and ≤ 1e-4 nm for E and
  L.
- Reran `wavecal/delivery_examine.py` on all 224 sequences.  Largest
  difference from `grid_for`: 2.5e-5 nm for E (122304) and 3.9e-5 nm for L
  (120242).
- `pytest -q`: 160 passed.
- This settles the "E wavelength grids" item of `gate_G0.md` ("What the L1A
  delivery must still confirm").  The report itself is rewritten in task 11.
- Next: task 3.

### 2026-12-15 -- Task 3: SRF fits on the native grids (Opus 5.5)

- **Run.**  `phase0b_fit_all.py` is rewritten (parallel, `--per-scan`,
  `--summary`), on the new `whn_srf.fit_sequence_full`.  225 sequences: the
  224 requested and the VEIT extra (split `none`).  All fitted, 0 failed, so
  120242 and 121222 (2021) keep their 3 clear `cal` sequences and no cloudy
  ones are needed.
- **Per-pixel error.**  The standard deviation over the scans after each is
  flattened by a 20-px running mean; divided by √n for the mean spectrum,
  undivided for one scan.  From 6 scans this error is itself noisy, so a
  perfect model has a mean χ²_ν of 5/3, not 1.  Model errors are scaled by
  √χ²_ν.
- **Fits.**  E: Gaussian, super-Gaussian at the lab p, and with p free.  Ld and
  Lu: Gaussian, p free, and Gaussian with the veil free.  Median χ²_ν over
  the windows:

  | channel | Gaussian | lab p | free p | free veil |
  |---|---:|---:|---:|---:|
  | E | 3.95 | 3.47 | 3.28 | |
  | Ld | 2.99 | | 2.85 | 2.60 |
  | Lu | 2.89 | | 2.77 | 2.43 |

  With the veil free only 82 % (Ld) and 77 % (Lu) of the windows give a valid
  fit, against ≥ 96 % for the others.
- **Free p** (median over windows, clear `cal`):
  - Ld and Lu are 1.98-2.23 everywhere, so the Gaussian holds for L;
  - narrow-E instruments: 2.49 (120242, lab 2.53), 2.81 (122302, lab 2.93),
    2.48 and 2.39 (122304, lab 2.76 and 2.80);
  - the others: 2.00-2.25.  The quartiles are about ±0.4 wide, and the
    decision belongs to task 8.  122303's lab p is 3.00, against 2.25 here.
- **Wavelength scale.**  Shift and stretch are stored with and without the
  common window pattern, and so are the per-window offsets.  That pattern was
  built from the L2 spectra of both halves, so its numbers are provisional
  until task 7.  Clear `cal` medians without it: |shift| ≤ 0.09 nm, and
  stretch positive everywhere (0.03-0.24 nm per 240 nm).
- **L1A against L2**, `l1a_vs_l2_fwhm.py` → `l1a_vs_l2_fwhm.csv`: the 18
  Release 2 rows, same clear sequences and same statistic, plus the Gaussian
  fit of the 4 super-Gaussian rows.  The L2 side reproduces the table's
  coefficients.  Median difference over 400-680 nm, L1A − L2 (nm):

  | instrument, RAD cal | E | Ld | E, equal weights | Ld, equal weights | ΔFWHM L2 → L1A |
  |---|---:|---:|---:|---:|---|
  | 120242, 2024-11 | −0.003 | +0.008 | −0.010 | +0.001 | 0.35 → 0.35 |
  | 121222, 2021-10 | **+0.073** | +0.090 | +0.002 | −0.025 | −0.06 → −0.05 |
  | 121222, 2025-03 | −0.029 | +0.073 | −0.026 | −0.005 | −0.05 → +0.05 |
  | 121231, 2021-10 | +0.026 | +0.016 | −0.005 | −0.031 | 0.03 → 0.02 |
  | 122302, 2023-01 | +0.008 | −0.009 | −0.015 | −0.018 | 0.44 → 0.40 |
  | 122303, 2023-01 | +0.030 | −0.046 | −0.018 | +0.013 | **0.17 → 0.08** |
  | 122304, 2023-01 | +0.023 | −0.012 | −0.020 | +0.000 | 0.49 → 0.47 |
  | 122304, 2024-11 | −0.012 | −0.018 | −0.018 | −0.033 | 0.39 → 0.36 |
  | 122305, 2023-01 | −0.025 | −0.038 | −0.020 | −0.015 | 0.03 → 0.02 |

  - **Verdict on the 0.07 nm tolerance: 8 of 9 E rows pass; 121222 (2021)
    fails, at +0.073 nm.**  If 400, 550 and 700 nm must each pass too, 121222
    (2025) also fails (+0.089 at 400 nm, −0.081 at 700 nm), so 7 of 9.
  - **One class flip: 122303, srf → linear.**  This is the lab's answer (−0.02
    nm), which the table already uses, so the method in use does not change.
  - **The failures come from the quadratic, not the spectra.**  The
    per-sequence widths agree to ≤ 0.011 nm in all 18 rows (121222 in 2021:
    E −0.008 ± 0.009).  The table weights each window by the scatter of a few
    sequences; with equal weights every E row is within 0.027 nm, and 122303
    is linear from L2 as well (0.02 nm).  This check was made after seeing
    the failure.  Q&A "Task 3" asks what task 10 should use.
- Tests: two new in `test_whn_srf.py` (a synthetic E and L with known shape and
  width, and the batch worker on the VEIT sequence).  `pytest -q`: 162 passed.
- Outputs in `$OS_COLOR/hypernet/wiggles/phase0/`: `line_fits`,
  `template_fits`, `srf_models`, `scale_fits`, `scale_windows`, `scan_lines`,
  `scan_template`, `scan_models`, `template_fits_unweighted` (`.parquet`) and
  `fit_status.csv`.  The old VEIT-only files are kept as `*_pre_l1a`.
- Learned:
  - the L2 route was sound.  Resampling E onto the L grid, modelled in the
    fit, biases the width by ≤ 0.011 nm.  The +0.03-0.12 nm bias in E seen on
    the one VEIT sequence in Phase 0 does not hold across the delivery, so
    dropping `delta_fwhm_l1a_est` in task 10 is right;
  - `srf_models.parquet` now has several models per sequence and channel.
    `method == 'template'` is still the Gaussian one, as the older scripts
    expect.
- Next: task 4.

### 2026-12-15 -- Task 4: stability (Opus 5.5)

- Read JXP's answer on Task 3: **equal window weights** in task 10.  I used
  them here too.
- `phase0b_stability.py` is refreshed and run on 225 sequences, both halves
  (it tests the instruments and builds nothing).  Widths are Gaussian, veil 0.
- **Two measures of width.**  For a single sequence, the equal-weight
  quadratic is noisy, because one poor window moves it.  So every test is also
  made on the *width anomaly*: the median over the windows of FWHM minus the
  clear-sky median of that window in its group.
- **Verdict: every group passes 0.2 nm.**  Largest sd over 400, 500, 600 and
  700 nm, over the 9 instrument × calibration groups:

  | channel | quadratic, equal weights | quadratic, fit weights | width anomaly |
  |---|---|---|---|
  | E | 0.064-0.114 | 0.056-0.117 | 0.014-0.021 |
  | Ld | 0.080-0.169 | 0.077-0.111 | 0.014-0.029 |
  | Lu | 0.086-**0.195** | 0.074-0.181 | 0.018-0.033 |

  - The criterion is on the sd.  The full range of the single-sequence curves
    does exceed 0.2 nm (up to 0.96 nm, 122305 Lu at 700 nm).  The range of
    the anomaly is at most 0.16 nm, so those extremes are fit noise.
  - The L − E offset has an sd of 0.017-0.037 nm.
- **Trends.**  SZA and `ld_ed_750` fitted together, pooled over the groups:
  - *SZA:* E +0.002 ± 0.001 and Ld +0.004 ± 0.001 nm per 10°.  Negligible.
  - *Sky, E:* none (−0.004 ± 0.003 nm per 0.1 of the index).
  - *Sky, Ld:* −0.012 ± 0.003 with the veil at 0 and −0.003 ± 0.003 with it
    free.  Lu is the same: −0.016 ± 0.004 and −0.006 ± 0.004.  This supports
    Phase 0's reading: in-filling of the lines (the Ring effect) absorbed as
    width.  It is about 0.03 nm from clear to overcast, smaller than the
    0.05-0.10 nm found from L2.
  - *The Ld − E offset falls with cloud,* −0.024 ± 0.003 nm per 0.1, so about
    0.07 nm from clear to overcast.  Lu − E does not (−0.001 ± 0.002).  It
    is too large to ignore for the wavelength scale under cloud: for task 7.
  - *Season and time:* a few slopes pass 3σ, on Ld or Ld − E only, none on
    E.  With this many slopes tested I read nothing into them.
- **Pairs** (per-window medians, bootstrap errors, all sequences; nm):

  | pair | E | Ld | Ld or E offset |
  |---|---:|---:|---|
  | 122304 recalibration | **+0.024 ± 0.009** | −0.019 ± 0.012 | Ld +0.043 ± 0.008 |
  | 121222 recalibration | −0.045 ± 0.015 | −0.001 ± 0.015 | none |
  | 122302, THFR − BEFR | +0.002 ± 0.007 | −0.027 ± 0.010 | none above 2.3σ |
  | 122305 − 122304 (VEIT) | +0.36 ± 0.01 | −0.020, −0.004 | |
  | 120242 − 121222 (GAIT) | −0.556 ± 0.019 | −0.058 ± 0.017 | |
  | 122303 − 121231 (MAFR) | −0.113 ± 0.022 | −0.161 ± 0.017 | |

  - The 122304 E jump of +0.03 nm is confirmed (2.7σ), as is a new −0.045 nm
    on 121222 E (3σ).  Both are below plan §4's 0.1 nm.  Task 6 looks for a
    cause.
  - The same instrument at two sites has the same E.  Two instruments at one
    site differ as their SRFs do.  So the width belongs to the instrument.
- **Scan to scan.**  The sd of the six scans is 0.07-0.21 nm at 400-700 nm,
  for the quadratic.  Averaged over six, it explains a median of 31 % of the
  variance between sequences (11-112 %).
- **`broken` sky:** E −0.009 ± 0.005 nm against clear; Ld −0.023 ± 0.005 with
  the veil at 0, −0.004 ± 0.007 with it free.  Only 3 sequences are overcast.
- **Ld against Lu:** Lu − Ld = +0.023 ± 0.003 nm over all windows, +0.038 ±
  0.003 nm below 500 nm and −0.043 ± 0.010 nm above 600 nm.  With the veil
  free the first two become −0.005 ± 0.004 and −0.010 ± 0.004 nm, so in the
  blue this is in-filling too and one L SRF serves both.  The red difference
  stays (−0.049 ± 0.015) and is not explained.
- **Low-sun E.**  SZA 65-74° (42 sequences): FWHM_E(410) is 0.013 ± 0.004 nm
  wider than the group median, and blue S/N is at least 330.
  `calibrate_srf`'s S/N limit (100) is sound but never reached.  Its 0.05 nm
  error limit flags 20 % of good sequences.  Q&A "Task 4" proposes 0.07 nm.
- Outputs: `phase0_stability{,_trends,_joint,_pairs,_pairs_windows,_scans,`
  `_sky,_lu_ld,_lowsun,_noise}.csv` and five figures in `figs/l1a/`.  The old
  one-sequence tables are kept as `*_pre_l1a.csv`; they hold no spread to
  compare with.
- Tests: new `test_l1a_stability.py` (3 tests).  `pytest -q`: 165 passed.
- Learned:
  - widths of single sequences should be compared window by window.  The
    fitted curve adds about 0.1 nm of noise;
  - FWHM_E is the steadiest quantity: one table value per instrument and
    calibration period is enough, for any sky and SZA.
- Next: task 5.

### 2026-12-15 -- Task 5: the H1/H2 budget (Opus 5.5)

- Read JXP's answer on Task 4 and applied it: `srfcal.MAX_FWHM_ERR` is now
  **0.07 nm** (S/N 100 kept).  `phase0b_stability.py` keeps its own 0.05 so
  that the task 4 tables can be reproduced.
- `phase0b_budget.py` is refreshed and run on 225 sequences, 0 failures.
- **The comparison with task 8f.**
  - The delivered L2A is **bit-identical to Release 2** on all 224 sequences.
    So the measured side is the same data, and the 8f ratios carry over
    exactly: narrow-E over E ≈ L is 2.4 at Ca H/K, 3.1 at the G band, 2.3 at
    Hβ, 1.6 at Mg b, 0.9 at Na D and 1.3 at Hα.  This confirms 8f but is not
    an independent repeat of it.
  - What is new is the prediction, from native E.  H2 moves by ≤ 3 % at
    Ca H/K, the G band and Hβ, and by 5-11 % at Mg b, Na D and Hα.  8f did
    not give H1: it is 0.0003-0.0018 (relative rms), at the narrow-E
    instruments 4 to 50 times below H2.
- **A correction to Phase 0.**  `reflectance` = `reflectance_nosc` − ε, and an
  error in Ed multiplies `nosc`, so the wiggle scales with `nosc`.  Phase 0 scaled
  its prediction with `reflectance`, which is too low in dark water (at
  Ca H/K on 122302 it is 63 % of `nosc`).  This explains most of 122302's
  puzzling α₂ of 1.4-1.5: at Ca H/K its amplitude ratio falls from 1.91 to
  1.14.  The frozen interim report keeps the old number; the gate report and
  the technical note should use the new one.
- **The ρw'' budget** (`cal` half only, 113 sequences).  The prediction now
  comes from the template SRFs (clear `cal`, equal window weights, E with the
  shape of today's table).  Medians, narrow-E instruments:

  | line | measured / quiet level | H2 / measured | H1 / measured | amplitude, measured over H1 + H2 | left after removing H1 + H2 |
  |---|---:|---:|---:|---:|---:|
  | Ca H/K | 7.5 | 0.85 | 0.03 | 1.09 | 51 % |
  | G band | 4.9 | 0.71 | 0.02 | 1.24 | 55 % |
  | Hβ | 3.0 | 0.63 | 0.02 | 1.22 | 66 % |
  | Mg b | 2.6 | 0.84 | 0.06 | 0.95 | 69 % |
  | Na D | 1.7 | 0.65 | 0.10 | 1.03 | 76 % |
  | Hα | 1.1 | 0.52 | 0.11 | 0.84 | 88 % |

  - **H2 dominates; H1 is small** and partly cancels it.  Removing H1 alone
    makes things slightly worse.  The wavelength scale (H3) is as small as H1
    and changes what is left by ≤ 1 %.
  - **The amplitude is right (0.84-1.24) but half or more remains.**  The
    shape correlates at 0.86 (Ca H/K) down to 0.48 (Hα).
  - **E ≈ L instruments:** H1 + H2 is 0.06-0.18 of the measured rms, and
    removing it changes nothing (99-101 % left).  Their line structure has
    another cause.
  - **By water type** (all narrow-E): clear (GAIT, VEIT) 51 % left at Ca H/K and
    55 % at the G band; dark (BEFR, THFR) 57 % and 55 %.  Turbid (MAFR) has
    only E ≈ L instruments, and a quiet level six times higher.
- **What is left looks like a floor both kinds of instrument share.**  At the
  same site, the narrow-E remainder is 1.2-1.9 times everything measured on
  the E ≈ L instrument at VEIT (2.2-2.5 before, except Hα), and 0.5-1.5 times
  at GAIT.  So part is common and not from the SRFs.  I did not test whether
  it is noise or fixed structure.
- **A warning for gate G3.**  G band to Hα together, `cal` half, the predicted
  H1 + H2 removed: the excess over the quiet level falls by a median of 54 %
  on 122302, **41 % on 122304** and 46 % on 120242, and every sequence improves.  The G3
  threshold is about 40 % at ΔFWHM 0.4 nm and 46 % at 0.5 nm, so 122304
  (0.36-0.54 nm) is at the threshold.  This is a forecast: the `srf` method was not run,
  the gate's excess is defined against the away-from-lines level, and the
  Phase 1 yardstick is still to be rerun for these lines.  The thresholds
  stay as fixed.
- The ρw'' prediction was not computed for any `test` sequence, and no other E
  shape was tried, so G3 and task 8 stay clean.  The Phase 0 metrics cover
  all sequences, as 8f did.
- Outputs: `phase0_budget{,_summary,_by_line,_pairs,_rho2,_floor,_forecast}`
  `.csv`, `figs/l1a/budget.png`; `budget_{lines,rho2}.parquet` outside the
  repo.  The old one-sequence tables are kept as `*_pre_l1a.csv`.  New
  `test_l1a_budget.py` (3 tests).  `pytest -q`: 168 passed.
- Learned:
  - task 12 can check its `linear` against Release 2 as well as the delivery;
  - any relative ρw metric must use `nosc`, also in tasks 13-17.
- Next: task 6.

### 2026-12-15 -- Task 6: the public cal files (Opus 5.5)

- **Fetched** the 14 v2.1 files at commit `9a12819a` to
  `$OS_COLOR/WATERHYPERNET/cal_v2.1/`.  The requests named only the public
  repository path.  Sizes and git blob hashes match GitHub's tree.  SHA-256
  (also in `phase0b_calfiles.SHA256`, checked on every run):

  ```
  5b5be1db521faba872a2b10a348193459c00a25dbbbb3fc8089421bd0cd40be3  120242_RAD
  42880efa8cdf3e34126f33b28db5fc871125cc965998233288d233828cbc9baf  120242_IRR
  275044c3b3615a52ee2c704bc1253104c9213e71c926bbcfafd1bd14c7db2eb2  121222_RAD
  907d4ce37ce12147216a6f9e79b1fa117adfe0c83186992cd217943a27cad077  121222_IRR
  a44288d48e6a85c08efb2fa34988dcd9c2ddad8b937254a644ce01dd03125c07  121231_RAD
  2e4ea427a57cdd5278f308c8fae5f617e6a33ddb2fff07691798728c1fee5412  121231_IRR
  ff02f38f9a1b297b89e29db74884266b099fdf8a82db5949d5bff8f4d406f1f6  122302_RAD
  2861aee948cd82701e56369f0a467aebfa4181102b746b3e1c219fa78f3fe5f7  122302_IRR
  88b8eeeb5aae329103279b694df70a9ad32057d84d8807c2a3c089881ad4b510  122303_RAD
  83cd604258d4ebd701d0f856f6176eb9244e470afd605db238bbbdeafaffffec  122303_IRR
  9b29ce5fb26f9e79969fae0cb1d63096df5eefe59e44594e60d40dea45806151  122304_RAD
  0334745a42aa8cee0a1ce63032cbd85d81cb08b1286e71505a7a6362031d10b2  122304_IRR
  345db43e53f89f63acb543eb29a09cae3043e0ca52f5672fd3d331094b96b6d6  122305_RAD
  900a3d06a42a020d058b90deb0b4b14eaba33a4b25a6ab9a3145461d82e7dcbe  122305_IRR
  ```

- **Wavelengths: the coefficients match `lab_wl_coefs.csv`** for every date in
  every file, at the files' float32 precision.  The latest date is the epoch
  the processor used in all seven instruments.  The `2024_09` lab polynomials
  of 122302 and 122304 are not in v2.1.
  - **A trap:** the `wavelength` array in the 120242 files is the `2020_09`
    scale, 0.72-0.73 nm from the `2024_05` scale the processor uses.  Use the
    coefficients, not the array.  For the other six the two agree to the
    array's 0.01 nm rounding.
- **No SRF.**  All files hold the same 14 variables, with no `bandwidth`, SRF or
  line-spread variable.  The only related attributes are nominal and identical
  in all 14: "custom 25 um slit width for the VNIR spectral region" and
  `rad_vis_head_spectral_resolution = 3`.  Nothing separates the narrow-E
  instruments from the others.
- **Calibration dates:** of the 18 instrument/channel/date combinations in the
  delivery, 12 are in v2.1.  The six missing are the recalibrations:
  120242 (2024-11-08 L, 2024-11-12 E), 121222 (2025-03-25, 2025-03-24) and
  122304 (2024-11-08, 2024-11-12).  The delivery therefore used later files.
- **The 122304 E jump is not explained.**  v2.1 stops at January 2023 for this
  instrument, so it cannot show the recalibration itself.  I refitted a
  synthetic E with each input altered, to see what could move the width:

  | possible cause | change in FWHM_E (nm) |
  |---|---:|
  | **measured (task 4)** | **+0.024 +- 0.009** |
  | new gains (120242's six successive pairs as stand-in) | -0.008 to +0.003 |
  | new dispersion, `2023_01` to `2024_09` | -0.0001 |
  | lab lamp-line widths, same epochs (4 lines) | +0.002 to +0.005 |
  | nonlinearity correction left out, peak 20000 counts | +0.004 |
  | nonlinearity correction left out, peak 40000 counts | +0.025 |

  - Gains, dispersion and a real change of SRF are each too small, with the
    caveat that 122304's own new gains were not available.
  - Only nonlinearity reaches the size, and only if the correction were
    dropped entirely at high counts.  The files give no sign of that: they
    hold one set of coefficients (2022-12-27).  A later revision can't be
    excluded.
  - The jump is 2.7 sigma and well below the plan's 0.1 nm, so it may be partly
    chance.  The 121222 E jump (-0.045 +- 0.015 nm) is unexplained too.
- Outputs: `phase0_calfiles{,_variables,_dates,_jump}.csv` (no earlier committed
  versions to keep).  New `test_calfiles.py` (2 tests).  `pytest -q`: 170 passed.
- Learned:
  - **a lead for task 7:** changing only the gains moves single windows by
    0.04-0.10 nm in width and 0.02-0.06 nm in centroid (sd over the windows),
    though the median barely moves.  Gain fine structure of ~1e-3 rms is
    enough.  It could feed the common window pattern (~0.12 nm rms); whether
    it does is not tested;
  - the gains needed to settle the jump are those of the 2024-11 files, which
    are not in the public v2.1 set.
- Next: task 7.

### 2026-12-15 -- Task 7: the common window pattern (Opus 5.5)

**Verdict: the pattern is fixed in wavelength, not in pixel.  Water vapour lines
explain a third of its variance in E and half in Ld.  The rest is a common
0.2-0.5 % residual, the size of the HSRS's own stated uncertainty.  That is
the leading candidate, not a proven cause: an open item for the technical
note.**

`hypernet/wiggles/l1a_window_pattern.py`: the 113 `cal` sequences, refitted on
their native grids (within 0.0004 nm of task 3's offsets, median).  Patterns
are medians over the 83 clear ones, about an equal-weight straight line.
"Strong" windows are the 15 of 27 whose solar lines fix a centroid well.

- **Native E shows it on its own, and in every scan.**
  - E alone: 0.111 nm rms; Ld: 0.136; correlation between the two 0.92.
  - Between instruments and channels the correlation is 0.67, and 0.88 over
    the strong windows.
  - A single scan correlates with it at 0.80 (E; 5th percentile 0.55) over
    the strong windows.  Scans of one sequence differ by 0.07 nm.
  - So the L2 resampling did not make it.
- **Wavelength, not pixel.**  The same pixel lies up to ~1.6 nm apart on two
  grids.  I aligned the residual spectra of each pair and compared the lag with
  that of fixed pixels: slope 0 means wavelength, 1 means pixel.  The slope is
  **0.04** (390-570 nm) and **0.02** (580-690 nm) over 149 pairs.  The test can
  see pixels: with the gains undone the slope is 0.39 and 0.54.
- **Water vapour: yes.  Air mass and sky class: no.**
  - At 505 and 605 nm the E offset follows the slant water vapour, by
    −0.057 ± 0.005 and +0.048 ± 0.007 nm per 10 mm (the spectra hold 9-82 mm).
  - Water vapour, O₂ and O₃ in the reference remove both trends and 33 %
    (E) and 48 % (Ld) of the variance.  E falls to 0.091 nm rms.  Water does
    nearly all of it.
  - After that no window of E follows water, air mass or the sky index at 4σ.
    One window each of Ld and Lu follows air mass.
- **What is left** (E, strong windows 0.091 nm) is led by 415 nm (−0.21), 555
  (+0.23), 585 (+0.13) and 865 (−0.13).  As a spectrum it is 0.35 % rms, shared
  by all instruments, and E and Ld agree at 0.71.  The rms is 0.5 % at
  390-460 nm and 0.2 % at 460-690 nm; the HSRS file states 0.5 % and 0.3 %.
- **Ruled out, or not supported:**

  | candidate | evidence |
  |---|---|
  | L2 resampling | present on native E and Ld |
  | detector, or gain structure fixed in pixel (the task 6 lead) | fixed in wavelength; undoing the gains doubles it (0.12 to 0.25 nm) |
  | Ring effect, cloud | no window follows the sky index; as strong in E as in Ld |
  | an SRF shape error common to all (width, asymmetry, kurtosis) or a veil | explains nothing in windows left out of the regression (R² < 0); Phase 2 agrees |
  | line positions in HSRS | Kurucz (2005) is no better: 0.124 nm in the strong windows, much worse in the weak ones |
  | a smooth curvature within windows | partly: a quadratic baseline gives 0.078 nm in the strong windows but 0.129 in the weak ones |

- **Remains possible:**
  - the HSRS's fine-scale level.  Its uncertainty is the right size, but the
    file does not say how it varies with wavelength.  Kurucz differs from HSRS
    by 0.1-0.3 % below 690 nm without matching the residual; only at
    850-870 nm do the two agree in part (correlation 0.5-0.6, few pixels);
  - a fine structure in the calibration lamp's assumed spectrum.  It would be
    fixed in wavelength and shared by every instrument and channel.  The gains
    cannot test it, because detector structure dominates them;
  - the smooth lab-polynomial part (about 20 %, lab data task 4).
- **The rebuilt pattern**, `hypernet/data/wavescale_window_pattern_cal.csv`:
  E and Ld, 14 groups, rms 0.117 nm against 0.119 from L2.
  - Correlation 0.90; rms difference 0.012 nm in the strong windows and 0.078
    in the weak ones.  The largest are 565 (+0.16), 595 (+0.13), 585 (−0.12)
    and 545 nm (−0.11).
  - Fitted scales change by −0.004 nm (shift) and −0.017 nm (stretch) in the
    median.
  - Lu is left out, as before.  Its pattern differs (0.20 nm rms, correlation
    with Ld 0.04), presumably from the water's own spectrum.
  - The file in use, `wavescale_window_pattern.csv`, is unchanged.
- **Correction to task 4: the Ld − E offset hardly moves with cloud.**  Task 4
  gave −0.024 ± 0.003 nm per 0.1 of the sky index.  That offset is a mean over
  windows weighted by their fit errors.  The weights change with cloud and
  slide along the pattern.  On the `cal` half, with the sign of the scale
  error (opposite to task 4's):

  | average over the windows | slope |
  |---|---:|
  | weighted, as in task 4 | +0.021 ± 0.004 |
  | weighted, pattern removed first | +0.008 ± 0.003 |
  | median | +0.005 ± 0.004 |

  So at most ~0.03 nm from clear to overcast, and no cloud term is needed in
  the scale.
- Outputs: `l1a_window_pattern{,_groups,_variants,_drivers,_lags,_shape}.csv`,
  `figs/l1a/window_pattern.png`; `window_pattern_{fits,resid}.parquet` outside
  the repo (the second holds residual spectra).  New
  `test_l1a_window_pattern.py` (3 tests).  `pytest -q`: 173 passed.
- Learned:
  - the pattern must come off before any average over windows, or the weights
    turn it into a false shift;
  - 505, 595, 605 and 665 nm are not clean of water vapour, which matters for
    task 9 and for windows used on humid days;
  - `SRFModel.offset` carries this bias.  Task 10 should use the scale fit;
  - a simple water-vapour fit to 805-845 nm works on 338 of 339 spectra
    (one Lu fails): a starting point for task 9.
- Next: task 8.  Q&A "Task 7" asks one question; its default needs no change.

### 2026-12-15 -- Task 8: the E shape, and the O₂ bands (Opus 5.5)

**Verdict: the E SRF of all three narrow-E instruments is flat-topped in
sunlight, not Gaussian.  122302 and 120242 match the lab shape; 122304 is a
little less flat than in the lab.  In O₂-A and O₂-B the model irradiance is at
fault, so they say nothing about the shape.**

`hypernet/wiggles/l1a_shape.py`, clear `cal` sequences, following the rules of
Setup #0 (questions 2, 3) and #0b (question 2), not the task text.  All choices
were written in the script before the first run.  No ρw was read.  At p = 2
the fits match task 3 to 0.0001 nm (median).

**1. The rule can tell the shapes apart.**  Synthetic E at the real grids,
widths and noise, made with p = 2 and with the lab p:

- 16 of 16 cases get the right answer, also with the 0.4 % misfit of real
  spectra multiplied in;
- with that misfit, p comes back within 0.05 of the truth, and the intervals
  are ± 0.06-0.11.

**2. The choice** (p = 2 is a Gaussian; larger is flatter):

| instrument, RAD cal | sequences | field p (95 %) | lab p | **choice** | χ², lab / Gaussian | χ², field / Gaussian | old rule (free / lab p) |
|---|---:|---|---:|---|---:|---:|---|
| 120242, 2024-11 | 3 | 2.49 (2.33-2.69) | 2.53 | **lab** | 0.91 | 0.91 | 0.94 / 0.93 |
| 122302, 2023-01 | 24 | 2.80 (2.62-2.98) | 2.93 | **lab** | 0.84 | 0.84 | 0.84 / 0.85 |
| 122304, 2023-01 | 8 | 2.49 (2.26-2.76) | 2.76 | **lab**, by 0.004 | 0.94 | 0.93 | 0.94 / 0.97 |
| 122304, 2024-11 | 12 | 2.44 (2.23-2.68) | 2.80 | **field** | 0.96 | 0.94 | 0.97 / 0.98 |

- A Gaussian is excluded in all four.  The old rule (ratio below 0.5) would
  have said "Gaussian" in all four, as expected when it was replaced.
- The choices do not depend on the bootstrap's random seed (40 of 40 each).
- Other ways of doing it (water vapour in the reference, equal weight per
  window, without Ca H/K) change only 122304, 2023-01: to the field p in two
  of three.  120242, 122302 and 122304, 2024-11 never change.
- **122304 ends up with two shapes for one spectrometer.**  Q&A "Task 8",
  question 1.
- What the choice costs, as rms change of the model E in the solar windows:
  lab against field 0.01-0.07 %; Gaussian against field 0.12-0.19 %.

**3. Known answers on real spectra.**

- Ld is nearly Gaussian in the lab (p 2.02-2.11).  The field gives 1.94-2.14
  for the nine groups, and the lab value is inside the interval in eight.
  122302 is just outside (2.05-2.21 against 2.04).
- E of the E ≈ L instruments: 121222 and 121231 are 1.97-2.02, near the lab's
  2.09-2.13.  122305 is 2.16 (lab 2.41).
- **122303 is 2.05 (1.76-2.49), a Gaussian, against 3.00 in the lab.**  With
  task 3's width (ΔFWHM 0.08 nm) it now looks like an E ≈ L instrument in
  the field.  For tasks 10 and 11.

**4. O₂-A and O₂-B** (47 sequences, air mass 1.08-3.43):

| | O₂-A | O₂-B |
|---|---:|---:|
| structure left in E / model, rms | 5.8 % | 1.8 % |
| change of ln(observed / SRF-error structure) per air mass, other shape | −0.44 ± 0.02 | −0.21 ± 0.01 |
| same, width error | −0.40 ± 0.02 | −0.19 ± 0.01 |
| observed structure over the size of the `srf` correction | 1.8 | 2.4 |

- **The ratio drifts by 13-19σ, so the model is at fault in both bands.**  An
  SRF error would keep it constant.
- The model absorbs too much O₂.  E wants 0.76 (O₂-A) and 0.62 (O₂-B) of the
  column, rising with air mass.  Narrower lines (500 or 700 hPa instead of
  one layer at 1013) bring the column nearer 1 but fit worse, so a lower
  pressure alone is not the answer.  I did not pursue it.
- This explains the VEIT puzzle in G0's open issue 1.  In O₂-A a Gaussian
  leaves less structure than the lab shape (5.1 against 5.9 %), though the
  solar lines reject it: its error partly cancels the model's.
- By the agreed rule both bands go to linear interpolation.  **I doubt the
  second half of that rule**; Q&A "Task 8", question 2.

- Outputs: `l1a_shape{,_synthetic,_windows,_o2,_o2_summary,_o2_model}.csv`
  (81 KB), `figs/l1a/shape.png`, `figs/l1a/o2_bands.png`;
  `shape_profiles.parquet` outside the repo.  New `test_l1a_shape.py` (3
  tests).  `pytest -q`: 176 passed.
- Learned:
  - task 10 needs no new fits for a field p: the profiles hold the width of
    every window at 15 values of p, and `l1a_shape.width_model` gives the
    curve at any p;
  - for 120242 the choice rests on 3 sequences;
  - task 9 should not use the O₂ bands to fix the air mass.
- Next: task 9.  It does not depend on the two questions.

### 2026-12-16 -- Task 9: water vapour from E (Opus 5.5)

**Verdict: the fit works on every sequence, and it makes the model match E much
better.  It does not make `srf` better at 936 nm in Ld / Ed.  Water was not the
main reason for that; the SRF widths there, which are extrapolated, are the
likelier one.  Keeping linear interpolation in the water bands by default is
supported.**

**Code.**  `emod.fit_pwv` follows Setup #0 question 5: one column, three bands,
nine model columns from 2.5 to 60 mm at the exact SZA, a baseline and a shift
per band.
- My addition: a floor of 1 % on the error per pixel, so that one band does
  not rule the fit.
- `emod.emod_for(..., pwv_exact=True)` uses a column as given.  The defaults
  are unchanged.
- On synthetic spectra the column comes back within 2 %.
- E's SRF has the shapes of task 8, with one p (2.46) for 122304 as JXP
  decided.

**The 224 sequences** (`l1a_pwv.py`):

| | n | median column (mm) | fit error | failed |
|---|---:|---:|---:|---:|
| clear | 165 | 24.2 | 1.7 % | 23 % |
| broken | 27 | 24.3 | 2.0 % | 15 % |
| cloudy | 29 | 31.8 | 1.8 % | 14 % |
| overcast | 3 | 17.7 | 1.7 % | 0 |
| SZA below 35° | 48 | 27.0 | 1.6 % | 13 % |
| SZA 35-60° | 113 | 24-28 | 1.7-1.8 % | 19 % |
| SZA above 60° | 63 | 17.7 | 2.0 % | 29 % |

- **All 46 failures are `bands_disagree`**, and they are the humid days.  Q&A
  "Task 9" asks about the rule.  The numbers below keep them, to avoid a dry
  bias.
- **Plausible in time and place.**
  - Clear medians at VEIT: 12.5 mm in winter, 38 in summer.  The other sites
    have the same cycle.
  - Two sequences on one day agree to 7 % (median of 7 days).
  - No trend with air mass within a site and month (+0.13 ± 0.08 in ln).
  - The simple column of task 7 is 0.87 of this one, correlation 0.99.
- **But probably too high.**  720 and 820 nm agree with each other (0.98); 936
  asks for 12-30 % more, increasingly with humidity.  The SRF width cannot do
  it (0.1 nm changes the column by 1.4 %).  Missing water continuum absorption
  would act this way, but I did not test it.  There is no independent
  measurement here.  Treat the column as an effective one, good to 2 %
  relative and perhaps 20-30 % absolute.

**The water bands, `cal` half, narrow-E instruments** (47 clear sequences;
medians):

| | 700-745 nm | 785-845 nm | 890-990 nm |
|---|---:|---:|---:|
| structure left in E / model, 15 mm | 2.6 % | 2.1 % | 9.8 % |
| same, fitted column | **1.0 %** | **1.1 %** | **3.6 %** |
| structure in Ld / Ed over `linear`, `srf` with 15 mm | 0.82 | 0.88 | 0.95 |
| same, fitted column | 0.86 | 0.91 | 1.01 |
| α, fitted column (1: the data contain the `srf` change; 0: not) | 0.73 ± 0.07 | 0.67 ± 0.05 | 0.46 ± 0.07 |

- **936 nm:** with the right water, `srf` is still no better than `linear`.
  - By instrument, α is 0.66 on 122302 but −0.12 and 0.16 on 122304, the VEIT
    instrument where the problem was first seen.
  - The fixed 15 mm is no worse than the fitted column.  If only the water
    were wrong, it would cost 0.2 %, against 1.3 % for `linear`.
- **The likelier reason is the width.**  The solar windows end at 865 nm, so
  FWHM at 936 is an extrapolation, with errors of 0.2-0.4 nm.  On 122304 it
  makes E *wider* than L there (2.88 and 2.61 nm in 2023), the opposite of
  400-700 nm.  Not proven.
- **720 and 820 nm:** the change is mostly real, and Ld / Ed improves by 9-18 %
  with any column.
- Ld / Ed holds real water structure too, so its ratio to `linear` is a blunt
  measure; α is cleaner but was added after the first run.  Lw / Ed is too
  noisy here to tell the methods apart.

- Outputs: `l1a_pwv.csv` (one row per sequence), `l1a_pwv_summary.csv`,
  `l1a_pwv_bands.csv`, `figs/l1a/pwv.png`; `pwv_bands.parquet` outside the
  repo.  Two new tests in `test_emod.py`.  `pytest -q`: 178 passed.
- Learned:
  - a better column buys little in the product.  The snippet's fit can stay
    off, as decided;
  - Part B should report 720 and 820 nm apart from 936 nm;
  - task 10 should note that its widths stop at 865 nm.
- Next: task 10.  It does not need the answer above.

### 2026-12-16 -- Task 10: the SRF table from L1A, `cal` half (Opus 5.5)

**Verdict: no instrument changes class.  122303 is now `linear` from its own
data (ΔFWHM 0.05 ± 0.03 nm; L2 gave 0.17), so the lab override is no longer
needed there.**

**First, the Task 9 answer.**  `emod.fit_pwv` now compares the 936 / 820 nm
ratio with 1.24 (`emod.PWV_BAND_RATIO`), same 30 %.  Failures: 0 of 224
(before, 46).  The fitted columns are identical.

**Code.**
- `phase2_wavescale --l1a`: shift and stretch per sequence from task 3's window
  offsets, with the task 7 pattern removed.  Nothing is refitted: the straight-
  line step of `srfcal.fit_wavelength_scale` is now its own function,
  `scale_from_windows`.
- `phase2_srf_table --l1a`: writes `hypernet/data/srf_table_cal.csv` (18 rows,
  83 clear `cal` sequences).  The pattern beside it,
  `wavescale_window_pattern_cal.csv`, was written in task 7.
- `srf_table.csv` is unchanged (same checksum), and the default mode still
  reproduces it exactly.

**Choices.**
- Widths come from the per-window fits behind `srf_models.parquet`, not from
  its per-sequence curves: equal window weights (Q&A Task 3) need the windows.
- E shapes as in task 8: lab p on 120242 (2.53) and 122302 (2.93), 2.46 from
  the field on 122304, Gaussian elsewhere.
- My addition: `delta_fwhm_err`, a bootstrap over the sequences.  It misses
  what all sequences share, such as the window weights.
- Rows stay `provisional`: half the data, and G0 is open.

**ΔFWHM (Ld − E, Gaussian-equivalent, nm) and class:**

| | n | L1A `cal` | old weights | L2 row | lab | class (L1A / L2) |
|---|---:|---:|---:|---:|---:|---|
| 120242 | 3 | 0.38 ± 0.03 | 0.56 | 0.35 | 0.44 | srf / srf |
| 121222, 2021 | 3 | −0.10 ± 0.07 | −0.02 | −0.06 | −0.04 | linear / linear |
| 121222, 2025 | 4 | 0.00 ± 0.08 | −0.06 | −0.05 | −0.04 | linear / linear |
| 121231 | 13 | −0.03 ± 0.03 | 0.04 | 0.04 | 0.02 | linear / linear |
| 122302 | 24 | 0.39 ± 0.02 | 0.39 | 0.44 | 0.47 | srf / srf |
| **122303** | 6 | **0.05 ± 0.03** | −0.02 | **0.17** | −0.02 | linear / linear (L2: set from the lab) |
| 122304, 2023 | 8 | 0.54 ± 0.03 | 0.49 | 0.49 | 0.40 | srf / srf |
| 122304, 2024 | 12 | 0.45 ± 0.04 | 0.42 | 0.39; VEIT 0.48 | 0.39 | srf / srf |
| 122305 | 10 | 0.05 ± 0.03 | −0.01 | 0.03 | −0.06 | linear / linear |

- The classes are well apart: the largest `linear` value is 0.05 and the
  smallest `srf` value 0.38, against the threshold of 0.15.  Neither window
  weighting changes a class.
- **L1A is not closer to the lab overall**: mean |ΔFWHM − lab| 0.074 nm, L2
  0.060.  122303 improves by 0.12; 122304 in 2023 is 0.14 above the lab.

**Widths (Gaussian, 550 nm).**
- L1A − L2: median −0.04 nm, largest −0.11 (121231 Ld), then −0.10 (121222 E,
  2025, 4 sequences).
- 122304's E row drops from 2.52 / 2.61 to 2.42 / 2.46 nm.  That is mostly the
  change of p (2.76 / 2.80 to 2.46); the Gaussian widths move by −0.04 and
  −0.06.
- Lab − L1A, medians: 546 nm, E +0.06 and Ld +0.01; 436 nm, E +0.02 and Ld
  −0.06; 405 nm (a blend), +0.16 in both.

**Scale fallbacks.**
- Shifts move by at most 0.03 nm from the L2 rows, stretches by at most 0.05
  (120242 Ld, ± 0.04, 3 sequences).
- **The fallback will do most of the work.**  The 0.03 nm limit on a single
  sequence's scale is met by 37 % of the clear E spectra and by 1 of the 83
  clear Ld spectra.

- Outputs: `hypernet/data/srf_table_cal.csv`;
  `hypernet/wiggles/l1a_srf_table_compare.csv` (each row against L2, the lab,
  the old weights and the per-sequence curves); outside the repo,
  `phase2/wavescale_l1a_cal.parquet`; `l1a_pwv*.csv` refreshed.  Three new
  tests.  `pytest -q`: 181 passed.
- Learned:
  - the windows stop at 865 nm, so every width beyond that, the 936 nm band
    included, is an extrapolation;
  - with 3 sequences the window weights matter more than the bootstrap error
    (120242: 0.38 or 0.56).
- For G0 (task 11): the class of 122303; 120242 resting on 3 sequences; Ld's
  scale resting on the period median.
- Next: task 11.

### 2026-12-16 -- Task 11: the final gate G0 (Opus 5.5)

**Verdict: G0 passes.  Stopped here: Part B waits for JXP's answers to Q&A
"Task 11".**

- Rewrote `gate_G0.md` as the final report.  The provisional one is kept as
  `gate_G0_provisional.md`, with a line saying it is superseded.
- New `hypernet/wiggles/l1a_g0_numbers.py` → `l1a_g0_numbers.csv`: one row per
  instrument and calibration period, with the numbers of tasks 3-10 and three
  new checks (`cal` half only).
- **(a) Pass, per instrument.**  The classes hold when any one sequence is left
  out, with the old window weights, and without the fitted curve.  122303:
  0.02 to 0.09 nm with one left out.
- **(b) Pass.**  Standard deviations ≤ 0.195 nm, recalibration jumps ≤ 0.045 nm.
- **(c) Triggered on 121231 only,** at 870 nm: E +0.13, Ld +0.21 nm.  The others
  are ≤ 0.092 nm once the window pattern is removed.  With the
  pattern left in, 8 of 9 Ld groups and 2 of 9 E groups exceed 0.1 nm.
- **Is the period-median scale good enough?**  Mostly.  Single sequences
  scatter about it by 0.02 nm at 390 and 0.04-0.05 nm at 870 nm (typical
  group), against the 0.05 nm gate G1 allows.  This includes the noise of the
  single fits.
- Of the seven items the delivery had to confirm, six are ticked.  The cal
  files stay open: v2.1 cannot explain the 122304 jump.
- `pytest -q`: 181 passed.
- No switch changes value: `TABLE_IS_DEFAULT` True, `APPLY_CENTROID_OFFSET`
  False.  No package code or plan text was changed.
- Once answered: apply the approved plan edits, and update "G0 is not closed" in
  `hypernet/srftable.py`.
- For Part B: the snippet applies the scale on `linear` instruments too, so
  its `linear` differs from the processor's.  Task 12 should keep both.
- Next: task 12, after the answers.

### 2026-12-16 -- Task 11, closed: JXP's answers applied (Opus 5.5)

- **Gate G0 is closed.**  JXP accepted all three defaults in Q&A "Task 11".
- E shapes: lab p on 120242 (2.53) and 122302 (2.93), field p 2.46 on 122304.
  122303 is `linear` from its own data.  `srf_table_cal.csv` already holds
  both, so nothing was recomputed.
- Applied the four edits to `docs/wiggles_planning.md` §4, as worded in the Q&A.
- `gate_G0.md` is marked closed, and the docstring of `hypernet/srftable.py`
  now says so.  No switch or number changed.
- Not changed, as it was not in the approved edits: the plan's "Phase 2 outcome
  (2026-10-12)" still says the table is provisional until G0.  It is a dated
  record, and `srf_table.csv` does stay provisional until task 19.
- Next: Part B, task 12.

### 2026-12-16 -- Task 12: recomputing ρw (Opus 5.5)

**Verdict: the recomputation works on all 224 sequences, and with the
processor's own method it gives the delivered product back.  No method has been
scored yet.**

`hypernet/wiggles/phase3_recompute.py`; outputs in
`$OS_COLOR/hypernet/wiggles/phase3/` (`rhow/`, one parquet per sequence,
356 MB, and `manifest.parquet`).

**Reproduction of L1C and L2A with `linear`:**

| | largest difference, 224 sequences | limit |
|---|---:|---:|
| Ed on the L grid, rms over 400-900 nm | 1.04e-4 | 1e-4 |
| Ed, single pixel | 1.6e-4 | |
| ρw'' (L2A), relative to its own rms | 0.30 % | 1 % |
| reflectance (L2A), absolute | 8e-6 | |
| ε, absolute | 8e-6 | |

- 222 pass and 2 miss by ≤ 4 %, because of a flat factor.  Q&A "Task 12",
  question 1.
- **The public code is the delivered code here.**  Fed with the delivered
  irradiance, its formulas give ε, both reflectances and the L2A average to
  float precision, in spite of the extra `epsilon_*` variables.  So ε is
  recomputed for each method.
- Dividing by cos(SZA) in the time interpolation halves the worst Ed difference
  (3.1e-4 to 1.6e-4).  What is left is flat; whole-second time stamps could
  cause it (not tested).
- The delivered water scans of a sequence all carry the same time, so Ed is the
  same for all six.  No scan of the 224 carries a quality flag.

**What was run**, all through the snippet's own class: `linear` (processor),
`linear_scaled`, `ruddick2023` and `srf`; the last two also with the fitted
water vapour; `linear_scaled` and `srf` with the period-median scale; and
`product`, the table's method with water and O₂ on linear.  `srf` ran on every
instrument.

**How far each method moves Ed** (sd of Ed / Ed_linear over 400-700 nm, median,
`cal` half only):

| | `linear_scaled` | `ruddick2023` | `srf` |
|---|---:|---:|---:|
| narrow-E instruments | 0.05-0.10 % | 0.07-0.11 % | 0.43-0.50 % |
| E ≈ L instruments | 0.01-0.04 % | 0.03-0.05 % | 0.05-0.12 % |

- `srf` is 4 to 7 times larger than `ruddick2023` on the narrow-E instruments,
  as expected if the SRF mismatch dominates.
- On 121222 before its recalibration `srf` moves Ed by 0.12 %, the most of the
  E ≈ L group.  Its width difference rests on 3 sequences.
- The fitted water vapour changes nothing at 400-700 nm (≤ 0.013 %).

**Scale used.**  E has its own fit in 6-67 % of the sequences of a row, Ld in
0-30 %; the rest use the period median.

- **A flaw in the agreed product:** steps in Ed where it switches to linear, up
  to 0.38 % at 684 nm.  Q&A "Task 12", question 3.
- Added the processor files this follows to `context/hypernets_processor/`
  (`average.py`, `quality_checks.py`, `surface_reflectance.py` and the two water
  protocol functions), same commit, hashes checked.
- Committed outputs: `phase3_recompute.csv` (per request row).  New
  `test_phase3_recompute.py` (4 tests).  `pytest -q`: 185 passed.
- Learned:
  - one run takes under half a minute, so a changed rule is cheap to rerun;
  - before task 13 scores any `test` sequence, the Phase 1 prediction must be
    rerun for the agreed lines (Setup #0b, question 1).  It is not done yet.
- Next: task 13, after the answers to Q&A "Task 12".

### 2026-12-16 -- Task 13: metrics (Opus 5.5)

**Verdict: on the narrow-E instruments `srf` removes 51-64 % of the
line-region excess on the `test` half, and `ruddick2023` removes none.  On the
E ≈ L instruments no method helps.  Against the limits of G3, 122302 is above
and 122304 just below.**  The gate itself is task 18.

JXP accepted the three defaults of Q&A "Task 12".  Applied:
- `reproduced` now tests Ed after removing one flat factor per scan.  All 224
  sequences pass and are scored.
- The scored method is `srf` with each sequence's own scale; `srf_period` is
  beside it and differs by ≤ 1 point on the narrow-E instruments (`test`).
- Water and O₂ regions, with 2 nm on each side, are out of all scored pixels.
  No solar line loses a pixel.

**The prediction came first.**  `phase3_prediction.py` reruns the Phase 1 twin,
unchanged, for the agreed pixels.  It was written to disk before any metric was
computed on the data.  It is stricter than the old one (all ten lines), which
gave 53 % at 0.4 nm and 62 % at 0.5 nm:

| ΔFWHM | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 |
|---|---:|---:|---:|---:|---:|
| `realistic` reduction, five solar lines | 8 % | 36 % | 55 % | 66 % | 73 % |

**Measured, five solar lines, `test` half** (median reduction of the excess
relative to `linear`, h = 1 nm, 95 % bootstrap interval; the minimum is ¾ of the
prediction at the table's ΔFWHM):

| instrument | n | `srf` | minimum | improved | `ruddick2023` | `srf`, `cal` half |
|---|---:|---:|---:|---:|---:|---:|
| 122302 | 30 | 64 % (60-72) | 49 % | all 29 with an excess | −5 % | 67 % |
| 122304 | 30 | **51 %** (46-55) | **54 %** | all 30 | −4 % | 49 % |
| 120242 (low statistics) | 4 | 56 % (44-100) | 48 % | all 4 | −3 % | 69 % |

- **122304 misses in both calibration periods:** 49 % against 56 % (2023) and
  51 % against 52 % (2024).  54 % is the mean of the two minima.  The interval
  reaches the limit.  Task 5 had forecast 41 %.
- **Away from the lines** `srf` lowers the rms by 15 % (122302) and 13 %
  (122304).  Both are within the limits, which allow 17 % and 24 %.
- **Ca H/K:** `srf` removes 67 % (122302), 61 % (122304) and 71 % (120242).
- **E ≈ L instruments:** `linear_scaled` changes the excess on 121222, 122303
  and 122305 by ≤ 3 %.  121231 fails the rule as written.  Q&A "Task 13".
- With `srf`, Ca H/K and Hβ on the narrow-E instruments come down to the level
  of the E ≈ L instruments.  The G band and Mg b do not (1.55 and 1.34 times the
  away level, against 1.2).

**Correlation with the irradiance structure** (400-700 nm, `test`):

| | `linear` | `ruddick2023` | `srf` |
|---|---:|---:|---:|
| with the method's own Ed''/Ed, narrow-E | −0.58 to −0.60 | −0.60 to −0.63 | −0.23 to −0.27 |
| same, E ≈ L | −0.16 to −0.29 | −0.19 to −0.34 | −0.21 to −0.32 |
| with the model's Ed''/Ed, narrow-E | −0.35 to −0.42 | −0.37 to −0.44 | −0.09 to 0.01 |
| same, E ≈ L | −0.02 to 0.04 | −0.06 to 0.00 | −0.02 to 0.02 |

- Against its own Ed, ρw'' keeps about −0.2 even where there is no SRF mismatch.
  Ed's noise and calibration structure enter both sides, so this number does not
  reach 0 with a perfect correction.
- The model irradiance (through the L SRF, at the corrected wavelengths) has no
  such noise.  Against it `srf` brings the correlation to about 0.

**Sky class.**  The gain near the lines does not depend on it: 57 % in clear
and 59 % in other skies (p = 0.98), rank correlation with `ld_ed_750` 0.06
(p = 0.5); narrow-E, both halves.  The reduction *away* from the lines does: 15 %
in clear and 11 % in other skies, rank correlation −0.45.  I expect that from
the higher noise under cloud, but did not test it.  Both are plotted against
`ld_ed_750`.

**Not scored** (rms relative to `linear`, narrow-E, both halves): `srf` gives
0.90 in O₂-A and 0.86 in O₂-B, `ruddick2023` 1.18 and 1.12.  The water regions
change by < 1 % with any method, and the fitted water vapour changes nothing.
Hα as a single line: 0.88.

**h = 5 nm** (`test`): 122302 loses its whole excess; 122304 39 % (19-100 %,
quartiles).  The excess is small there, so this is a weak check.

- The helpers are in `hypernet/wiggle_metrics.py`; `phase1_twin` now uses them.
  `phase1_prediction` was split so that both predictions share one twin.  It gives
  the same output as the committed code.  Rerunning either moves the old Phase 1
  table by ≤ 0.004, from later changes to `edinterp`; I kept the committed table.
- Committed outputs: `phase3_prediction.csv`, `phase3_prediction_gate.csv` (the
  limits per table row), `phase3_metrics.csv` (by instrument, water type, sky
  class and split), `phase3_metrics_periods.csv` (intervals),
  `phase3_metrics_sky.csv`, `figs/phase3/metrics.png`.  Per sequence:
  `$OS_COLOR/hypernet/wiggles/phase3/metrics.parquet`.  New
  `test_wiggle_metrics.py` (9 tests).  `pytest -q`: 194 passed.
- Learned:
  - the excess is a poor measure where the lines hardly stand out: 121231, and
    121222 before its recalibration;
  - the hold-out costs little: `test` and `cal` agree to 3 points on 122302 and
    122304.
- Next: task 14.

### 2026-12-16 -- Task 14: feature preservation (Opus 5.5)

**Verdict: the correction leaves the real features alone.**  The fluorescence
peak and the water shoulders change by far less than the scans of one sequence
differ.  The smoothness floor holds on the `test` half for every instrument.

JXP accepted the default of Q&A "Task 13" (121231: the fail first, the rms ratio
beside it).  It applies from task 17.

`hypernet/wiggles/phase3_features.py`.  The rule was written before the run:
unchanged means a median |change| below 1 % and below the standard error over
the water scans of the sequence.  Every method, instrument, site and half meets
it, for the peak and for all four shoulders.

**The 683 nm peak** (mean over 677-683 nm above a line from 664 to 708 nm),
`srf`, `test` half:

| instrument, site | n | height, `linear` | median abs. change | over scan error |
|---|---:|---:|---:|---:|
| 122304, VEIT | 30 | 8.8e-4 | 0.11 % | 0.05 |
| 122305, VEIT | 15 | 7.8e-4 | 0.02 % | 0.01 |
| 120242, GAIT | 4 | 4.7e-4 | 0.11 % | 0.07 |
| 121222, GAIT | 10 | 5.2e-4 | 0.03 % | 0.02 |
| 121231, MAFR | 16 | 2.9e-3 | 0.27 % | 0.13 |
| 122303, MAFR | 6 | 3.2e-3 | 0.07 % | 0.08 |

- The peak stands above twice its scan error in every sequence.  The largest
  change in any single one is 0.39 of the scan error.
- MAFR is turbid, so its peak may be more than fluorescence.  The check does not
  depend on that.
- The rms of ρw'' on the side of the peak without a line (670-684 nm, h = 1 nm)
  stays within 3 % of `linear` (`test`).
- On the O₂-B side (684-700 nm) `srf` lowers it: to 0.70 on 122302, 0.89 on
  120242 and 0.99 on 122304 (`test`).  The twin gives 0.83 at ΔFWHM 0.4 nm and
  0.70 at 0.5 nm.  So 122304 gains less in O₂-B than predicted, and 122302 more.
  I did not look for the reason.

**The water shoulders** near 600, 660, 740 and 830 nm: the ratio of the blue to
the red side changes by ≤ 0.22 % in the median and ≤ 0.5 % in any sequence
(`srf`).  The largest is at 740 nm on the narrow-E instruments, about +0.19 % on
122302 and 122304; the twin gives +0.14 to +0.18 %.

**The smoothness floor** (rms of ρw'' away from the lines, relative to `linear`;
limits of Setup #0b, question 1; `test`):

| instrument | method | measured | predicted | allowed from |
|---|---|---:|---:|---:|
| 122302 | `srf` | 0.854 | 0.881 | 0.831 |
| 122304 | `srf` | 0.872 | 0.812 | 0.762 |
| 120242 | `srf` | 0.849 | 0.884 | 0.834 |
| the other four | `linear_scaled` | 0.992-1.010 | 1 | 0.95 |

- The limit applies to the median.  Single sequences of 122302 fall below it in
  9 of 30.
- **One exception, in-sample:** 120242 on the `cal` half, 0.827 against 0.834,
  with 5 sequences.
- Why smoothing is unlikely: the correction multiplies ρw by a ratio of two Ed
  spectra.  That ratio contains nothing about the water.

**The step at 684 nm** (Q&A "Task 12", question 3) does less harm than I feared.
Over 682-686 nm the rms of ρw'' in `product` equals that of `linear` (0.99-1.02).
The step adds no visible wiggle, but `product` also misses most of what `srf`
gains there on 122302 (0.49-0.65).  It is still worth fixing in task 19.

- Committed outputs: `phase3_features.csv`, `phase3_features_twin.csv`,
  `phase3_features_floor.csv`, `figs/phase3/features.png`.  Per sequence:
  `$OS_COLOR/hypernet/wiggles/phase3/features.parquet`.  New
  `test_phase3_features.py` (3 tests; one checks that a 20 nm smoothing of the
  peak would be seen).  `pytest -q`: 197 passed.
- Next: task 15.

### 2026-12-16 -- Task 15: the Ring check (Opus 5.5)

**Verdict: the test as written is positive at three lines, but the Ring effect in
reflected skylight cannot be the cause.  The slope is at least ten times too
large.  A small additive light in Lu fits better.  `srf` does not create it: the
uncorrected product has the same slopes.**

`hypernet/wiggles/phase3_ring.py`, all 224 sequences.

- *Residual:* the filling-in `a` of ρw at a line, fitted with the model line
  profile.  `a` = 0.01 means that 1 % of the line depth is filled in.
- *Regression:* `a` on x = ρf·Ld/Lu and `ld_ed_750`, with a constant per
  instrument and calibration period.  Errors are HC3; p is one-sided and
  Holm-corrected for six lines.

| line | slope on x | p (Holm) | slope per unit of reflected sky | filling-in of Ld itself (95 %) |
|---|---:|---:|---:|---:|
| Ca H/K | **0.70 ± 0.24** | 0.009 | 0.07 ± 0.03 | −1.2 % (−1.8 to −0.5) |
| G band | **0.32 ± 0.06** | 2e-7 | 0.05 ± 0.06 | −1.1 % (−2.0 to −0.1) |
| Hβ | 0.11 ± 0.05 | 0.054 | 0.00 ± 0.09 | −1.5 % (−2.3 to 0.0) |
| Mg b | **0.22 ± 0.08** | 0.012 | 0.18 ± 0.22 | 0.7 % (−0.9 to 2.2) |
| Na D | 0.00 ± 0.07 | 0.5 | −0.14 ± 0.27 | −2.5 % (−5.2 to −0.3) |
| Hα | 0.14 ± 0.10 | 0.15 | −0.44 ± 0.20 | −0.7 % (−2.0 to 0.5) |

- **The size argument.**  Reflected sky can leave at most the filling-in of the
  sky itself, even if none of it were subtracted.  Measured on Ld/Ed (E ≈ L
  instruments, where no SRF mismatch enters), that is below about 2 %.  It is
  mostly slightly negative, so calibration errors of 1-2 % are in there too.
- **The rival.**  A filling light that is a fixed share of Ed weighs most where
  ρw is small, and there x is large.
  - With a term in 1/ρw, all six slopes lose their significance (p ≥ 0.78).  At
    Ca H/K the term itself is clear: 6.3e-4 ± 0.6e-4 in units of ρw.
  - In absolute units (`a`·ρw against ρf·π·Ld/Ed, third column) no line is
    significant; the lowest p is 0.13, at Ca H/K.
  - I added both after the first run showed positive slopes, so they are
    explanations after the fact, not a planned test.
  - Away from Ca H/K the two explanations are hard to separate, because x and
    1/ρw vary together.  Raman scattering in the water and stray light both fit;
    this test cannot tell them apart.
- **Robustness of the slope:** it changes little with a constant per site or with
  log(`ld_ed_750`); with the latter Hβ becomes significant too (p = 0.02).  On the `test` half alone only the G band stays significant.
  With D' and D'' in the fit, the G band and Mg b do.  Much of the Ca H/K slope
  comes from 122302 at the dark sites, with x above 80 %.
- **`srf` against `linear`:** the slopes agree to 0.02.  The levels do not: on the
  narrow-E instruments the filling-in falls from 16-62 % (`linear`) to within
  ±9 % (`srf`).
- Not tested: the Ring effect in the light that enters the water and comes back.
  It does not scale with x.
- Committed outputs: `phase3_ring.csv` (all variants, and each instrument),
  `phase3_ring_levels.csv`, `phase3_ring_sky.csv`, `figs/phase3/ring.png`.  Per
  sequence: `$OS_COLOR/hypernet/wiggles/phase3/ring.parquet`.  New
  `test_phase3_ring.py` (4 tests; one shows that a fixed share of Ed imitates the
  slope).  `pytest -q`: 201 passed.
- Learned: at the dark sites, where reflected sky is most of Lu, a tiny additive
  light matters.  It limits how far any Ed correction can go there.
- Next: task 16.

### 2026-12-16 -- Task 16: the PANTHYR control (Opus 5.5)

**Verdict: PANTHYR cannot confirm or refute the correction.  It is too coarse to
see the lines, and it has fixed structure of its own that depends on which
PANTHYR radiometers were mounted.  What it does show is that the correction does
no harm at 10 nm resolution.**

JXP accepted the default of Q&A "Task 15" (wording for the gate report).

`hypernet/wiggles/phase3_panthyr.py`, VEIT_P Release 2 L2 (3502 spectra).
- **Pairs:** 45 of the 90 VEIT_H sequences have a PANTHYR spectrum on the same
  day, 31 within one hour (122304: 20, 122305: 11; 14 of them `test`).  The
  medians use the 31.
- **The same metric needs the same resolution.**  PANTHYR is ~10 nm wide and
  reported every 2.5 nm, so h = 1 nm means nothing there.  I smoothed HYPSTAR's
  Lw and Ed to 10 nm, put them on the PANTHYR grid and used h = 5 nm.  The
  release leaves `bandwidth` empty; 10 nm is the nominal value, and 8 and 12 nm
  give the same signs.

**What the control shows** (h = 5 nm, rms of ρw'' near the five solar lines,
10⁻⁵ nm⁻², medians):

| | PANTHYR | HYPSTAR at 10 nm, `linear` | same, `srf` | HYPSTAR as measured, `linear` | same, `srf` |
|---|---:|---:|---:|---:|---:|
| 122304 | 1.16 | 1.29 | 1.28 | 3.14 | 2.50 |
| 122305 | 0.67 | 0.77 | 0.77 | 1.39 | 1.37 |

- **At 10 nm the wiggles are gone with every method.**  Neither instrument then
  has an excess near the lines in the median, and neither has PANTHYR.  The
  median changes by 1 % or less, so `srf` leaves the broad shape alone.
- This fits wiggles that are narrow.  It does not prove that the water has no
  narrow structure, since 10 nm would hide that too.

**Distance to PANTHYR** (rms of the ρw'' difference near the lines, `srf`
relative to `linear`):

| HYPSTAR | PANTHYR E/L sensors | pairs | `srf` / `linear` |
|---|---|---:|---:|
| 122304 | 8697/8699 | 15 | 0.90 (0.89-0.92), closer in all 15 |
| 122304 | 8533/8534 | 5 | 1.15 (1.11-1.21), farther in all 5 |
| 122305 | 8533/8534 | 11 | 1.00 |

- **Pooled, 122304 would read "9 % closer to PANTHYR with `srf`".  That would be
  misleading:** the sign depends only on the PANTHYR sensors.
- PANTHYR repeats itself within the hour to about a tenth of its difference from
  HYPSTAR, so the difference is fixed structure, not noise.
- PANTHYR's own corr(ρw'', Ed''/Ed) is −0.23 with sensors 8533/8534 and +0.09
  with 8697/8699.  So it has Ed-related structure as well, at least with the
  first pair.  Its SRF or wavelength mismatch is the likely cause; I did not
  test it.

- Committed outputs: `phase3_panthyr.csv`, `phase3_panthyr_ratios.csv`,
  `phase3_panthyr_pairs.csv`, `figs/phase3/panthyr.png`.  New
  `test_phase3_panthyr.py` (2 tests).  `pytest -q`: 203 passed.
- Learned: any HYPSTAR-PANTHYR comparison at VEIT must be split by PANTHYR
  sensor pair.  The pairs alternate: 8697/8699 until May 2024, 8533/8534 to
  early April 2026, then 8697/8699 again (dates from the paired spectra only).
- Next: task 17.  For its figure set, the PANTHYR panel is done here.

### 2026-12-16 -- Task 17: measured against predicted (Opus 5.5)

**Verdict: 122302 gains exactly what Phase 1 predicts.  122304 gains 71 % of it,
just under the ¾ the gate asks for.  Most of that shortfall is line structure
that the other VEIT instrument shows too, and that no Ed correction removes.**

`hypernet/wiggles/phase3_vs_prediction.py`.  The gate's verdict is task 18.

**Five solar lines, `srf`** (median reduction of the excess, 95 % interval;
prediction: `realistic` twin at the instrument's ΔFWHM):

| instrument | `test` | predicted | measured / predicted | minimum | `test`, days apart from `cal` | `cal` (in-sample) |
|---|---:|---:|---:|---:|---:|---:|
| 122302 | 64 % (60-72) | 65 % | 1.00 | 49 % | 61 % | 67 % |
| 122304 | 51 % (46-55) | 72 % | **0.71** | 54 % | 51 % | 49 % |
| 120242 (4 sequences) | 56 % (44-100) | 64 % | 0.87 | 48 % | 59 % | 69 % |

- **The hold-out costs nothing clear:** 3 points on 122302, −1 on 122304.
  Leaving out the 10 `test` sequences that share a day with `cal` does not change
  the picture either.
- **`ruddick2023`** makes the excess 3-5 % larger.  Phase 1 predicted 5-6 %.
- The `noise` row of the twin predicts 100 %, because the lines drop below the
  away-from-lines level there.  No instrument reaches that.

**By line** (`test`, measured against predicted):

| | Ca H/K | G band | Hβ | Mg b |
|---|---:|---:|---:|---:|
| 122302 | 67 / 57 % | 60 / 54 % | 78 / 52 % | 51 / 57 % |
| 122304 | 61 / 66 % | 49 / 62 % | 50 / 63 % | 42 / 66 % |

Na D and Hα barely stand above the away level, so their values mean little.  On
122304 the shortfall is at the G band, Hβ and Mg b, not at Ca H/K.

**Why 122304 falls short.**  All of this was done after seeing the result, so it
explains; it does not change the verdict.
- **A floor at VEIT.**  Per unit of ρw, 122305 at the same site keeps an excess of
  6.8e-3 nm⁻² with no SRF mismatch to correct.  The twin has much less.  If
  122304 cannot go below that, the most it can gain is 59 % (53-65), not 72 %.
  - It gets to within a factor 1.27 (1.06-1.49) of that floor, both halves
    together.  On `test` alone it reaches it (1.01), on `cal` it does not (1.5), so
    the floor does not clearly explain everything.
  - The remainder is the same structure on both instruments: their median ρw''
    near the lines correlates at 0.70 after `srf` (0.36 before).  It repeats
    within each instrument at 0.94 and 0.88.  So it is fixed, not noise.
  - Between sites the correlations of the remainder are lower (−0.12 to 0.62).
    Whether it is the water, the sky or a shared calibration feature is open.
- **The E shape.**  With the table's super-Gaussian E, the twin predicts 73 % for
  122304.  If its E were really Gaussian, 59-61 %.  A partly wrong shape could
  therefore account for some of it.  On 122302 the same test supports the
  super-Gaussian: measured 64 %, against 75 % if the shape is right, 45 % if it
  had been ignored and 36 % if E were Gaussian.

**Correlation with Ed''/Ed after correction** (400-700 nm, against the model
irradiance): −0.09 on 122302, 0.01 on 122304.  Plan §4's trigger for revisiting the
SRF model is not met.  As task 9b of Phase 2 found |r| < 0.2 even for a wrong
shape, this does not clear the shape, and the paragraph above is the better test.

**The window pattern.**  The remainder is *not* larger at 415, 505, 565, 605 and
665 nm: 0.96-1.01 of the neighbouring windows on every instrument, p ≥ 0.4.  The
rank correlation with the size of the pattern has no consistent sign.

**Figures.**
- `figs/phase3/vs_prediction.png`: by instrument, by line, and the VEIT and GAIT
  comparison.  The 683 nm control is `features.png` (task 14) and the PANTHYR
  comparison `panthyr.png` (task 16).
- **For JXP to look at; I have not opened them.**  ρw and ρw'' before and after,
  in `$OS_COLOR/hypernet/wiggles/phase3/figs_spectra/`:
  - `rhow_clear_VEIT_20230601T1000.png` (122304, `srf`);
  - `rhow_dark_THFR_20250906T1230.png` (122302, `srf`);
  - `rhow_turbid_MAFR_20250616T1145.png` (121231, `linear_scaled`).

  Each is the clear-sky `test` sequence nearest the instrument's median excess at
  that site.  The script checked that all curves are drawn and finite.

- `phase1_prediction.retrievals` now takes other SRFs; the frozen prediction
  files are unchanged (same hashes).
- Committed outputs: `phase3_vs_prediction.csv` and
  `_shape`, `_floor`, `_common`, `_windows`.  New `test_phase3_vs_prediction.py`
  (4 tests).  `pytest -q`: 207 passed.
- Learned: the twin's predictions are too high wherever real ρw has fixed line
  structure of its own.  Any future threshold should include a measured floor.
- Next: task 18, gate G3, which stops for JXP.

### 2026-12-16 -- Task 18: gate G3 (Opus 5.5)

**Verdict: G3 is not passed as fixed.  122304 misses the gain (51 % against 54 %) and
121231 the no-harm limit (+19 % against 5 %).  The other three judged instruments
and all control regions pass.  Waiting for JXP (Q&A "Task 18").**

- Report: `gate_G3.md`.  Its checks come from `hypernet/wiggles/phase3_g3_numbers.py`,
  which applies the fixed rule to the committed tables and measures no new metric.
- **New, and found after the fact:** on the E ≈ L instruments the wavelength scale
  correction raises the rms near the lines in 70 of 95 sequences (medians 0.2-1.3 %)
  and gains nothing.  I recommend dropping it there, which returns the current
  product and removes the 121231 failure.  It would change a decision of gate G0.
- **Water vapour:** fitting it changes the rms in the water regions by 0.0-0.2 % in
  the median and helps 36-42 % of the `test` sequences.  Recommended off.
- **Correction:** Q&A "Task 13" gave the rms ratio of 121231 as 1.000.  The committed
  table has 1.005 (1.001-1.009).
- Plan edits are proposed in the Q&A, not applied.
- Committed outputs: `phase3_g3_numbers.csv`, `phase3_g3_pwv.csv`,
  `phase3_g3_scale.csv`, `phase3_g3_corr.csv`.  New `test_phase3_g3_numbers.py`
  (1 test).  `pytest -q`: 208 passed.
- Learned: a check on a near-zero quantity needs a fallback measure fixed in advance.
- Next: JXP's answers, then task 19.

### 2026-12-16 -- Task 18, closed: JXP's answers applied (Opus 5.5)

**Gate G3 is closed with option A.**  JXP accepted all four defaults of Q&A
"Task 18".

- `docs/wiggles_planning.md` §4: edits (a) to (f) applied as approved, with the
  paragraphs rewrapped.
- `gate_G3.md`: marked closed.  The verdict against the fixed limits is unchanged.
- `gate_G0.md`: a dated note that the scale correction now applies only to the `srf`
  instruments.
- This doc: the G3 decisions are under "Decisions already made".  Task 19 now lists
  the two code changes already agreed: no scale correction on the `linear`
  instruments, and the fix of the step at 684 nm.
- No code changed, so the snippet and the `product` method still apply the scale
  correction everywhere until task 19.
- Next: task 19 (Part C), when JXP asks.

### 2026-12-16 -- Task 19: the final table and the snippet (Opus 5.5)

**Verdict: the table and the snippet are final.  No instrument changes class.  With
the final table `srf` scores the same as in the hold-out test, to 2 points or
better, and one independent sequence agrees.**

**1. The table** (`hypernet/wiggles/final_table.py`).  All 165 clear sequences (83
`cal`, 82 `test`), same recipe as tasks 7-10.
- Tasks 7 and 8 had fitted the `cal` half only, so I ran their fits on the clear
  `test` sequences.
- Check: the same code on the `cal` half gives `srf_table_cal.csv` back to 1e-5, and
  the pattern to its last digit.
- `provisional` is False.  New columns `sites`, `first_sequence`, `last_sequence`,
  `n_cal`, `n_test`; `srf_table_sequences.csv` lists the sequences of each row.
- The shapes are those of gate G0.  The rule run again on all sequences gives
  p = 2.49 and 2.46 for 122304 (we use 2.46), 2.41 for 120242 (lab 2.53) and 2.81
  for 122302 (lab 2.93).

ΔFWHM and Gaussian widths at 550 nm (nm), final / `cal` half / L2:

| instrument, RAD cal | n | ΔFWHM | E | Ld | class |
|---|---:|---|---|---|---|
| 120242, 2024-11 | 5 | 0.47 / 0.38 / 0.35 | 2.14 / 2.18 / 2.23 | 2.61 / 2.56 / 2.57 | srf |
| 121222, 2021-10 | 8 | −0.09 / −0.10 / −0.06 | 2.71 / 2.69 / 2.66 | 2.62 / 2.58 / 2.60 | linear |
| 121222, 2025-03 | 8 | 0.02 / 0.00 / −0.05 | 2.62 / 2.63 / 2.74 | 2.64 / 2.63 / 2.68 | linear |
| 121231, 2021-10 | 24 | −0.05 / −0.03 / 0.03 | 2.81 / 2.80 / 2.84 | 2.76 / 2.77 / 2.88 | linear |
| 122302, 2023-01 | 49 | 0.40 / 0.39 / 0.44 | 2.18 / 2.19 / 2.19 | 2.57 / 2.57 / 2.62 | srf |
| 122303, 2023-01 | 11 | 0.05 / 0.05 / 0.17 | 2.62 / 2.64 / 2.58 | 2.68 / 2.69 / 2.75 | linear |
| 122304, 2023-01 | 17 | 0.52 / 0.54 / 0.49 | 2.26 / 2.24 / 2.28 | 2.80 / 2.80 / 2.77 | srf |
| 122304, 2024-11 | 22 | 0.39 / 0.45 / 0.48 | 2.29 / 2.29 / 2.21 | 2.67 / 2.73 / 2.68 | srf |
| 122305, 2023-01 | 21 | 0.06 / 0.05 / 0.03 | 2.60 / 2.61 / 2.67 | 2.66 / 2.67 / 2.70 | linear |

- L2 for 122304, 2024-11 is the row that was preferred, from the VEIT sample.
- Scales move by at most 0.03 nm from the `cal` half; all rows are in
  `final_table_compare.csv`.
- The window pattern has an rms of 0.118 nm.  It moves by at most 0.03 nm from the
  `cal` half, and by 0.13 nm in one window (565 nm) from L2.

**2. The snippet** (`InterpolationWavSRF`).
- **`linear` instruments get no scale correction.**  On all four the output equals
  that of `InterpolationWavLinear` bit for bit (test).  Unwired, too.
- **The step is gone.**  The O₂-B edge moves from 684 to 681 nm and the last water
  edge from 890 to 888 nm, where the two methods agree, and every edge blends over
  3 nm.  Chosen on the `cal` half.  Roughness that the joint adds at 684 nm,
  relative to the away level, `test`: 10 % before, 0.2 % now; at the other edges
  ≤ 0.3 % (`final_seam.csv`).
- **Water vapour** is fitted with `setup(water='fit', irr=E)`, off by default.  If
  the fit fails, the water bands stay linear, with a warning.
- `o2='srf'` applies the method in the O₂ bands.  Q&A "Task 19".

**3. Metrics with the final table** (`final_metrics.py`; median reduction of the
excess, five solar lines, `srf`).  **In-sample:** the clear sequences built the
table.

| instrument | hold-out (`cal` table, `test` half) | final table, same `test` sequences | final table, all sequences |
|---|---:|---:|---:|
| 122302 | 64 % | 65 % | 65 % (61-71), n = 60 |
| 122304 | 51 % | 50 % | 49 % (47-51), n = 60 |
| 120242 | 56 % (4 sequences) | 58 % | 62 % (54-100), n = 9 |

- Sequence by sequence, the final table changes the reduction by +0.3, −0.3 and +1.1
  points in the median.  So the hold-out scores stand, and there is no sign of
  over-fitting.
- 122304 stays below the G3 minimum of 54 %.
- **`product`, the snippet as the processor would call it,** has a hold-out score for
  the first time: 65 %, 52 % and 56 %.  On the other four it equals `linear`.
- Before this I reran the hold-out with the new code.  Every method but `product` is
  identical to what G3 scored.
- With `product` the 683 nm peak changes by ≤ 0.17 % and the shoulders by ≤ 0.11 % in
  the median (`final_features.csv`).

**4. The September VEIT sample** (122304, 2026-06-04; one sequence, in no table).
- **On gate G3's metric, `srf` with the final table removes 50 % of the excess** and
  the snippet as called 50 %, in line with the 49-51 % of this instrument.  `ruddick2023`
  adds 3 %.  Ca H/K: 55 %.
- The SRFs fitted to the sequence itself give 27 %, and 63 % with the lab shape.  One
  sequence is noisy.
- **The script's own score looks worse:** it counts all ten lines of Ld/Ed, O₂-A
  included, and there `srf` removes only 13 % (the snippet 46 %, old `srf` 59 %).  In
  O₂-A `srf` makes Ld/Ed rougher on this sequence, which supports linear there.

- **A slip.**  I opened `figs/phase2/veit_three_methods.png` to check it.  It plots
  Ld/Ed of the September sample.  That sample is not part of the delivery, and the
  figure was already committed, but it is Kevin's unreleased L1A, and figures of
  spectra are for JXP to open.  No delivered spectrum was shown.
- Older scripts that compare with the L2 table or pattern now read `*_pre_l1a.csv`.
  `lab_compare.py` reads `srf_table_pre_lab.csv`, which is what its committed tables
  came from.  I reran it, `lab_report_check` and `phase2_srf_table --l1a`: their
  committed tables do not change.
- The committed Phase 3 tables of tasks 12-18 keep the old `product` column.
- Replaced, old version kept as `_pre_l1a`: `srf_table.csv`,
  `wavescale_window_pattern.csv`, `phase2_veit_check.csv`, `veit_three_methods.png`.
- New: `srf_table_sequences.csv`, `final_table_compare.csv`, `final_seam.csv`,
  `final_metrics.csv`, `final_metrics_diff.csv`, `final_features.csv`,
  `final_o2.csv` and their scripts.  Outside the repo: `phase3_holdout_ship/` and
  `phase3_final/`.  `pytest -q`: 217 passed.
- Learned: the snippet as it stood applied `srf` in the water and O₂ bands too; only
  the analysis script had the rule we agreed.  The rule now lives in the snippet, and the
  analysis calls it.
- Next: task 20a, the outline of the technical note.

### 2026-12-16 -- Task 20a: outline of the technical note (Opus 5.5)

- JXP's answer to Task 19: the O₂ bands stay linear.  The snippet already does this, so no
  code changed; noted under "Decisions already made".
- The outline is in Q&A "Task 20a": 9 sections, 3 appendices, 8 figures, 5 tables, and
  five questions.  Nothing is written.
- Learned:
  - the repository is described as public (`docs/provenance.md`), so `reports/` is not a
    private place; I did not check the setting on GitHub;
  - the uncertainty budget covers one sequence only and has to be extended in 20b.
- Next: 20b, after JXP's answers.

### 2026-12-16 -- Task 20b: the technical note (Opus 5.5)

- Read JXP's answers to Task 20a: the note goes in `reports/` and JXP pushes it; Figure 6 is
  generated but not pushed; the miss is told as proposed; the Summary is extensive; no
  requests to RBINS.
- **The note:** `reports/wiggles_technical_note.md`, for Kevin, Joel and the HYPERNETS team.
  Summary, 9 sections, 3 appendices, 8 figures and 5 tables as in the outline, plus Figure A1.
  The text alone is 11 A4 pages, appendices included; I estimate 14 with the figures, so
  over the 10 we agreed.  Authors and acknowledgements are placeholders.
- **Figure 6** is at `$OS_COLOR/hypernet/wiggles/note/fig6_before_after.png`.  I did not open
  it.  The script checked that the file is there, the curves are present (2, 2 and 1 per
  column; 121231 stays linear, so it has one), finite, within 391-901 nm and inside the axes.
  **For JXP to look at.**  The note describes it and says it is supplied separately.
- **New: the uncertainty budget** (`note_uncertainty.py`), 93 clear sequences of the three
  corrected instruments, final table, the snippet as shipped.  Each input moved by its error;
  300 Monte Carlo draws on one sequence per calibration period agree within 1 %.  Rms, % of Ed:

  | | five solar lines | Ca H/K | away, 400-680 nm |
  |---|---:|---:|---:|
  | total | 0.30 | 1.17 | 0.21 |
  | scan noise alone | 0.18 | 0.35 | 0.18 |
  | size of the correction | 0.86 | 3.63 | 0.31 |

  - The three terms missing before: window weights 0.03 % (0.33 % at Ca H/K), the exponent p
    0.02 %, and solar fine structure the model lacks 0.13 %.  The last was not in the outline;
    it is estimated from E / model itself.
  - The O₂ model error has no term, because those bands stay linear.  Instead the budget gives
    what `srf` would change there: 2.3 % (O₂) and 0.37 % (water).
  - For the scales I used the spread between sequences, not the error of the median.
- **Figures** (`note_figures.py`, to `reports/figs/note/`): 1-5, 7, 8 and A1 show models,
  widths, scores and uncertainties only.  I opened and checked those eight.
- **Checks** (`note_check.py`): 38 table rows and 37 text fragments rebuilt from the
  committed CSVs, all links, the captions, and that Figure 6 is neither linked nor in the repo.
  `--uncovered` lists the other lines with numbers; I read those by eye.
- **Wording that differs from earlier logs:**
  - Figure 3 and the Summary give 64-85 % (H2) and 2-13 % (H1): medians of the ratio per
    sequence.  Task 5's 52-85 % and 2-11 % were ratios of medians.
  - The note says the Release 2 reflectance of all sequences, the test half included, had been
    examined before the split.
- **A bug fixed on the way:** two workers could write the same model-irradiance cache file at
  once, and one read it half-written.  `emod.build_emod` now writes to a temporary file and
  renames it.  All files in the cache were checked and are sound.  No result changes.
- `CLAUDE.md` describes `reports/`; `hypernet/wiggles/__init__.py` lists the three scripts.
- New files: the note, `reports/figs/note/*.png` (8), `note_uncertainty.{py,csv}`,
  `note_uncertainty_spectrum.csv`, `note_figures.{py,csv}`, `note_check.py`,
  `tests/test_note.py` (5 tests).  `pytest -q`: 222 passed.
- Learned: with scan noise included, the correction is about three times its uncertainty near
  the lines.  The structure that remains after it is not in the budget.
- Next: JXP reads the note and looks at Figure 6.  Then task 21.

### 2026-12-16 -- Task 21: docstrings and the docs page (Opus 5.5)

- **Docstrings** of `hypernet/snippets/interpolate_wav_srf.py`: the module, the class and all
  10 functions, helpers included.  Every input and output is on its own line with its type,
  shape and unit; also the attributes, errors and warnings.  References to our gates, tasks
  and prompt files are gone, since RBINS cannot use them.  Only docstrings and one comment
  changed: the syntax trees without docstrings are identical.
- **Two errors in the old wiring instructions, now corrected:**
  - The date was passed as `str(acquisition_time)`.  The processor holds that variable in
    seconds since 1970, so the table lookup would have raised an error on every sequence.  It
    is now `np.datetime64(int(...), "s")`.
  - `srf_inputs=True` cannot go through the processor's factory, which passes the same keywords
    to every class.  The class must be built directly.  Tested with the processor's arguments
    for `punpy`, on simulated data.
- **The page** `docs/wiggles_interpolate.md`: purpose, method, what happens per instrument,
  installation, use, a complete example on simulated data, the processor changes, options,
  uncertainties, error messages, held-out results.  It is in a second toctree of
  `docs/index.md`, "The hypernet package".  It shows Figure 1 of the note (model only).
- **Checked:** the example also runs from an empty data folder (about 1 min, 130 MB
  downloaded).  The site builds; its one warning is old (below).  I looked at the rendered page.
- `hypernet/tests/test_snippet_docs.py` (18 tests): each argument has a typed line, the page's
  tables agree with `srf_table.csv` and the note, the example prints what the page says.
- Learned:
  - `edinterp.choose_method` gives `linear` for 122302 if it is handed the table's own SRFs
    (0.14 nm), while the table says `srf` (0.40 nm, from Gaussian fits).  The snippet uses the
    table when it gets an instrument and a date, so results are not affected.  Docstring and page
    say to pass `method` otherwise.
  - The site does not render `$...$`; use the `{math}` role.
  - `docs/wiggles_planning.md` is also served on the site, unlisted.  Not changed.
- Next: JXP answers Q1 of Task 21.  Then task 22.

### 2026-12-16 -- Task 22: adding a new instrument (Opus 5.5)

- JXP inserted this task; the hand-over and reply are now task 23.
- **There was no code for it.**  `final_table.py` needs the intermediate files of Kevin's
  delivery and the laboratory data.  So I wrote `hypernet/new_instrument.py`:
  `python -m hypernet.new_instrument <folder of L1A files> --output my_srf_table.csv`.  It
  fits the clear sequences and writes a copy of the shipped table with an E and an L row added.
  The snippet takes it through `table=`.  No laboratory data are needed.  The snippet's code and
  the shipped table are unchanged (one docstring line now points to the module).
- **The section** "Adding a new instrument" in `docs/wiggles_interpolate.md`: which files, the
  command, what to check, how to use the table, the E shape, and what the check proves.  It also
  covers recalibrations.
- **Check** (`hypernet/wiggles/new_instrument_check.py`, `.csv`): our seven instruments (nine
  calibrations, 165 clear sequences), each built as if new.  Same method in all nine; widths
  within 0.005 nm, wavelength scales identical.
  - Random subsets: with 3 sequences the method is right in at least 95 % of draws, with 5 in
    98 %.  The scatter of L minus E is 0.04-0.08 and 0.04-0.06 nm.
  - A Gaussian E instead of the super-Gaussian changes Ed by 0.1-0.2 % rms (400-680 nm), and
    up to 1 % at single pixels.
- **Limits:** this shows that the command follows our recipe, not that the correction works on an
  unseen instrument; the page says so and asks for a comparison on other sequences.  The common
  window pattern was derived from these same seven instruments.
- `tests/test_new_instrument.py` (5 tests) runs the command on simulated L1A files with known
  widths and shift, and recovers them.  `pytest -q`: 245 passed.  The site builds.
- Learned: the wavelength shift is only right for spectra that carry the window pattern common to
  all HYPSTARs; without it a simulated spectrum comes out 0.04 nm off.
- Next: Q1 of Task 21 is still open.  Then task 23.

### 2026-12-16 -- Task 23: hand-over and reply (Opus 5.5)

- Read JXP's answer to Q1 of Task 21 (the default), and that asks #3-#5 of the interim report
  stay in.
- **Deliverables of plan §7: all there, with tests.**  Self-calibration (`srfcal`), model
  irradiance (`emod`), interpolation and uncertainties (`edinterp`), `rt/osoaa.py`, the snippet
  and table, the technical note with its uncertainty budget.
- **The reply:** `correspondence/wiggles_reply_l1a.txt`, plain text, for JXP to send.  Not sent.
  - Ask #4 (stray light) is reworded: stray light was our leading candidate for the common
    window pattern in October, and the note now favours the solar reference spectrum.
  - Ask #5 is updated: the files say version 2.1.0; the irradiance `u_rel_*` are zero in all
    L1C files (counted).
  - It asks about Figure 6 and the September figure.  The latter is already public, on
    `more_data`.
- **The drop-in files:** ten for the class, four more for `new_instrument`.  Tested alone in a
  scratch copy, through the processor's own factory, with simulated spectra: `mcsteps` 0 and 50,
  both fine, and 122305 equal to `InterpolationWavLinear` bit for bit.  The list is now in
  `docs/wiggles_interpolate.md`; `tests/test_drop_in_files.py` (2 tests) copies the files and
  runs them.
- **Found:** the public processor calls `punpy`'s `run()`, renamed in 1.0.7, so it needs `punpy`
  1.0.6 or earlier with any class.  Docstring, page and reply say so.
- **Corrected from Task 22:** the page told users to leave out the E shape if unknown, as if that
  cost nothing.  It changes Ed by only 0.1-0.2 % rms, but only 49-63 % of the gain near the
  lines remains (the note, §5).  The page and the reply now say this.
- Not tested: the whole processor, and any Python older than ours (the files parse as 3.8).
- `pytest -q`: 247 passed; `note_check` agrees; the site builds.
- Next: JXP attaches the note and Figure 6, and sends the reply.  The docs page goes to the
  branch Read the Docs builds after that.

### 2026-12-17 -- Task 24: prompt doc for the note's revision (Fable)

- Read Kevin's review of the technical note.  The file is
  `correspondence/kevin_tech_note_comments1.txt`; the prompt names
  `kevin_tech_note_comments.md`, which does not exist.
- Wrote `claude_prompts/wiggles/tech_note_edits.md`: goal, conventions (model
  now Fable), context with a table of his eleven comments against what we
  already know, eight proposed tasks, a Setup #0 prompt and ten questions.
- The note, the code and the docs are unchanged.
- Learned:
  - Kevin confirms the formula and disputes no result.
  - Four of his points need work we have not done: the sun's share against the
    atmosphere's (and NO₂), the sensitivity of the metric to its step, tests of
    the Appendix A pattern, and a picture of the lab SRF.
  - His comment on inelastic processes points to one we never estimated: Raman
    scattering in the water fills solar lines in Lw, not in Ed.  It is a
    candidate for the floor at VEIT.
- Next: JXP answers the questions in the new doc; work continues there.
