# Gate G0 -- SRFs, stability and wavelength scale

**Final report, from the L1A delivery.  Closed 2026-12-16:** JXP confirmed the E
shapes, the class of 122303 and the plan edits (Q&A "Task 11" of
`wiggles_l1a_prompts.md`).

*2026-12-16, L1A prompts task 11 (Opus 5.5).  Not part of the published docs.
It replaces the provisional report, kept as `gate_G0_provisional.md`.*

*Criteria: `docs/wiggles_planning.md` §4.  Data: the 224 delivered sequences.
The SRF table, shapes and scales use only the 83 clear sequences of the `cal`
half; the stability tests use all sequences.  Numbers: tasks 1-10 (Logs of
`wiggles_l1a_prompts.md`) and `python -m hypernet.wiggles.l1a_g0_numbers`
(`l1a_g0_numbers.csv`).  Widths are in nm; ΔFWHM = FWHM_L − FWHM_E, with
Gaussian-equivalent widths.*

## Verdict

**G0 passes.  Part B can start.**

- **(a) SRF mismatch: pass, per instrument.**  `srf` on 120242, 122302 and
  122304 (ΔFWHM 0.38-0.54); `linear` on 121222, 121231, 122303 and 122305
  (−0.10 to +0.05).  Every class agrees with the lab, now without an override.
- **(b) Stability: pass.**  An instrument keeps its SRF across sun angle, sky
  and season.  A per-instrument table is the right product.
- **(c) Wavelength scale: triggered, on 121231 only,** at the red end.  The
  shift and stretch correction stays on for every instrument.
  *Changed at gate G3 (2026-12-16): it is applied only on the three `srf`
  instruments.  On the others, 121231 included, it brought no gain.*

**The weakest points:**
- 120242 and 121222 (2021) rest on 3 sequences each, 121222 (2025) on 4;
- widths are measured from 395 to 865 nm only.  Beyond that, the 936 nm water
  band included, they are extrapolated;
- the common window pattern is removed but only partly explained.

## The criteria

| | Criterion (plan §4, shortened) | Result | Status |
|---|---|---|---|
| (a) | ΔFWHM below 0.15: `linear`; above: `srf`.  The lab cross-checks; L1A decides a disagreement | Largest `linear` value 0.05, smallest `srf` value 0.38.  No class changes when any one sequence is left out, with the old window weights, or without a fitted curve | **Pass** |
| (b) | Spread below ~0.2; recalibration jumps below ~0.1; lab epochs agree to ~0.2 | Standard deviation ≤ 0.114 (E), 0.169 (Ld), 0.195 (Lu).  Jumps ≤ 0.045.  Lab epochs ≤ 0.12 (provisional report) | **Pass** |
| (c) | Offset or scale error beyond ~0.1 anywhere in 390-870 nm on some instrument: correct the wavelengths first | 121231 at 870 nm: E +0.13 ± 0.02, Ld +0.21 ± 0.02.  All others ≤ 0.092.  Centroid offsets ≤ 0.064 | **Triggered; handled** |

### (a) The classes

| instrument, RAD cal | n | ΔFWHM | one sequence left out | old weights | no curve | L2 | lab | class |
|---|---:|---:|---|---:|---:|---:|---:|---|
| 120242, 2024-11 | 3 | 0.38 ± 0.03 | 0.38 to 0.45 | 0.56 | 0.46 | 0.35 | 0.44 | srf |
| 121222, 2021-10 | 3 | −0.10 ± 0.07 | −0.18 to −0.06 | −0.02 | −0.04 | −0.06 | −0.04 | linear |
| 121222, 2025-03 | 4 | 0.00 ± 0.08 | −0.04 to 0.02 | −0.06 | 0.00 | −0.05 | −0.04 | linear |
| 121231, 2021-10 | 13 | −0.03 ± 0.03 | −0.05 to −0.01 | 0.04 | −0.03 | 0.04 | 0.02 | linear |
| 122302, 2023-01 | 24 | 0.39 ± 0.02 | 0.38 to 0.41 | 0.39 | 0.43 | 0.44 | 0.47 | srf |
| **122303, 2023-01** | 6 | **0.05 ± 0.03** | 0.02 to 0.09 | −0.02 | 0.02 | **0.17** | −0.02 | linear |
| 122304, 2023-01 | 8 | 0.54 ± 0.03 | 0.52 to 0.58 | 0.49 | 0.47 | 0.49 | 0.40 | srf |
| 122304, 2024-11 | 12 | 0.45 ± 0.04 | 0.41 to 0.47 | 0.42 | 0.44 | 0.39 | 0.39 | srf |
| 122305, 2023-01 | 10 | 0.05 ± 0.03 | 0.03 to 0.07 | −0.01 | 0.06 | 0.03 | −0.06 | linear |

- "No curve" is the median over the windows of the measured Ld − E difference,
  without the quadratic.  "Old weights" are those of the L2 table.
- The errors are bootstraps over the sequences.  For 3 or 4 sequences they are
  too small; the choice of window weights moves 120242 by 0.18.
- **122303 is settled.**  Its L2 value of 0.17 came from the noisy window
  weights: with equal weights L2 gives 0.02 as well (task 3).
- L1A is not closer to the lab overall: the mean |ΔFWHM − lab| is 0.074,
  against 0.060 for L2.  122304 in 2023 is 0.14 above the lab.
- H2 (the SRF mismatch) predicts 52-85 % of the measured wiggle on the narrow-E
  instruments, H1 (the grid offset) 2-11 %.  On the others H1 and H2 together
  are 6-18 %, so their line structure has another cause (task 5).

### (b) Stability

- **Sun angle:** E +0.002 and Ld +0.004 per 10°, negligible.
- **Sky:** E does not change.  Ld appears about 0.03 narrower from clear to
  overcast; this goes away when line in-filling is fitted, so it is not the
  SRF.  Only 3 sequences are overcast.
- **Same instrument at two sites** (122302): E agrees to 0.002 ± 0.007,
  Ld differs by 0.027 ± 0.010.
- **Recalibrations:** 122304 E +0.024 ± 0.009; 121222 E −0.045 ± 0.015.  Both
  unexplained, both below 0.1.  Read from the fitted curves at single
  wavelengths the jumps are up to 0.09 ± 0.05 (121222 E, 700 nm).  The table has one row per calibration period,
  so they are followed anyway.
- **Single sequences** look noisier than they are.  Window by window the spread
  is 0.014-0.033; the rest is noise of the fitted curve.  The full *range* of
  single-sequence curves does exceed 0.2 (up to 0.96), for the same reason.
- **Ld and Lu agree** in the blue once in-filling is fitted.  Above 600 nm Lu is
  0.04-0.05 narrower, which is not explained.

### (c) The wavelength scale

Scale error after removing the common window pattern, period medians:

| | at 390 nm | at 870 nm | spread of single sequences, 390 / 870 nm |
|---|---|---|---|
| E | −0.075 to +0.043 | −0.011 to +0.127 | 0.02 / 0.04 |
| Ld | −0.092 to −0.002 | −0.040 to +0.205 | 0.02 / 0.05 |

- With the window pattern left in, 8 of the 9 Ld groups exceed 0.1 (up to 0.35)
  and 2 of the 9 E groups.  That is where the provisional report's 0.1-0.24 on
  every Ld channel came from.
- **The period median will do most of the work.**  A single sequence meets the
  0.03 error limit in 37 % of the clear E spectra and in 1 of 83 for Ld.
- That is acceptable.  The spread of single sequences about the median is a
  ceiling on what the median misses, and it is typically at or below the 0.05
  that gate G1 allows.  It exceeds 0.05 at 870 nm for E on 121222 (2021) and
  122305 (0.06), both `linear`, and for Ld on four groups (up to 0.08, 120242).
- The scale affects what is left of the wiggles by ≤ 1 % (task 5).

## Per-instrument SRF summary

From `hypernet/data/srf_table_cal.csv`.  E at 550 nm is the width of the SRF as
used; in brackets, its Gaussian equivalent.

| instrument, RAD cal | E shape | E at 550 nm | Ld at 550 nm | method | E grid |
|---|---|---:|---:|---|---|
| 120242, 2024-11 | flat-topped, p 2.53 (lab) | 2.36 (2.18) | 2.56 | srf | verified |
| 121222, 2021-10 | Gaussian | 2.69 | 2.58 | linear | verified |
| 121222, 2025-03 | Gaussian | 2.63 | 2.63 | linear | verified |
| 121231, 2021-10 | Gaussian | 2.80 | 2.77 | linear | verified |
| 122302, 2023-01 | flat-topped, p 2.93 (lab) | 2.44 (2.19) | 2.57 | srf | verified |
| 122303, 2023-01 | Gaussian | 2.64 | 2.69 | linear | verified |
| 122304, 2023-01 | flat-topped, p 2.46 (field) | 2.42 (2.24) | 2.80 | srf | verified |
| 122304, 2024-11 | flat-topped, p 2.46 (field) | 2.46 (2.29) | 2.73 | srf | verified |
| 122305, 2023-01 | Gaussian | 2.61 | 2.67 | linear | verified |

- A Gaussian E is excluded on all three narrow-E instruments.  The shape was
  chosen from the solar lines in E, by a rule fixed beforehand, without looking
  at ρw.
- On 122304 the rule gave the lab shape for 2023 (by 0.004 in p) and the field
  shape for 2024.  JXP chose one field shape for both (Q&A Task 8).

## What the delivery had to confirm

From the provisional report:

- [x] **E widths on native grids.**  All 7 instruments fitted.  The width of
      a sequence agrees between L1A and L2 to 0.011.  With the old window
      weights, 8 of 9 E curves meet 0.07; 121222 (2021) missed by 0.003.  With
      equal weights all do, within 0.027.
- [x] **The class of 122303:** `linear`.  *Confirmed by JXP.*
- [x] **The E wavelength grids:** all six inferred epochs verified, to
      2.5e-5 nm.  This includes 121222 after 2025-03, 122302 and 122304 (the
      2024-09 lab epoch is indeed unused), and 120242's 1539-pixel window.
- [x] **The E shape in sunlight:** flat-topped.  *Shapes confirmed by JXP,
      per instrument.*
- [x] **Scan-level stability:** broken cloud changes E by −0.009 ± 0.005, and
      low sun by +0.013 ± 0.004.  The S/N limit of `calibrate_srf` is sound;
      its error limit is now 0.07.
- [x] **Ld = Lu**, in the blue, with in-filling fitted.  The red difference
      (0.04-0.05) is open.
- [ ] **The cal files: reopened as "cannot be settled".**  We have the public
      v2.1 set, not v2.3.  Its wavelengths match ours.  It holds no SRF, and
      nothing after January 2023 for 122304, so it cannot explain that
      instrument's +0.024 jump.  The jump is too small to hold up the gate.

Also settled since: the fault in O₂-A and O₂-B on VEIT is in the model
irradiance, not the E shape (task 8); and the L2 width bias columns are gone
from the table.

## What it means for the code

| | now | after G0 |
|---|---|---|
| `TABLE_IS_DEFAULT` | True | **True.**  `calibrate_srf` stays the alternative |
| `APPLY_CENTROID_OFFSET` | False | **False.**  The scale fit contains the offset.  The offsets are also biased by the window pattern (task 7) |
| `srf_table.csv` | from L2, `provisional` | unchanged until task 19.  Part B uses `srf_table_cal.csv` |
| lab override for 122303 | active in `srf_table.csv` | not needed in the L1A tables |

The docstring of `hypernet/srftable.py` now says that G0 is closed.  No switch
changed value.

## Open issues, none blocking

1. **G3 is a close call on 122304.**  The forecast reduction is 41 %, at the
   threshold of about 40-46 % for its ΔFWHM.  122302: 54 %; 120242: 46 %.  These
   are predictions on the `cal` half; `srf` itself was not run.
2. **Half or more of the wiggle remains** after the predicted part is removed,
   and part of that is shared with the E ≈ L instruments.  Cause not tested.
3. **The window pattern** (0.12 rms).  It is fixed in wavelength.  Water vapour
   explains 33 % of its variance in E and 48 % in Ld.  The rest is the size of
   the HSRS reference's own uncertainty, which is the leading candidate.
4. **936 nm.**  `srf` is no better than `linear` there, probably because the
   widths are extrapolated.  The water bands stay linear by default.
5. **O₂-A and O₂-B** are run both ways in Part B and not scored.
6. **121231** is `linear` but has the largest scale error.  E and Ld differ
   by 0.08 at 870 nm.  The snippet applies the scale there too, so its
   `linear` is not the processor's.  Part B should report both.

## Edits to the plan

The four edits to `docs/wiggles_planning.md` §4 in Q&A "Task 11", question 3,
were approved by JXP and applied on 2026-12-16.
