# Gate G3 -- does the correction work on real data?

**Closed 2026-12-16: option A.**  JXP accepted `srf` on 122304 with the miss on
record, dropped the scale correction on the four E ≈ L instruments, left water
vapour off by default and approved the plan edits (Q&A "Task 18" of
`wiggles_l1a_prompts.md`).  The fixed limits and the verdict against them stand
as written below.

*2026-12-16, L1A prompts task 18 (Opus 5.5).  Not part of the published docs.*

*Criterion: `docs/wiggles_planning.md` §4, with the numbers fixed before any
scoring (Q&A "Setup #0b", question 1, and "Setup #0", question 8).  Data: the
`test` half, 111 sequences; the SRF table, shapes and wavelength pattern come
from the `cal` half only.  Numbers: tasks 12-17 (Logs) and `python -m
hypernet.wiggles.phase3_g3_numbers` (`phase3_g3_*.csv`).*

*"Excess" is the rms of ρw'' near the five solar lines (G band, Hβ, Mg b, Na D,
Hα) above its level away from all lines, √(rms²_line − rms²_away), at h = 1 nm.
Reductions are medians over sequences, relative to the current product
(`linear`), with 95 % intervals.  ΔFWHM = FWHM_L − FWHM_E.*

## Verdict

**G3 is not passed as the rule was fixed.  Two checks fail, on two of the five
judged instruments:**

1. **122304, gain:** `srf` removes 51 % (46-55) of the excess; the minimum was
   54 %.
2. **121231, no harm:** correcting only the wavelength scale raises the excess by
   19 % (−3 to +122 %); the limit was 5 %.

122302, 121222 and 122305 pass.  So do all checks of the control regions.

**What the data show, the two failures aside:**
- `srf` removes half to two thirds of the line excess on the three narrow-E
  instruments, in every one of the 63 `test` sequences that has an excess.
- `ruddick2023` removes none of it.  It adds 3-5 %, as Phase 1 predicted.
- No real spectral feature changes detectably.

**Recommendation (accepted):** keep `srf` for 120242, 122302 and 122304, with 122304's miss on
record, and leave the four E ≈ L instruments exactly as the processor has them.
The second part removes failure 2 instead of redefining it.  Both choices are
made after seeing the data, and both are JXP's decisions.

**The weakest points:**
- 122304 falls 3 points short of the minimum and 21 points short of the
  prediction, and the explanation below is only partly tested;
- after `srf`, the G band and Mg b still stand out (1.55 and 1.34 times the away
  level, against 1.2 on the E ≈ L instruments);
- 120242 has 4 `test` sequences, so its result carries little weight;
- nothing independent confirms the corrected ρw: PANTHYR is too coarse.

## The criterion

| Check, as fixed | Result | Status |
|---|---|---|
| Gain ≥ ¾ of the prediction, 122302 | 64 % against a minimum of 49 % | **Pass** |
| Gain ≥ ¾ of the prediction, 122304 | 51 % against a minimum of 54 % | **Fail** |
| ≥ 80 % of sequences improve, 122302 and 122304 | 29 of 29 and 30 of 30 | **Pass** |
| No harm: excess ≤ 1.05 times `linear`, 121222 and 122305 | 1.001 and 1.000 | **Pass** |
| No harm, 121231 | 1.193 | **Fail** |
| Level away from lines within its limits, all five | 0.854 to 1.010 | **Pass** |
| Control regions unchanged (plan §4) | Fluorescence peak ≤ 0.27 %, water shoulders ≤ 0.22 % | **Pass** |
| Residual no longer correlates with Ed''/Ed (plan §4) | −0.09 and 0.01 against the model irradiance | **Met, but a weak test** |

The plan's older wording gives the same answer: it quotes 60-75 % at ΔFWHM 0.5 nm,
and 122304 (0.45-0.54) gives 51 %.

## By instrument

**Narrow-E, `srf`**

| | n | reduction | predicted | minimum | improved | away level (allowed from) | result |
|---|---:|---:|---:|---:|---:|---:|---|
| 122302 | 30 | 64 % (60-72) | 65 % | 48.5 % | 29/29 | 0.854 (0.831) | pass |
| 122304 | 30 | **51 %** (46-55) | 72 % | 53.7 % | 30/30 | 0.872 (0.762) | **fail** |
| 120242, *low statistics* | 4 | 56 % (44-100) | 64 % | 48.1 % | 4/4 | 0.849 (0.834) | would pass |

- One 122302 sequence has no excess to reduce, so it counts in n only.
- 122304 misses in both calibration periods: 49 % against 56 % (2023) and 51 %
  against 52 % (2024).
- The hold-out costs little.  The `cal` half gives 67 % on 122302 and 49 % on
  122304.

**E ≈ L, wavelength scale only (`linear_scaled`)**

| | n | excess ratio, the rule | rms near the lines, *post hoc* | lower in | away level | result |
|---|---:|---:|---:|---:|---:|---|
| 121222 | 10 | 1.001 (0.98-3.8) | 1.011 | 2/10 | 1.010 | pass |
| 121231 | 16 | **1.193** (0.97-2.2) | 1.005 | 5/16 | 0.992 | **fail** |
| 122305 | 15 | 1.000 (0.97-1.01) | 1.001 | 5/15 | 1.003 | pass |
| 122303, *low statistics* | 6 | 1.020 (1.02-1.06) | 1.015 | 0/6 | 1.007 | would pass |

## Failure 1: 122304 falls short

Everything here was looked at after the result.  It explains; it does not
change the verdict.

- **The prediction was too optimistic at VEIT.**  122305, at the same site and
  without an SRF mismatch, keeps an excess of its own.  If 122304 cannot go below
  that, the most it can gain is 59 % (53-65), not 72 %.  ¾ of that is 45 %.
- **What remains looks like that floor, mostly.**  After `srf` the fine structure
  near the lines correlates at 0.70 between the two instruments (0.36 before).
  122304 ends 1.27 times (1.06-1.49) above the floor over both halves: at the
  floor on `test`, 1.5 times on `cal`.
- **The E shape may be part of it.**  If 122304's E were Gaussian instead of
  flat-topped, the twin would predict 59-61 %.  Gate G0 excluded a Gaussian from
  the lines in E itself.
- The cause of the floor is open: the water, the sky, or a calibration feature
  common to both instruments.

## Failure 2: 121231, and what the scale correction is for

- **The measured quantity is unstable there.**  In turbid water the lines hardly
  stand out (1.03 times the away level), and 4 of 16 sequences have no excess.  The
  rms near the lines changes by 0.5 %.  (Q&A "Task 13" gave this as a ratio of 1.000;
  the committed table says 1.005.)
- **But the sign is consistent, on all four instruments.**  The scale correction
  raises the rms near the lines in 70 of the 95 sequences of these instruments,
  `test` and `cal` together, and in all 12 of 122303.  The medians are 0.2-1.3 %.
- So on these instruments it costs a little and gains nothing.  Leaving it out
  gives back the current product exactly, and "no harm" then holds by
  construction.
- 121231 was also the only instrument that triggered the scale criterion of gate
  G0.  Correcting it does not reduce the wiggles there.
- On the narrow-E instruments the scale stays: `srf` needs it to place the model
  lines.

## Control regions

- **Fluorescence peak (683 nm):** the median change is at most 0.27 %, or 0.13 of the
  scatter between the scans of a sequence.  The largest single change is 0.39 of
  that scatter.
- **Water shoulders (600-830 nm):** at most 0.22 %.
- **Not too smooth:** the away level stays above its limit in the median on all seven
  instruments.  Two blemishes: 9 of 30 single 122302 sequences fall below it, and
  120242 misses it on the `cal` half (0.827 against 0.834, 5 sequences).
- **O₂ bands, not scored** (narrow-E, rms relative to `linear`): `srf` gives 0.90 in
  O₂-A and 0.86 in O₂-B, `ruddick2023` 1.18 and 1.12.
- **PANTHYR at VEIT cannot decide anything.**  `srf` brings 122304 closer to it with one
  pair of PANTHYR radiometers (0.90, 15 pairs) and farther with the other (1.15,
  5 pairs).  At PANTHYR's 10 nm the correction changes ρw'' by about 1 % or less.

## Correlation of the residual with Ed''/Ed

Medians, 400-700 nm:

| | `linear` | `srf` | E ≈ L instruments, `linear` |
|---|---:|---:|---:|
| against the model irradiance, 122302 / 122304 | −0.42 / −0.35 | −0.09 / 0.01 | −0.02 to 0.04 |
| against the instrument's own Ed | −0.60 / −0.58 | −0.23 / −0.25 | −0.16 to −0.29 |

- The correlation with the model irradiance goes to about zero.  The one with the
  instrument's own Ed stops at the level of instruments without a mismatch,
  because the noise of Ed is in both sides.
- The plan's trigger for revisiting the SRF model is not met.  Phase 2 found
  |r| < 0.2 even for a wrong shape, so this does not prove that the shape is right.

## The Ring effect

- **The test as written is positive.**  The filling-in of the lines grows with the
  share of reflected sky at Ca H/K, the G band and Mg b.
- **It does not show the Ring effect,** for two reasons.  The slopes (0.22-0.70) are at
  least ten times what the filling-in of the sky itself allows.  And they disappear
  when a small additive light, a fixed share of Ed, is allowed for.
- `srf` does not cause it: `linear` has the same slopes.  Nothing is modelled.

## The water-vapour option

**It buys nothing here, and should stay off by default.**

Narrow-E, `test` (64 sequences), rms of ρw'' relative to `linear`:

| | 720 nm | 820 nm | 936 nm | solar lines |
|---|---:|---:|---:|---:|
| `srf` | 0.997 | 0.998 | 0.998 | 0.616 |
| `srf` with fitted water vapour | 0.999 | 1.001 | 0.996 | 0.617 |
| sequences it improves | 41 % | 36 % | 42 % | 44 % |

- Its effect on single sequences is −2 to +4 %, with no net gain.
- The water bands therefore stay on linear interpolation.  The fit remains an option
  in the snippet, as task 19 asks, with a note that it did not help here.

## Options

| | What it means | For | Against |
|---|---|---|---|
| **A (chosen)** | `srf` on 120242, 122302 and 122304, with the miss on record.  Plain `linear`, no scale correction, on the other four | Every narrow-E sequence with an excess improves; nothing is harmed; the E ≈ L product does not change | Accepts 122304 below the fixed minimum |
| B | Revisit the E shape of 122304 first (the Phase 2 extension in plan §9), then Part C | Might explain some of the shortfall | The shape already comes from the lines in E.  Tuning it on ρw'' would use up the `test` half, and the floor allows at most about 8 points more |
| C | `srf` on 122302 and 120242 only | Follows the rule to the letter | Leaves 122304 with twice the line excess it could have |
