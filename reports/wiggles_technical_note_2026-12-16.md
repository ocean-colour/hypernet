# Spectral wiggles in WATERHYPERNET water reflectance: cause, correction and test on 224 HYPSTAR sequences

**[Authors and affiliations to be agreed]**

*Frozen: this is the draft of 16 December 2026 that Kevin Ruddick reviewed; it is not
updated.  The current draft is [`wiggles_technical_note.md`](wiggles_technical_note.md).*

*Technical note, draft of 16 December 2026, for the HYPERNETS team.*

---

## Summary

**The problem.**  Water reflectance spectra from HYPSTAR instruments carry small
"wiggles" at the wavelengths of the solar absorption lines.  They are up to a few percent of
ρw, but they dominate its second derivative, which is used to detect
phytoplankton pigments.  The water does not make them.  ρw is the ratio of a radiance to
an irradiance, and these come from two channels of the instrument, L and E, whose pixels
lie at different wavelengths and whose resolution can differ.  Where sunlight has a sharp
line, the two channels record it differently, and the line does not cancel in the ratio
(Figure 1).

**The cause, on three of the seven instruments, is a difference in resolution.**
- On HYPSTARs **120242, 122302 and 122304** the irradiance channel is sharper than the
  radiance channel: its response function is 0.39 to 0.52 nm narrower, out of 2.6
  to 2.8 nm.  Laboratory lamp spectra show the same on each of them (Figure 2).
- This difference predicts 64 to 85 % of the wiggle measured at each solar line.  The
  offset between the pixel grids, the cause proposed first, predicts 2 to 13 %
  (Figure 3).
- On the other four, **121222, 121231, 122303 and 122305**, the two channels agree to
  within 0.09 nm.  Their wiggles are weaker, and neither cause explains them.

**The correction changes one term of a published formula.**  Ruddick et al. (2023) move
the irradiance to the radiance pixels with the help of a model solar spectrum, seen
through the irradiance channel's response.  We use the same formula but let the model
*at the radiance pixel* be seen through the *radiance* channel's response.  The corrected
irradiance then has the resolution of the radiance it is divided into.

**We tested it on 224 sequences from five sites.**  Half of them set the response
functions; the other half tested the correction.  What we score is the *line excess*:
how much the second derivative of ρw stands out near five solar lines, above its level
elsewhere.

| instrument | sequences tested | line excess removed | predicted | minimum set beforehand | improved |
|---|---:|---:|---:|---:|---:|
| 122302 | 30 | **64 %** (60-72) | 65 % | 48 % | 29 of 29 |
| 122304 | 30 | **51 %** (46-55) | 72 % | 54 % | 30 of 30 |
| 120242 | 4 | **56 %** (44-100) | 64 % | 48 % | 4 of 4 |

*Medians, with 95 % intervals in brackets.  One 122302 sequence has no line excess to
remove.*

- **The correction removes half to two thirds of the line excess**, in every sequence
  that has one (Figure 5).
- **122304 missed the target.**  Before the test we required three quarters of the
  predicted gain, which is 54 % for this instrument; it reached 51 %.
  - We recommend the correction for it all the same, because all 30 sequences improve.
  - The likely reason, which we found only after the test, is that something common to
    both instruments at that site also makes wiggles.  That would limit any correction of
    this kind to about 59 % (§6.5).
- **The formula of Ruddick et al. (2023) does not help on these instruments.**  With the
  irradiance response on both sides, the line excess grows by 3 to 5 %, as our
  simulations predicted.  It corrects the pixel offset, which is not the main cause here.
- **Real features stay as they are.**  The height of the chlorophyll fluorescence peak at
  683 nm changes by less than 0.3 % in the median, far below its scatter between scans
  (Figure 7).
- **The correction is larger than its uncertainty.**  Near the five lines it changes the
  irradiance by 0.86 % (rms), with an uncertainty of 0.30 %, scan noise included
  (Figure 8).  The absolute calibration of the instrument is not part of that figure.

**What we suggest.**

| instruments | interpolation of the irradiance |
|---|---|
| 120242, 122302, 122304 | the corrected method, with both response functions |
| 121222, 121231, 122303, 122305 | linear, exactly as today |

In the oxygen and water-vapour bands all instruments keep linear interpolation, because
our model irradiance is not good enough there.  The code is one Python class that can
take the place of the processor's present one (§8).

**What remains open.**  A third to a half of the line excess is still there after the
correction, and we do not know all of its causes.  The one independent instrument among our
sites, PANTHYR at VEIT, is too coarse to confirm the corrected spectra.  For 120242 the evidence is
thin, with four test sequences.  And we do not know why three instruments have a sharper
irradiance channel (§9).

---

## 1. The problem

A HYPSTAR measures the downwelling irradiance Ed with its E channel, and the upwelling
and sky radiances Lu and Ld with its L channel.  The processor subtracts the reflected
sky from Lu to get the water-leaving radiance Lw, and forms

```math
\rho_w = \pi L_w / E_d .
```

The two channels have different pixel wavelengths, so Ed is first moved to the L pixels,
today by linear interpolation.  Sunlight is full of absorption lines much narrower than
the instrument's resolution.  They cancel in the ratio only if both channels see them
alike.  There are two ways they may not:

- **The pixel grids differ.**  Linear interpolation between two E pixels rounds off
  structure that the L pixel between them records.
- **The response functions differ.**  Each channel smooths sunlight with its own spectral
  response function (SRF).  If one is narrower, it sees deeper lines.

![Figure 1](figs/note_2026-12-16/fig1_problem.png)

*Figure 1.  How a wiggle arises, for the solar G band at 431 nm.  Everything here is
computed from a model solar spectrum; no measured data are shown.  (a) The same sunlight
as seen by the E channel (blue) and the L channel (orange) of HYPSTAR 122304.  E is
sharper and records a deeper line.  (b) The error this causes in the reflectance of a
perfectly smooth target.  With linear interpolation (grey) it reaches 3.1 %.  With the
model seen through the E response on both sides (violet, dashed) it is no smaller.  With
both response functions (green) it vanishes, by construction in this ideal case.*

We measure wiggles in the second derivative of ρw, written ρw'', taken over ± 1 nm.

- The **line excess** is the rms of ρw'' within ± 5 nm of the G band, Hβ, Mg b, Na D and
  Hα, above its level away from all lines: √(rms²(near) − rms²(away)).
- A **reduction** of 50 % means that half of that excess is gone, relative to linear
  interpolation.
- The calcium lines Ca H and K, at 393 and 397 nm, are the strongest.  They lie at the
  edge of the spectrum, so we score them separately.

## 2. Data

- **Field data.**  224 sequences from five sites and seven instruments, delivered by the
  HYPERNETS team from the raw (L1A) to the reflectance (L2A) level.  The L2A reflectance
  is identical to the public Release 2.  The L1A spectra hold each scan of E and L on its
  own pixels, which the public files do not.
- **Laboratory data.**  The team's lamp-line calibrations of the seven instruments.
- **Model.**  The TSIS-1 hybrid solar reference spectrum (Coddington et al. 2021, 2023)
  with absorption by O₂ and water vapour (HITRAN) and ozone.

**Table 1.  The sequences.**  "Clear" counts clear skies, from the ratio of sky radiance
to irradiance at 750 nm.

| site | water | instrument | sequences | clear | calibrate / test |
|---|---|---|---:|---:|---:|
| BEFR, Berre lagoon | dark | 122302 | 30 | 24 | 15 / 15 |
| THFR, Thau lagoon | dark | 122302 | 30 | 25 | 15 / 15 |
| VEIT, Acqua Alta | clear | 122304 | 60 | 39 | 30 / 30 |
| VEIT, Acqua Alta | clear | 122305 | 30 | 21 | 15 / 15 |
| GAIT, Lake Garda | clear | 120242 | 9 | 5 | 5 / 4 |
| GAIT, Lake Garda | clear | 121222 | 20 | 16 | 10 / 10 |
| MAFR, Gironde | turbid | 121231 | 33 | 24 | 17 / 16 |
| MAFR, Gironde | turbid | 122303 | 12 | 11 | 6 / 6 |
| **all** | | | **224** | **165** | **113 / 111** |

We split the sequences before analysing the L1A data.  For each instrument, site and
calibration period they alternate in time, one to the **calibration half**, the next to the
**test half**.  (We had examined the public Release 2 reflectance of all of them earlier,
for the diagnosis.)  For the test, the
SRFs and wavelength corrections came from the clear sequences of the calibration half
only.  The table we deliver (Table 2) uses the clear sequences of both halves.

## 3. Diagnosis

**We measured the response functions from sunlight itself.**  In 10 nm windows between
390 and 870 nm we smooth the model spectrum until its lines match the measured ones, which
gives the width (FWHM) and the wavelength offset of each channel.  A smooth curve through
the windows gives FWHM(λ).

![Figure 2](figs/note_2026-12-16/fig2_widths.png)

*Figure 2.  The measured width of the response functions.  (a, b) Two instruments at the
same site.  Dots: solar lines, median over the clear sequences, one dot per 10 nm window.
Curves: smooth fits to the dots.  Open diamonds: lamp lines in the laboratory.  On 122304,
E (blue) is sharper than L (orange); on 122305 they are alike.  The dots scatter more than
the difference in (a), but E and L scatter together.  (c) The difference, L minus E, in the
field and in the laboratory; bars are 95 % intervals.  Two instruments were recalibrated
and appear twice, with the year of the calibration.  All widths are those of the
equivalent Gaussian.*

**Table 2.  Response functions and the method for each instrument.**  FWHM at 550 nm for
the equivalent Gaussian.  The difference is the median over 400-680 nm, with its standard
error.  "E shape" is the exponent of a super-Gaussian: 2 is a Gaussian, larger is flatter.

| instrument | calibrated | clear sequences | E (nm) | L (nm) | L − E, field (nm) | L − E, laboratory (nm) | E shape | method |
|---|---|---:|---:|---:|---:|---:|---|---|
| 120242 | 2024-11 | 5 | 2.14 | 2.60 | 0.47 ± 0.05 | 0.44 | 2.53 | corrected |
| 122302 | 2023-01 | 49 | 2.18 | 2.57 | 0.40 ± 0.02 | 0.47 | 2.93 | corrected |
| 122304 | 2023-01 | 17 | 2.26 | 2.80 | 0.52 ± 0.03 | 0.39 | 2.46 | corrected |
| 122304 | 2024-11 | 22 | 2.29 | 2.67 | 0.39 ± 0.03 | 0.39 | 2.46 | corrected |
| 121222 | 2021-10 | 8 | 2.71 | 2.62 | −0.08 ± 0.04 | −0.04 | Gaussian | linear |
| 121222 | 2025-03 | 8 | 2.62 | 2.64 | 0.02 ± 0.05 | −0.04 | Gaussian | linear |
| 121231 | 2021-10 | 24 | 2.81 | 2.76 | −0.05 ± 0.02 | 0.02 | Gaussian | linear |
| 122303 | 2023-01 | 11 | 2.62 | 2.68 | 0.05 ± 0.04 | −0.02 | Gaussian | linear |
| 122305 | 2023-01 | 21 | 2.60 | 2.66 | 0.06 ± 0.02 | −0.06 | Gaussian | linear |

- **There are two groups, with nothing in between.**  Field and laboratory agree on which instrument
  belongs where.  We apply the correction where E is narrower by more than 0.15 nm.
- **The sharper E channels are flat-topped.**  A Gaussian does not fit them, in the
  laboratory or in sunlight.  The exponent comes from the laboratory for 120242 and
  122302.  For 122304 the field prefers a slightly rounder shape, and we use the field
  value.
- **The widths are stable.**  They vary by less than 0.2 nm (standard deviation) between
  the sequences of an instrument, for sun zenith angles of 21 to 74° and any sky.  122302 has
  the same E width at both of its sites.  One set of numbers per instrument and
  calibration period is enough.

**Which cause makes the wiggles?**  From the measured SRFs and pixel grids we computed the
wiggle each cause should make in every sequence of the calibration half, and compared it
with the measured one.

![Figure 3](figs/note_2026-12-16/fig3_causes.png)

*Figure 3.  The size of the wiggle each cause predicts, as a share of the wiggle measured,
at six lines (calibration half; bars: median over the sequences; whiskers: middle half).
Where E is sharper (a), the difference in response functions (green) accounts for most of
it, and the pixel grids (violet) for little.  Where the channels are alike (b), neither
matters.  The two shares do not add up to the total: they partly cancel, and noise adds to
the measured wiggle.*

The size is right, but the prediction does not match every detail: subtracting it from the
measured ρw'' leaves 51 % of the rms at Ca H/K and 55 % at the G band.  So from the start
we did not expect the wiggles to vanish.

## 4. The correction

Let an L pixel at λ_L lie between E pixels 1 and 2, with linear weights (1 − w) and w.
Let M_E and M_L be the model irradiance seen through the E and the L response function.
The corrected irradiance is

```math
E_d(\lambda_L) = M_L(\lambda_L)\left[(1-w)\,\frac{E_1}{M_E(\lambda_1)} + w\,\frac{E_2}{M_E(\lambda_2)}\right].
```

The bracket is the ratio of measurement to model.  It is smooth, so linear interpolation is
safe.  The factor in front puts the lines back, at the resolution of the L channel.  The
absolute level of the model cancels.

**Table 3.  The three methods compared here.**

| method | term in front | corrects the pixel offset | corrects the difference in response | needs |
|---|---|---|---|---|
| linear (today) | none, M = 1 | no | no | nothing |
| Ruddick et al. (2023), eq. 14 | M_E(λ_L) | yes | no | E response, model |
| this note | M_L(λ_L) | yes | yes | E and L responses, model |

If the two responses are equal, our form is the one of Ruddick et al. (2023).  If the model
is flat, both are linear interpolation.

**Details that matter:**
- *Wavelength scale.*  The model lines must fall where the instrument sees them, to about
  0.05 nm.  Each channel gets a shift and a stretch per calibration period, fitted to the
  solar lines.  They are used inside the correction only.  A pattern common to all
  instruments is removed first (Appendix A).
- *Bands left on linear interpolation:* 681-700 and 755-775 nm (O₂), and 700-745, 785-845
  and above 888 nm (water vapour).  The two methods blend over 3 nm at each edge, which adds
  no visible step.
- *Model.*  Clear sky, with the sun zenith angle to the nearest 5°, 15 mm of water vapour
  and 300 DU of ozone.  The result hardly depends on these (§7).

## 5. What to expect: simulations

Before using the correction on real data, we tried it on 25 simulated scenes with known
ρw, covering different skies and waters, fluorescence included.  They were "observed" with the pixel
grids, response functions and noise of real instruments.

- **With perfect knowledge** of widths and wavelengths the correction removes all of the
  error near the lines, and eq. 14 of 2023 removes none of it on an
  instrument with a sharper E.
- **It tolerates moderate errors.**  It keeps about 80 % of its gain if the wavelength
  scale is wrong by 0.05 nm, 72 to 74 % if the width of E is wrong by 0.1 nm, and 81 to
  83 % for L.
- **The shape counts too.**  If E is flat-topped and one assumes a Gaussian, 49 to 63 % of
  the gain remains.
- **It can do harm where it is not needed.**  Where E and L are alike, errors of 0.1 nm in
  the widths make things worse than linear interpolation.  Hence the threshold of
  0.15 nm.

![Figure 4](figs/note_2026-12-16/fig4_expected.png)

*Figure 4.  The gain to expect, against the difference in width, from simulated scenes with
realistic noise and errors of 0.05 nm in wavelength and width (green; band: middle half of
the scenes).  The red dashed line, three quarters of it, is the minimum we required of the
real data.  Interpolation with the E response on both sides (violet) makes the line excess
slightly larger.  Ticks mark our three instruments, at the widths of the calibration half.*

The gain stays below 100 % because noise and small errors leave some excess even when the
response functions are right.

## 6. Test on real data

### 6.1 The criterion

We fixed these rules before computing any corrected spectrum of the test half:
1. *Gain:* on 122302 and 122304, the median reduction must reach three quarters of the
   value simulated for that instrument, and at least 80 % of the sequences must improve.
2. *No harm:* on the instruments with equal channels, the line excess may grow by at most
   5 %.
3. *No over-smoothing:* the level of ρw'' away from the lines must stay above a limit taken
   from the same simulations.

120242 and 122303 have too few test sequences (4 and 6) to pass or fail.

### 6.2 The result

![Figure 5](figs/note_2026-12-16/fig5_result.png)

*Figure 5.  The result on real data.  (a) Reduction of the line excess in the test half:
median and 95 % interval, with the predicted value (grey) and the minimum fixed before the
test (red dashes).  Both response functions (green) remove half to two thirds; the E
response on both sides (violet) removes nothing.  122304 falls short of its minimum.  (b)
Line excess relative to ρw, for two sites with two instruments each (all sequences; one dot
each; bar: median).  After the correction, 122304 comes close to its neighbour 122305, which
never had a mismatch; 120242 comes closer to 121222.*

**Table 4.  Score of all seven instruments, test half.**  "Reduction" is for the method of
this note, applied to all seven for comparison; a negative value means more excess.  "As
delivered" follows the recommendation, with the code run as the processor would run it.

| instrument | sequences | reduction (95 % interval) | as delivered | eq. 14 of 2023 | Ca H/K, reduction | level away from lines (minimum) | verdict |
|---|---:|---:|---:|---:|---:|---:|---|
| 122302 | 30 | 64 % (60 to 72) | 65 % | −5 % | 67 % | 0.85 (0.83) | pass |
| 122304 | 30 | 51 % (46 to 55) | 52 % | −4 % | 61 % | 0.87 (0.76) | **gain below minimum** |
| 120242 | 4 | 56 % (44 to 100) | 56 % | −3 % | 71 % | 0.85 (0.83) | too few |
| 121222 | 10 | −2 % (−5 to 5) | 0, linear | −5 % | −3 % | 1.01 | leave as is |
| 121231 | 16 | −1 % (−14 to 6) | 0, linear | −5 % | −6 % | 0.99 | leave as is |
| 122303 | 6 | −4 % (−7 to −2) | 0, linear | −3 % | −5 % | 1.01 | leave as is |
| 122305 | 15 | 0 % (−1 to 1) | 0, linear | −2 % | 2 % | 1.00 | leave as is |

- **122302 does what the simulation said.**
- **122304 misses the minimum by 3 points,** 51 % against 54 %, and the prediction by
  21 points.  It falls short in both calibration periods.
- **The four others gain nothing,** as expected.
- **A second miss, and what we did about it.**  On those four we had planned to correct
  only the wavelength scale before the linear interpolation.  On 121231 this raised the
  median line excess by 19 %, against the 5 % allowed.  In this turbid water the lines hardly
  stand out, so the number is unstable: the rms near the lines changes by 0.5 %.  But the
  step helps on none of the four.  We dropped it, and they stay exactly as they are today.

**The response functions are not over-fitted.**  With the final table, which includes the
test sequences, the scores are 65, 50 and 58 % on the same sequences.  Sequences that share
a day with a calibration one do not drive the result either: without them the reduction is
61 % on 122302 and 51 % on 122304.  One further sequence of 122304, from June 2026 and in no table, gives 50 %.

### 6.3 Before and after

*Figure 6 is supplied separately, because it shows spectra that have not been released.  It
plots ρw and ρw'' with linear interpolation (grey) and as corrected (green), for one test
sequence each in clear water (122304 at VEIT), dark water (122302 at THFR) and turbid water
(121231 at MAFR).  The third instrument keeps linear interpolation, so only one curve
appears.  Each sequence is the clear-sky one closest to the median line excess of its
instrument and site, not a chosen success.*

### 6.4 Real features are unchanged

The correction knows nothing about the water; it could still distort a real feature by
accident.  It does not (Figure 7).

![Figure 7](figs/note_2026-12-16/fig7_features.png)

*Figure 7.  Checks on features that must survive, test half.  (a) Change in the height of the
chlorophyll fluorescence peak at 683 nm.  Dots are sequences; the grey band is the standard
error of that height, from the scatter between the scans of a sequence.  The
peak was checked at VEIT, GAIT and MAFR, so 122302 is not plotted.  (b) Roughness of ρw (rms of ρw'') away from the
lines, relative to linear interpolation.  Weak lines lie everywhere, so it should fall
somewhat; below the red dashes, set by the simulations, the median would mean
over-smoothing.*

- The median change of the peak is at most 0.27 %, on any instrument and in either half
  of the data.
- The steps of pure-water absorption between 600 and 830 nm change by at most 0.22 %.
- The median roughness stays above its limit on all instruments of the test half.  For 122302, 9 of
  30 single sequences fall below it.
- The wiggles no longer follow the solar lines: the correlation of ρw'' with the model's
  line structure goes from −0.42 to −0.09 on 122302 and from −0.35 to 0.01 on 122304.

### 6.5 Why 122304 falls short

*We looked into this after seeing the result.  It may explain the miss; it does not change
the verdict.*

- **The site seems to set a floor.**  122305 stands at the same site, has equal channels,
  and still shows a line excess (Figure 5b).  If 122304 cannot do better than its neighbour,
  its largest possible reduction is 59 % (53 to 65), not the 72 % simulated.
- **What is left looks shared.**  The fine structure near the lines correlates at 0.36
  between the two instruments before the correction and at 0.70 after it.  Over all
  sequences 122304 ends 1.27 times above its neighbour.
- **What makes the floor, we do not know.**  It could be the sky, the water, or something
  common to both calibrations.
- **The shape of E may play a part.**  If its true shape were Gaussian, the simulation would
  give 59 to 61 %.  The solar lines in E speak against that.

## 7. Uncertainty

We moved every input of the correction by its own standard error and recorded the change in
Ed, for the 93 clear sequences of the three corrected instruments.

![Figure 8](figs/note_2026-12-16/fig8_uncertainty.png)

*Figure 8.  Uncertainty of the corrected irradiance of 122302 by source, median over 49 clear
sequences in 5 nm steps (logarithmic scale).  The other two instruments look similar.  The
noise of the E scans (orange) dominates between the lines.  At the lines, the response
functions (green) and the wavelength scale (blue) matter as much or more.  The grey area is
the size of the correction itself: at the solar lines it stands well above the total
(black).  Dark bars mark the bands left on linear interpolation; the red dots show what the
method would have changed there.*

**Table 5.  The budget, in percent of Ed** (rms over the band; median over the 93
sequences).

| source | five solar lines | Ca H/K | away from lines, 400-680 nm |
|---|---:|---:|---:|
| noise of the E scans | 0.18 | 0.35 | 0.18 |
| width of the E response | 0.10 | 0.67 | 0.04 |
| width of the L response | 0.10 | 0.52 | 0.03 |
| wavelength scale, E and L | 0.11 | 0.48 | 0.04 |
| how the windows are weighted in the width fit | 0.03 | 0.33 | 0.02 |
| exponent of the flat-topped E | 0.02 | 0.04 | 0.01 |
| model: sun angle, water vapour, ozone | 0.02 | 0.00 | 0.01 |
| model: solar fine structure it lacks | 0.13 | 0.33 | 0.08 |
| **total** | **0.30** | **1.17** | **0.21** |
| *size of the correction* | *0.86* | *3.63* | *0.31* |

- Since ρw is inversely proportional to Ed, its relative uncertainty from these sources is
  the same.
- The terms for the response functions and for the solar fine structure are common to all
  sequences of an instrument, so averaging does not reduce them.  For the
  wavelength scale we took the spread between sequences.
- **In the O₂ bands** the model absorbs too much, so we do not use it there.  The
  correction we leave out is 2.3 % of Ed (rms over the two bands) and 0.37 % in the water
  bands.  Read these as the size of the errors that may remain there.
- **Not in the budget:** the absolute calibration of either channel, stray light, the sky
  reflection, and the structure that remains after the correction (§6.5).

## 8. Using it

The correction is a Python class, `InterpolationWavSRF`, with the interface of the
processor's `InterpolationWavLinear`.  It reads the instrument and date, and looks up the
response functions, the wavelength scale and the method in one table:

```python
from hypernet.snippets.interpolate_wav_srf import InterpolationWavSRF

interp = InterpolationWavSRF()
interp.setup(sza, "w", wavelength_irr, "HYPSTAR_122304", "20250825T1015")
ed_on_l = interp.meas_function(wavelength_rad, wavelength_irr, irradiance)
```

- **What changes:** the irradiance of 120242, 122302 and 122304, outside the O₂ and water
  bands, and all that is computed from it.
- **What does not:** the other four instruments.  Their output equals that of
  `InterpolationWavLinear` bit for bit.  Without an instrument and a date, the class also
  falls back to linear interpolation, with a warning.
- **An instrument missing from the table** raises an error rather than a guess.  The same
  holds for a date before its first calibration.  A new instrument needs a few clear sequences to be added;
  ours rest on 5 to 49.
- **The model irradiance** is computed once per 5° of sun zenith angle and then stored.  It
  needs the TSIS-1 spectrum and HITRAN data on disk.
- **Uncertainties** of the response functions and wavelength scales can be passed on to
  `punpy` as extra inputs.
- **Options that are off:** fitting the water vapour from Ed, and using the method in the
  O₂ or water bands.  Neither has shown a consistent gain (Appendix B).

## 9. Limits and open questions

- **122304 missed the minimum,** with 51 % against 54 %.  Structure common to both
  instruments at VEIT may limit the gain there to about 59 %.  Its cause is unknown.
- **After the correction some lines still stand out,** the G band and Mg b most.
- **120242 rests on little:** 5 sequences for its response functions and 4 for the test.
- **The near infrared is uncertain.**  We could use no solar lines between 680 and 850 nm or
  beyond 870 nm, so the widths there are interpolated or extrapolated.
- **Nothing independent confirms the corrected ρw.**  The PANTHYR system at VEIT resolves
  about 10 nm, too coarse to see the wiggles.
- **Why are three instruments sharper in E?**  We do not know.  The difference is there in
  both the laboratory and the field.
- **The four other instruments have wiggles of their own,** which this correction does not
  address.

---

## Appendix A. A wavelength pattern common to all instruments

When each 10 nm window is fitted on its own, its apparent wavelength is off by an amount
that is the same on all seven instruments and in both channels: 0.12 nm rms, up to 0.22 nm
(Figure A1).  We remove this pattern before fitting the wavelength scale.

![Figure A1](figs/note_2026-12-16/figA1_pattern.png)

*Figure A1.  The common pattern of apparent wavelength offsets (bars), its spread between
instruments and channels (whiskers), and the pattern when O₂, ozone and water-vapour
absorption are part of the reference spectrum (diamonds).  Windows without a usable solar
line are missing.*

- It is fixed in wavelength, not in pixel number, so the detector does not cause it.
- Water-vapour lines explain a third of its variance in E and about half in L.
- The rest is a structure of about 0.35 % in the ratio of measurement to model.  That is the
  size of the stated uncertainty of the solar spectrum, which is our leading candidate but
  not proven.

## Appendix B. Checks that decided nothing

- **Water vapour.**  It can be fitted from Ed itself and then makes the model match Ed much
  better.  In ρw the fit brings nothing: it improves the bands at 720 and 820 nm in 41 and
  36 % of the test sequences.  It stays off.
- **Oxygen bands.**  The mismatch between measured and model E in the O₂ bands changes with
  the length of the light path in a way that an error in the response functions cannot
  explain, so the model is at fault.  Used there anyway, the method lowers the roughness of
  ρw to 0.71 in O₂-A and 0.70 in O₂-B on 122302 (linear = 1), but leaves it at 0.99 in both on
  122304.  We keep linear interpolation.
- **Ring effect.**  Inelastic scattering in the sky fills in solar lines, and reflected sky
  light could carry this into ρw.  The wiggles at Ca H/K, the G band and Mg b do grow with
  the share of reflected sky, but at least ten times too strongly for this effect.  Linear
  interpolation shows the same trend.  We model nothing.
- **PANTHYR at VEIT.**  Smoothed to 10 nm, corrected 122304 spectra come closer to one of the two
  sensor pairs of PANTHYR (ratio of the differences 0.90, 15 matches) and move away from the other (1.15,
  5 matches).  This decides nothing.

## Appendix C. Reproducing this note

All code and tables are in the `hypernet` repository; the field data are not.

| what | where |
|---|---|
| correction, model irradiance | `hypernet/edinterp.py`, `hypernet/emod.py` |
| class for the processor | `hypernet/snippets/interpolate_wav_srf.py` |
| response functions and scales (Table 2) | `hypernet/data/srf_table.csv`; sequences used: `srf_table_sequences.csv` |
| common pattern (Figure A1) | `hypernet/data/wavescale_window_pattern.csv` |
| split of the sequences (Table 1) | `hypernet/wiggles/l1a_split.csv` |
| corrected spectra of all sequences | `python -m hypernet.wiggles.phase3_recompute` |
| scores (Table 4) | `hypernet/wiggles/phase3_vs_prediction.csv`, `phase3_g3_numbers.csv`, `final_metrics.csv` |
| uncertainty (Table 5, Figure 8) | `python -m hypernet.wiggles.note_uncertainty` |
| all figures | `python -m hypernet.wiggles.note_figures` |
| check of the numbers in this note | `python -m hypernet.wiggles.note_check` |

In the code the methods are called `linear`, `ruddick2023` and `srf`.

## References

- Coddington, O. M., et al. (2021), The TSIS-1 Hybrid Solar Reference Spectrum, *Geophys.
  Res. Lett.* 48, e2020GL091709.
- Coddington, O. M., et al. (2023), Version 2 of the TSIS-1 Hybrid Solar Reference Spectrum
  and Extension to the Full Spectrum, *Earth Space Sci.* 10(3), e2022EA002637.
- Gordon, I. E., et al. (2022), The HITRAN2020 molecular spectroscopic database, *J. Quant.
  Spectrosc. Radiat. Transfer* 277, 107949.
- Ruddick, K. G., De Vis, P., Goyens, C., Kuusk, J., Lavigne, H. & Vanhellemont, Q. (2023),
  Second derivative water reflectance spectra for phytoplankton species detection: origin,
  impact and removal of spectral wiggles, *Proc. SPIE Remote Sensing*, Amsterdam.

## Acknowledgements

[To be agreed.]  The field data and the laboratory calibrations were provided by the
HYPERNETS team.
