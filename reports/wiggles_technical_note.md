# Spectral wiggles in WATERHYPERNET water reflectance: cause, correction and test on 224 HYPSTAR sequences

**[Authors and affiliations to be agreed]**

*Technical note, second draft of 19 December 2026, for the HYPERNETS team.  The first
draft, of 16 December, which Kevin Ruddick reviewed, is kept unchanged as
[`wiggles_technical_note_2026-12-16.md`](wiggles_technical_note_2026-12-16.md).*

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

**The cause, on three of the seven instruments, is a difference in the width of the
spectral response function (SRF).**
- On HYPSTARs **120242, 122302 and 122304** the irradiance channel is sharper than the
  radiance channel: its SRF is 0.39 to 0.52 nm narrower, out of 2.6
  to 2.8 nm.  Laboratory lamp spectra show the same on each of them (Figure 2), and
  show that the sharper SRFs are flat-topped (Figure 9).
- This difference predicts 64 to 85 % of the wiggle measured at each solar line.  The
  difference between the central wavelengths of the two channels, the cause proposed
  first, predicts 2 to 13 % (Figure 3).
- On the other four, **121222, 121231, 122303 and 122305**, the two channels agree to
  within 0.09 nm.  Their wiggles are weaker, and neither cause explains them.
- **The wiggles we correct come from the sun,** not the atmosphere; the O₂ and water
  bands are the atmosphere's (§3.1).

**The correction completes a published formula.**  Ruddick et al. (2023) move the
irradiance to the radiance pixels with the help of a model irradiance seen through the
SRF (their eq. 14 and 15).  Eq. 15 gives the model only at the irradiance pixels.  We let
the model *at the radiance pixel* be seen through the *radiance* channel's SRF, as
Kevin Ruddick confirms was meant (§4).  The corrected irradiance then has the resolution of
the radiance it is divided into.

**We tested it on 224 sequences from five sites.**  Half of them set the SRFs;
the other half tested the correction.  What we score is the *line excess*:
how much the second derivative of ρw stands out near five solar lines, above its level
elsewhere.

| instrument | sequences tested | line excess (1 nm, ± 5 nm) removed | predicted | minimum set beforehand | improved |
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
- **The irradiance SRF on both sides does not help on these instruments.**  Read that way,
  eq. 14 of Ruddick et al. (2023) makes the line excess grow by 3 to 5 %, as our
  simulations predicted.  It corrects the difference in central wavelengths, which is not
  the main cause here.
- **The result does not hang on how the line excess is measured.**  At eight other
  lengths of step and window the ranking of the methods holds; the verdict on 122304
  changes with the step (Appendix D).
- **Real features stay as they are.**  The red peak, the height of ρw at 677-683 nm above
  its baseline, changes by less than 0.3 % in the median, far below its scatter between
  scans (Figure 7).
- **Raman scattering in the water does not make the wiggles that remain.**  It accounts for
  at most 4 % of the line excess left after the correction (§6.5).
- **The correction is larger than its uncertainty.**  Near the five lines it changes the
  irradiance by 0.86 % (rms), with an uncertainty of 0.30 %, scan noise included
  (Figure 8).  The absolute calibration of the instrument is not part of that figure.

**What we suggest.**

| instruments | interpolation of the irradiance |
|---|---|
| 120242, 122302, 122304 | the corrected method, with the SRFs of both channels |
| 121222, 121231, 122303, 122305 | linear, exactly as today |

In the oxygen and water-vapour bands all instruments keep linear interpolation, because
our model irradiance is not good enough there.  The code is one Python class that can
take the place of the processor's present one (§8).

**What remains open.**  A third to a half of the line excess is still there after the
correction, and we do not know all of its causes.  The one independent instrument among our
sites, PANTHYR at VEIT, is too coarse to confirm the corrected spectra.  For 120242 the evidence is
thin, with four test sequences.  We do not know why three instruments have a sharper
irradiance channel (§9.2).  And the wavelengths of all seven instruments, measured against the
sun, share a pattern of about 0.1 nm; a second solar spectrum shows that about half of it
comes from the solar reference, and the rest is unexplained (Appendix A).

---

## 1. The problem

A HYPSTAR measures the downwelling irradiance Ed with its E channel, and the upwelling
and sky radiances Lu and Ld with its L channel.  The processor subtracts the reflected
sky from Lu to get the water-leaving radiance Lw, and forms

```math
\rho_w = \pi L_w / E_d .
```

Each pixel of each channel sees sunlight through its own spectral response function (SRF).
The SRF is the complete description; for our purpose it is set by a central wavelength,
a width (FWHM) and a shape.  The two channels have different central wavelengths, so Ed is
first moved to the L pixels, today by linear interpolation.  Sunlight is full of
absorption lines much narrower than the instrument's resolution.  They cancel in the ratio
only if both channels see them alike.  There are two ways they may not:

- **The central wavelengths differ.**  Linear interpolation between two E pixels rounds
  off structure that the L pixel between them records.
- **The SRF widths differ.**  Each channel smooths sunlight with its own SRF.  If one is
  narrower, it sees deeper lines.

The first is what satellite spectroscopy calls undersampling (Chance et al. 2005).  GOME,
SCIAMACHY and OMI measure the Earth's radiance and the sun's irradiance with the same
spectrometer and the same SRF, on wavelength scales shifted by a small fraction of a pixel,
mostly by the Doppler effect.  Moving one spectrum to the other's wavelengths leaves solar
lines in their ratio.  The correction there convolves a high-resolution solar spectrum with
the SRF and samples it at the radiance wavelengths twice: directly, and by interpolating
its samples at the irradiance wavelengths.  The difference is the error to remove.  It is
the idea of eq. 14 of Ruddick et al. (2023).  Chance et al. find that 2.8 pixels per FWHM nearly remove the
problem for a Gaussian SRF, but not for the asymmetric SRF of OMI at 3.0.  A HYPSTAR has 4
to 6 pixels per FWHM, which agrees with what we find: the different central wavelengths
matter little (§3).  Our case differs in one point.  The radiance and the irradiance come
from two channels of one instrument, each with its own SRF.  The second cause, different
widths, has no counterpart in a single spectrometer, and a correction built on one SRF
cannot remove it.

![Figure 1](figs/note/fig1_problem.png)

*Figure 1.  How a wiggle arises, for the solar G band at 431 nm.  Everything here is
computed from the model irradiance, the solar spectrum with the absorption of the
atmosphere (§3.1); no measured data are shown.  (a) The same sunlight
as seen by the E channel (blue) and the L channel (orange) of HYPSTAR 122304.  E is
sharper and records a deeper line.  (b) The error this causes in the reflectance of a
perfectly grey (spectrally flat) target.  With linear interpolation (grey) it reaches 3.1 %.
With the model seen through the E SRF on both sides (violet, dashed) it is no smaller.  With
the E and L SRFs (green) it vanishes, by construction in this ideal case.  (c) The SRFs of
the E and L pixels nearest the line: their central wavelengths differ by 0.05 nm, their
widths by 0.32 nm.*

We measure wiggles in the second derivative of ρw, written ρw''.

- The **line excess** says how much ρw'' stands out near five solar lines (the G band, Hβ,
  Mg b, Na D and Hα) above its level away from all lines.  §6.1 defines it in full, with
  its two lengths: line excess (1 nm, ± 5 nm).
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

**We measured the SRFs from sunlight itself.**  In 10 nm windows between
390 and 870 nm we smooth the model spectrum until its lines match the measured ones, which
gives the width (FWHM) and the wavelength offset of each channel.  A smooth curve through
the windows gives FWHM(λ).

![Figure 2](figs/note/fig2_widths.png)

*Figure 2.  The measured SRF widths.  (a, b) Two instruments at the
same site.  Dots: solar lines, median over the clear sequences, one dot per 10 nm window.
Curves: smooth fits to the dots.  Open diamonds: lamp lines in the laboratory.  On 122304,
E (blue) is sharper than L (orange); on 122305 they are alike.  The dots scatter more than
the difference in (a), but E and L scatter together.  (c) The difference, L minus E, in the
field and in the laboratory; bars are 95 % intervals.  Two instruments were recalibrated
and appear twice, with the year of the calibration.  All widths are those of the
equivalent Gaussian.*

**What the SRFs look like.**  The laboratory calibration recorded whole lamp
lines, pixel by pixel, not only their centres and widths (Figure 9).  The E channel of
122304 is flat-topped: a super-Gaussian with exponent 2.6 to 2.8 fits it, against 2.0 to
2.5 for its L channel and for both channels of 122305 (2 is a Gaussian).  The bright
mercury lines constrain the shape down to 0.2 to 0.3 % of the peak, the argon line only to
6 to 9 %.  Beyond about 4 nm from the centre the profiles differ from the baseline fitted
closer in by up to 2.5 % of the peak, in either direction.  So the wings below that level
are not measured: these profiles cannot tell a far wing of the SRF from light of the lamp.

![Figure 9](figs/note/fig9_lab_srf.png)

*Figure 9.  Laboratory lamp lines of 122304 and 122305 (their 2023 calibration), each
normalised to its peak and plotted against the distance from its fitted centre, on a linear
(top) and a logarithmic scale (bottom).  Dots: the pixels.  Solid: the fitted
super-Gaussian, whose exponent p is in the legend.  Dashed: a Gaussian of the same FWHM.
Dotted: the noise level of each line.  Points at or below zero are missing from the
logarithmic panels.*

**Table 2.  SRF widths and the method for each instrument.**  FWHM at 550 nm for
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
  The HYPSTAR team (e.g. Joel) should consider whether the two groups differ in construction.
  
- **The sharper E channels are flat-topped.**  A Gaussian does not fit them, in the
  laboratory or in sunlight.  The exponent comes from the laboratory for 120242 and
  122302.  For 122304 the field prefers a slightly rounder shape, and we use the field
  value.
- **The widths are stable.**  They vary by less than 0.2 nm (standard deviation) between
  the sequences of an instrument, for sun zenith angles of 21 to 74° and any sky.  122302 has
  the same E width at both of its sites.  One set of numbers per instrument and
  calibration period is enough.

**Which cause makes the wiggles?**  From the measured SRFs of both channels we computed the
wiggle each cause should make in every sequence of the calibration half, and compared it
with the measured one.

![Figure 3](figs/note/fig3_causes.png)

*Figure 3.  The size of the wiggle each cause predicts, as a share of the wiggle measured,
at six lines (calibration half; bars: median over the sequences; whiskers: middle half).
Where E is sharper (a), the difference in SRF widths (green) accounts for most of it, and
the difference in central wavelengths (violet) for little.  Where the channels are alike (b), neither
matters.  The two shares do not add up to the total: they partly cancel, and noise adds to
the measured wiggle.*

The size is right, but the prediction does not match every detail: subtracting it from the
measured ρw'' leaves 51 % of the rms at Ca H/K and 55 % at the G band.  So from the start
we did not expect the wiggles to vanish.

### 3.1 Sun or atmosphere?

**Does the model irradiance neglect the Earth's atmosphere?**  No, but it keeps only the part
with fine spectral structure.  It is the TSIS-1 solar spectrum times the transmittance of
O₂ and water vapour, line by line from HITRAN, and of ozone.  85 % of it follows the direct
path, with the air mass of the sun zenith angle (Kasten & Young 1989), and 15 % the diffuse
path, with a fixed air mass of 1.66.  Molecular and aerosol scattering are left out on
purpose.  They change Ed only over tens of nanometres, and such changes cancel in the ratio
of measurement to model, which is the part we interpolate linearly (§4).

**Does scattering lengthen the path and enhance absorption?**  Yes, and that is the one way
it reaches the wiggles.  We varied the diffuse air mass from 1.0 to 3.0, and the sun zenith
angle from 20 to 75°, the range of our sequences, against 1.66 and 45°.  On 122304, where
the correction is used, the predicted wiggle at the five scored lines changes by at most
0.5 % with the diffuse air mass, by at most 1.3 % for zenith angles of 20 to 60°, and by
4.9 % at 75°.  The correction takes the zenith angle to the nearest 5°.  In the O₂ and water
bands the predicted wiggle changes by up to 6 % with the diffuse air mass, by 8 to 19 %
for zenith angles of 20 to 60°, and by half or more at 75°.  This sensitivity to the light path is
one reason those bands stay on linear interpolation (Appendix B).

**Wiggles from NO₂?**  NO₂ is not in the model.  As a test we added it, with the cross
section of Vandaele et al. (1998).  We used two columns.  The clean one, 3 × 10¹⁵ cm⁻², is
about a stratospheric column alone (Dirksen et al. 2011).  The polluted one, 3 × 10¹⁶ cm⁻²,
is the annual mean over Tehran, the highest of any city seen by TROPOMI (Huber et al.
2026).  The polluted column changes the shape of Ed by 2.8 % between 400 and 700 nm, in bands
a few nanometres wide.  Yet it changes the predicted wiggle at the five lines by only 2.7 %
on 122304 and 1.8 % on 122305, and the clean column by 0.3 % or less.  Leaving NO₂ out therefore
costs the correction a few per cent of the wiggle at most, far less than the correction
leaves (§6.2), so we did not rerun the data with it.  O₂-O₂ collision-induced absorption is
also absent.  With the cross section of Hermans (2011) it changes the shape of Ed by 1.7 %,
in broad bands at 477, 577 and 630 nm, and the predicted wiggle at the lines by 0.1 %.

**Are the wiggles from the sun or the atmosphere?**  We computed the predicted wiggle three
times: with the full model, with the sun alone (the atmosphere's transmittance smoothed),
and with the atmosphere alone (the solar spectrum smoothed).

**Table 6.  Sun or atmosphere.**  The predicted wiggle in each region (rms of ρw''/ρw, 1 nm
step, for a spectrally flat target, in 10⁻³ nm⁻²), and the share of it that each source makes alone.
"Smoothed" means a Gaussian of 10 nm; 20 nm changes no share by more than 2 points.  The
shares need not add up to 100 %, because the SRFs act on the product of sun and
atmosphere.  Model at 45° zenith angle, 15 mm water vapour, 300 DU ozone.

| region | 122304 (E sharper): wiggle | sun alone | atmosphere alone | 122305 (E ≈ L): wiggle | sun alone | atmosphere alone |
|---|---:|---:|---:|---:|---:|---:|
| the five scored lines | 11.6 | 100 % | 4 % | 0.57 | 100 % | 9 % |
| Ca H/K | 52.1 | 100 % | 0 % | 0.72 | 100 % | 0 % |
| O₂-B, 684-700 nm | 7.0 | 9 % | 103 % | 2.0 | 10 % | 102 % |
| O₂-A, 755-775 nm | 19.0 | 6 % | 101 % | 17.5 | 5 % | 102 % |
| water, 700-745 nm | 2.6 | 26 % | 97 % | 1.1 | 29 % | 99 % |
| water, 785-845 nm | 2.4 | 22 % | 102 % | 3.4 | 14 % | 99 % |
| water, 925-965 nm | 17.6 | 6 % | 99 % | 18.9 | 8 % | 100 % |
| away from the lines | 4.0 | 100 % | 9 % | 1.6 | 100 % | 4 % |
| 400-900 nm, all | 6.4 | 75 % | 67 % | 3.9 | 32 % | 97 % |

- **The wiggles we correct come from the sun.**  At the scored lines and away from them,
  the sun alone makes all of the predicted wiggle, and the atmosphere alone at most a tenth.
- **The atmosphere makes the wiggles in the O₂ and water bands,** on both kinds of
  instrument.  The solar lines inside the bands add a little.  These bands stay on linear
  interpolation.
- **Over 400-900 nm as a whole both matter.**  Where E is sharper, the solar part is larger;
  where E and L are alike, the solar lines nearly cancel and the gas bands dominate.

## 4. The correction

Let an L pixel at λ_L lie between E pixels 1 and 2, with linear weights (1 − w) and w.
Let M_E and M_L be the model irradiance seen through the SRF of the E and the L pixel.
The corrected irradiance is

```math
E_d(\lambda_L) = M_L(\lambda_L)\left[(1-w)\,\frac{E_1}{M_E(\lambda_1)} + w\,\frac{E_2}{M_E(\lambda_2)}\right].
```

The bracket is the ratio of measurement to model.  It is smooth, so linear interpolation is
safe.  The factor in front puts the lines back, at the resolution of the L channel.  The
absolute level of the model cancels.

**In the notation of Ruddick et al. (2023).**  Their eq. 14 and 15 read

```math
E_{\mathrm{MINT}}(\lambda_{cL}^{j}) = (1-w_{\mathrm{LIN}}^{j})\,\frac{E_{\mathrm{mod}}(\lambda_{cL}^{j})}{E_{\mathrm{mod}}(\lambda_{cE}^{i})}\,E_i + w_{\mathrm{LIN}}^{j}\,\frac{E_{\mathrm{mod}}(\lambda_{cL}^{j})}{E_{\mathrm{mod}}(\lambda_{cE}^{i+1})}\,E_{i+1} \qquad (14)
```

```math
E_{\mathrm{mod}}(\lambda_{cE}^{i}) = \frac{\int \omega_E^{i}(\lambda)\,E_{\mathrm{mod}}(\lambda)\,d\lambda}{\int \omega_E^{i}(\lambda)\,d\lambda} \qquad (15)
```

where E_i is the irradiance measured at the E central wavelength λ_cE^i, w_LIN^j the linear
weight of the L central wavelength λ_cL^j (their eq. 12), and ω_E^i the SRF of E pixel i.
Eq. 15 gives the convolved model only at the E central wavelengths, through the E SRF.
It leaves undefined the value at the L pixel, E_mod(λ_cL^j), which eq. 14 needs.  The line
that completes it uses the SRF of the L pixel, ω_L^j:

```math
E_{\mathrm{mod}}(\lambda_{cL}^{j}) = \frac{\int \omega_L^{j}(\lambda)\,E_{\mathrm{mod}}(\lambda)\,d\lambda}{\int \omega_L^{j}(\lambda)\,d\lambda} .
```

With it, eq. 14 is our formula: E_mod(λ_cL^j) is M_L(λ_L), and E_mod(λ_cE^i) is M_E(λ_1).
Kevin Ruddick confirms that this is what was meant.  The first draft of this note read
eq. 15 as applying to both sides, with ω_E also at the L pixel.  That reading is the
method we label "E SRF on both sides"; it corrects the different central wavelengths but
not the different widths.

**Table 3.  The three methods compared here.**

| method | term in front | corrects the different central wavelengths | corrects the different SRF widths | needs |
|---|---|---|---|---|
| linear (today) | none, M = 1 | no | no | nothing |
| E SRF on both sides: eq. 14 of Ruddick et al. (2023) with ω_E at the L pixel | M_E(λ_L) | yes | no | E SRF, model |
| this note: eq. 14 with ω_L at the L pixel | M_L(λ_L) | yes | yes | E and L SRFs, model |

If the two SRFs are equal, the two readings are the same.  If the model is flat, both are
linear interpolation.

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
ρw, covering different skies and waters, fluorescence included.  They were "observed" with the central
wavelengths, SRFs and noise of real instruments.

- **With perfect knowledge** of widths and wavelengths the correction removes all of the
  error near the lines, and the E SRF on both sides removes none of it on an
  instrument with a sharper E.
- **It tolerates moderate errors.**  It keeps about 80 % of its gain if the wavelength
  scale is wrong by 0.05 nm, 72 to 74 % if the width of E is wrong by 0.1 nm, and 81 to
  83 % for L.
- **The shape counts too.**  If E is flat-topped and one assumes a Gaussian, 49 to 63 % of
  the gain remains.
- **It can do harm where it is not needed.**  Where E and L are alike, errors of 0.1 nm in
  the widths make things worse than linear interpolation.  Hence the threshold of
  0.15 nm.

![Figure 4](figs/note/fig4_expected.png)

*Figure 4.  The gain to expect, against the difference in width, from simulated scenes with
realistic noise and errors of 0.05 nm in wavelength and width (green; band: middle half of
the scenes).  The red dashed line, three quarters of it, is the minimum we required of the
real data.  Interpolation with the E SRF on both sides (violet) makes the line excess
slightly larger.  Ticks mark our three instruments, at the widths of the calibration half.*

The gain stays below 100 % because noise and small errors leave some excess even when the
response functions are right.

## 6. Test on real data

### 6.1 The criterion

**The line excess (1 nm, ± 5 nm).**  It has two lengths, both in wavelength, not in pixels:

- **The step, 1 nm.**  ρw'' is the second difference
  [ρw(λ + 1 nm) − 2 ρw(λ) + ρw(λ − 1 nm)] / (1 nm)², with ρw taken as linear between
  pixels.  It does not depend on the pixel spacing, which is 0.49 nm on all seven
  instruments.
- **The window, ± 5 nm.**  "Near" is within 5 nm of the G band, Hβ, Mg b, Na D or Hα.
  "Away" is 400-900 nm and more than 5 nm from all ten lines of the line list, including
  Ca H/K and the gas bands.  The O₂ and water bands, widened by 2 nm, are out of both.

The line excess is then √(rms²(near) − rms²(away)) of ρw''.  For Ca H/K it is the same
with the two calcium lines as "near".  Appendix D repeats the test with steps of 0.5 and
2 nm and windows of ± 3 and ± 8 nm.  The ranking of the three methods and the two groups of
instruments hold in all nine combinations; the verdict on 122304 does not (Appendix D).

We fixed these rules before computing any corrected spectrum of the test half:
1. *Gain:* on 122302 and 122304, the median reduction must reach three quarters of the
   value simulated for that instrument, and at least 80 % of the sequences must improve.
2. *No harm:* on the instruments with equal channels, the line excess may grow by at most
   5 %.
3. *No over-smoothing:* the level of ρw'' away from the lines must stay above a limit taken
   from the same simulations.

120242 and 122303 have too few test sequences (4 and 6) to pass or fail.

### 6.2 The result

![Figure 5](figs/note/fig5_result.png)

*Figure 5.  The result on real data.  (a) Reduction of the line excess in the test half:
median and 95 % interval, with the predicted value (grey) and the minimum fixed before the
test (red dashes).  The E and L SRFs (green) remove half to two thirds; the E SRF on both
sides (violet) removes nothing.  122304 falls short of its minimum.  (b)
Line excess relative to ρw, for two sites with two instruments each (all sequences; one dot
each; bar: median).  After the correction, 122304 comes close to its neighbour 122305, which
never had a mismatch; 120242 comes closer to 121222.*

**Table 4.  Score of all seven instruments, test half.**  "Reduction" is for the method of
this note, applied to all seven for comparison; a negative value means more excess.  "As
delivered" follows the recommendation, with the code run as the processor would run it.

| instrument | sequences | reduction of the line excess (1 nm, ± 5 nm), 95 % interval | as delivered | E SRF on both sides | Ca H/K (1 nm, ± 5 nm), reduction | level away from lines (minimum) | verdict |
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

![Figure 7](figs/note/fig7_features.png)

*Figure 7.  Checks on features that must survive, test half.  (a) Change in the height of the
red peak: the mean ρw at 677-683 nm above a straight line through 660-668 and 703-712 nm.  Dots are sequences; the grey band is the standard
error of that height, from the scatter between the scans of a sequence.  The
peak was checked at VEIT, GAIT and MAFR, so 122302 is not plotted.  (b) Roughness of ρw (rms of ρw'') away from the
lines, relative to linear interpolation.  Weak lines lie everywhere, so it should fall
somewhat; below the red dashes, set by the simulations, the median would mean
over-smoothing.*

- **The red peak.**  We measure the height of ρw at 677-683 nm above a straight baseline
  through 660-668 and 703-712 nm.  The window stops short of the O₂-B band.  We do not call
  it chlorophyll fluorescence: the emission is about 25 nm wide, and the absorption of
  chlorophyll near 675 nm and of pure water beyond 700 nm also shape ρw here, so a local
  maximum can form without any fluorescence.  For this check it does not matter what makes
  the peak, only that it is a broad, real feature of the water.  The median change of its
  height is at most 0.27 %, on any instrument and in either half of the data.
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
- **Raman scattering in the water is too weak to make it.**  Light Raman-scattered in the
  water emerges about 3400 cm⁻¹ below the wavenumber it came in at, through a band some
  10 nm wide.  It therefore fills the solar lines in Lw but not in Ed, and leaves real
  structure at the lines in ρw.  We modelled it for each test sequence, with the
  single-scattering model of Westberry et al. (2013), the sequence's own Ed, and a water
  model from its own reflectance (QAA, Lee et al. 2002).  On 122304 it makes a line excess
  1.5 % of what is left, on 122305 3.1 %, and at most 4.0 % on any instrument.  Such models
  underestimate Raman light by about half (Westberry et al. 2013), which changes nothing.
  Its shape is that of the lines, so the residual of every instrument correlates with it
  (0.09 to 0.29).  It does so even in the turbid Gironde, where Raman light is negligible,
  so the correlation does not point to Raman.
- **The shape of E may play a part.**  If its true shape were Gaussian, the simulation would
  give 59 to 61 %.  The solar lines in E speak against that.

## 7. Uncertainty

We moved every input of the correction by its own standard error and recorded the change in
Ed, for the 93 clear sequences of the three corrected instruments.

![Figure 8](figs/note/fig8_uncertainty.png)

*Figure 8.  Uncertainty of the corrected irradiance of 122302 by source, median over 49 clear
sequences in 5 nm steps (logarithmic scale).  The other two instruments look similar.  The
noise of the E scans (orange) dominates between the lines.  At the lines, the SRF widths and
shapes (green) and the central wavelengths (blue) matter as much or more.  The grey area is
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

### 9.1 Limits of the method

- **122304 missed the minimum,** with 51 % against 54 %.  Structure common to both
  instruments at VEIT may limit the gain there to about 59 % (§6.5).  With a step of 2 nm
  it would pass; we keep the verdict of the lengths fixed beforehand (Appendix D).
- **After the correction some lines still stand out,** the G band and Mg b most.
- **120242 rests on little:** 5 sequences for its SRFs and 4 for the test.
- **The near infrared is uncertain.**  We could use no solar lines between 680 and 850 nm or
  beyond 870 nm, so the widths there are interpolated or extrapolated.
- **The O₂ and water bands stay on linear interpolation,** because the model irradiance is
  not good enough there (§7, Appendix B).
- **Nothing independent confirms the corrected ρw.**  The PANTHYR system at VEIT resolves
  about 10 nm, too coarse to see the wiggles.
- **A new instrument needs its own SRFs** from a few clear sequences, or from the
  laboratory, before the correction can be used on it (§8).

### 9.2 What we do not understand

For each question: what might explain it, what we know so far, the test that would
decide, and who could run it.

**1. Why do three instruments have a sharper E channel?**
- *Hypotheses.*  A difference in the optics or the alignment of the E channel between
  builds; or a change made to some instruments and not to others.
- *So far.*  The two groups are clean, with nothing in between, and field and laboratory
  agree (Table 2).  They do not follow the serial number or the calibration date: 122302
  and 122304 are in one group, 122303 and 122305 in the other, all four calibrated in
  January 2023.  122304 stays in its group after recalibration.  The sharper E channels
  are also flat-topped (Figure 9).
- *Test.*  Compare the build records of the seven instruments, and the laboratory widths
  of the instruments of the network that we have not seen.
- *Who.*  The HYPSTAR team.

**2. Why does 122304 fall short of its prediction?**  It reached 51 %, against 72 %
simulated.
- *Hypotheses.*  A floor set by the site (question 3); an E shape that differs from the one
  we use; an error in the wavelength scale.
- *So far.*  The neighbour 122305 sets a floor of 59 % (53 to 65).  A Gaussian E would give
  59 to 61 %, but the solar lines in E speak against it.  122304 falls short in both
  calibration periods.  We use the field exponent for its E channel, which is rounder than
  the laboratory profiles of Figure 9.
- *Test.*  Rerun the test half with the laboratory exponent of E; the field and the
  laboratory disagree on it, and the simulations show that the shape counts (§5).
- *Who.*  Us.

**3. What makes the floor at VEIT?**
- *Hypotheses.*  The sky, through the reflected sky light; the water, through inelastic
  scattering or fluorescence; something common to the calibrations of both instruments;
  solar fine structure that the model lacks.
- *So far.*  What is left correlates at 0.70 between 122304 and 122305 after the correction.
  At GAIT, where 120242 also has a neighbour with equal channels (121222), the
  correlation is 0.16, so the floor is not found at every site; but 120242 has only 9
  sequences.  Raman scattering makes at most 3.1 % of it (§6.5).  The wiggles grow with the
  share of reflected sky, but at least ten times too strongly for the Ring effect
  (Appendix B).  The solar fine structure the model
  lacks is 0.13 % of Ed at the lines (Table 5); we have not shown that it is shared.
- *Test.*  Whether the floor follows the sky (cloud, share of reflected sky) or the date of
  the calibration; the same analysis at GAIT with more sequences of 120242; a model of the fluorescence of CDOM and chlorophyll, as for Raman.
- *Who.*  Us; the HYPSTAR team for the calibration records.

**4. What makes the wavelength pattern common to all instruments?**
- *Hypotheses.*  The solar reference; the wavelength calibration in the laboratory, the same
  for all; the fit itself.
- *So far.*  About half comes from the solar reference: against the IAG atlas it changes as
  the two references predict.  About 0.08 nm rms is common to both references and is
  unexplained.  The lamp-line residuals explain about 20 % of the variance, and the set of
  lamp lines does not matter (Appendix A).
- *Test.*  Scan one instrument with a tunable monochromatic source, which fixes the
  wavelength of every pixel without a solar spectrum.
- *Who.*  The HYPSTAR team.

**5. What do the wings of the SRF and stray light do?**
- *Hypotheses.*  A far wing or stray light that differs between E and L would fill solar
  lines differently in the two channels, as a different width does.
- *So far.*  The laboratory profiles fix the shape down to 0.2 to 0.3 % of the peak for the
  mercury lines and 6 to 9 % for the argon line.  Beyond about 4 nm they cannot tell a far
  wing from light of the lamp (Figure 9).  Stray light is not in the uncertainty budget
  (§7).
- *Test.*  A stray-light characterisation of E and L with a laser or a tunable source,
  with a high dynamic range; then add the measured wings to the SRFs in our
  simulation and see how the predicted wiggle changes.
- *Who.*  The HYPSTAR team for the measurement, us for the simulation.

**6. Why does the model fail in the O₂ and water bands?**
- *Hypotheses.*  The light path: the predicted wiggle there changes with the diffuse air
  mass and the sun zenith angle (§3.1), and the band light comes from nearer the zenith,
  which may change ρw through its dependence on angle; the SRFs in the near infrared, which
  are interpolated; the line data.
- *So far.*  The mismatch between measured and model Ed changes with the length of the light
  path in a way that an error in the SRFs cannot explain.  Used in the bands anyway, the
  method lowers the roughness of ρw on 122302 but not on 122304.  Fitting the water vapour
  from Ed improves the bands in under half of the test sequences (Appendix B).
- *Test.*  Model the bands with a radiative transfer code that follows the path of the
  diffuse light; measure the SRFs in the near infrared on lamp lines.
- *Who.*  Us; the HYPSTAR team for the laboratory widths.

**7. Where do the wiggles of the other four instruments come from?**
- *Hypotheses.*  A difference in SRF shape rather than width; the floor of question 3;
  structure in the water.
- *So far.*  Neither cause of §3 explains them, and our method changes them by −4 to 0 %
  (Table 4).  122305 shows a line excess beside 122304, with equal channels.
- *Test.*  Fit the shape of E and L of these instruments on the laboratory lamp lines, as in
  Figure 9, and predict the wiggle from the shapes alone.
- *Who.*  Us, with the laboratory data we have.

**8. How smooth is ρw at the scale of a nanometre?**
- *Hypotheses.*  Inelastic processes in the water fill solar lines in Lw and not in Ed:
  Raman scattering, and the fluorescence of CDOM and chlorophyll.
- *So far.*  Raman scattering is far too weak (§6.5).  The fluorescences we have not
  estimated.
- *Test.*  Model them for each sequence, as for Raman.
- *Who.*  Us.

**9. What does the processor do with it?**  Not a question of physics but of use.
- *So far.*  The class gives the same output as `InterpolationWavLinear` where it is not
  applied, and raises an error for an unknown instrument (§8).
- *Test.*  Run it inside the processor on a release, and compare the L2A products.
- *Who.*  The processor team.

---

## Appendix A. A wavelength pattern common to all instruments

**What it is.**  We fit the wavelength of each 10 nm window of a spectrum on its own,
against the solar spectrum, and take away one shift and one stretch per spectrum.  The
windows are then still off by 0.12 nm rms, up to 0.22 nm: under half a pixel
(Figure A1).  This is the same on all seven instruments and in E and L.  Each instrument's
pattern correlates with the median of all at 0.84 to 0.97.  We remove it before fitting
the wavelength scale (§4), so it does not limit the correction.  It matters for the
wavelength calibration of the network.

![Figure A1](figs/note/figA1_pattern.png)

*Figure A1.  The common pattern of apparent wavelength offsets (bars), its spread between
instruments and channels (whiskers), and the pattern when O₂, ozone and water-vapour
absorption are part of the reference spectrum (diamonds).  Windows without a usable solar
line are missing.*

**What could make it.**  Table A1 lists the candidates, what each predicts and what we
found.  The second solar spectrum starts at 405 nm.  Its comparisons therefore use the 24
windows from 420 nm, where the pattern is 0.11 nm rms against HSRS.

*Table A1.  Hypotheses for the common pattern and their tests.*

| hypothesis | it predicts | test | result |
|---|---|---|---|
| solar reference (HSRS) | it changes with the reference, and vanishes with the right one | refit against the IAG solar atlas (Reiners et al. 2016), measured with another instrument | it changes by 0.10 nm rms, as the two spectra predict, but does not shrink: 0.10 nm against 0.11; about half its variance is common to both |
| water vapour and other absorbers | it follows the slant column | absorption by water, O₂ and O₃ in the reference; O₂-O₂; regression on the water column | water vapour lines explain a third of its variance in E and about half in L; O₂-O₂ moves the windows by 0.007 nm |
| lab wavelength calibration | each instrument shows its own lamp-line residual | residuals of the lab polynomial at the lamp lines | about 20 % of its variance (correlation 0.46) |
| lab calibration: the set of lamp lines | the two instruments calibrated with 19 lines (with Kr) differ from the five with 13 | the two against the other five, and every other pair likewise | they differ by 0.07 nm (HSRS) and 0.04 nm (IAG), third and tenth of the 21 pairs: no more than chance |
| processor | it is absent before resampling, and moves with the pixels | refit on native (L1A) spectra; lag between instruments whose pixels differ by up to 3 nm | present on L1A; fixed in wavelength: lag slope 0.04 and 0.01 (1 if fixed in pixel) |
| the fit itself | it changes with the shape of the response function, or with the baseline | pseudo-Voigt, super-Gaussian and asymmetric response functions in simulation; a quadratic baseline | the shapes make at most 0.04 nm; a quadratic baseline removes 13 % of its variance in E and 31 % in L |

The IAG atlas (Reiners et al. 2016) is the solar flux measured with the Fourier transform
spectrograph at Göttingen.  The line shapes of HSRS come from the Kitt Peak solar spectra,
so the two are independent where it matters here.  The test of the lamp-line sets is a
weak one: both sets contain the Xe lines that dominate the lab residual, and the lab
residuals themselves predict almost no difference between them.

**What is left.**
- **The solar reference makes about half of the pattern.**  Seen at our resolution, the two
  solar spectra disagree by 0.11 nm rms in these windows, as much as the pattern itself.
  One of the two largest windows, 410-420 nm (−0.21 nm), sits on the Hδ line, where they
  disagree by 0.67 nm.
- **About 0.08 nm rms is common to both references (0.06 nm in the 19 windows free of
  telluric lines) and is unexplained.**  It is either in all our instruments alike,
  beyond what the lamp lines show, or common to the two solar spectra.
- **A test that would decide** is to scan one instrument in the laboratory with a tunable
  monochromatic source, which fixes the wavelength of every pixel without a solar spectrum.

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
| sun or atmosphere, NO₂, light path (§3.1, Table 6) | `hypernet/wiggles/note2_sun_atmosphere.csv`; `python -m hypernet.wiggles.note2_sun_atmosphere` |
| common pattern against two solar spectra and the lamp-line sets (Table A1) | `hypernet/wiggles/note2_pattern_reference_summary.csv`, `hypernet/wiggles/note2_lamp_lines.csv`; `python -m hypernet.wiggles.note2_pattern_reference`, `python -m hypernet.wiggles.note2_lamp_lines` |
| Raman scattering in the water (§6.5) | `hypernet/wiggles/note2_raman.csv`; `python -m hypernet.wiggles.note2_raman` (rough estimate: `note2_raman_rough`) |
| other lengths of the line excess (Appendix D) | `hypernet/wiggles/note2_metric_sensitivity_summary.csv`; `python -m hypernet.wiggles.note2_metric_sensitivity` |
| §9.2, the floor at VEIT and GAIT | `hypernet/wiggles/phase3_vs_prediction_common.csv`, `phase3_vs_prediction_floor.csv` |
| uncertainty (Table 5, Figure 8) | `python -m hypernet.wiggles.note_uncertainty` |
| laboratory SRFs (Figure 9) | `hypernet/labcal.py`; the lamp-line files of the HYPSTAR team, which are not in the repository |
| all figures and their numbers | `python -m hypernet.wiggles.note_figures`; `hypernet/wiggles/note_figures.csv` |
| downloaded reference files | fetched on first use into `$OS_COLOR/hypernet/ref/` and checked by their SHA-256: TSIS-1 HSRS and the IAG solar atlas (`hypernet/refspec.py`); ozone (Serdyuchenko et al. 2014), NO₂ (Vandaele et al. 1998) and O₂-O₂ (Hermans 2011) cross sections (`hypernet/emod.py`).  HITRAN line lists via `hapi`.  Pure water for the Raman model from the `ocpy` package |
| check of the numbers in this note | `python -m hypernet.wiggles.note_check` |

In the code the methods are called `linear`, `ruddick2023` and `srf`.

## Appendix D. The line excess at other lengths

Gate G3 was fixed with a step of 1 nm and a window of ± 5 nm (§6.1).  Here the whole test
is repeated for steps of 0.5, 1 and 2 nm and windows of ± 3, 5 and 8 nm: the measured
reductions on the same 111 test sequences, and the simulated reduction (§5) that sets each
instrument's minimum, both with the new lengths.  Nothing else changes, and the score of
§6.2 stays the one at (1 nm, ± 5 nm).

**Table D1.  The test at nine lengths.**  Reduction of the line excess with the method of
this note, median over the test sequences; in brackets the minimum, three quarters of the
simulated reduction.  "E on both" is the range over the three instruments with a sharper E,
"E ≈ L" the range of our method over the other four.  "Line / away" is the median of
rms(near) / rms(away) under linear interpolation: the lowest instrument with a sharper E,
then the highest with E ≈ L.  The last column lists where the wavelength-scale step we
dropped (§6.2) would have failed its no-harm test.  Bold: the lengths of gate G3.

| step | window | 122302 | 122304 | 120242 | E on both | E ≈ L | line / away | scale step fails |
|---|---|---:|---:|---:|---:|---:|---:|---|
| 0.5 nm | ± 3 nm | 53 % (36) | 22 % (45), short | 27 % | −7 to 0 % | −4 to 1 % | 1.31 / 1.20 | — (121231: undefined) |
| 0.5 nm | ± 5 nm | 48 % (26) | 20 % (35), short | 22 % | −6 to 0 % | −5 to 0 % | 1.24 / 1.17 | 122305 |
| 0.5 nm | ± 8 nm | 40 % (13) | 22 % (22) | 26 % | −5 to −1 % | −9 to 0 % | 1.21 / 1.10 | 121222 |
| 1 nm | ± 3 nm | 68 % (53) | 48 % (57), short | 57 % | −4 to −3 % | −5 to 4 % | 1.85 / 1.50 | 121222, 121231 |
| **1 nm** | **± 5 nm** | **64 % (48)** | **51 % (54), short** | **56 %** | **−5 to −3 %** | **−4 to 0 %** | **1.64 / 1.32** | **121231** |
| 1 nm | ± 8 nm | 63 % (45) | 50 % (51), short | 55 % | −4 to −3 % | −11 to 0 % | 1.58 / 1.25 | 121222, 121231 |
| 2 nm | ± 3 nm | 90 % (49) | 68 % (54) | 79 % | −5 to −4 % | −27 to 14 % | 2.27 / 1.31 | 121231 |
| 2 nm | ± 5 nm | 81 % (48) | 64 % (53) | 71 % | −5 to −3 % | −16 to 6 % | 2.00 / 1.35 | 121231 |
| 2 nm | ± 8 nm | 81 % (48) | 67 % (53) | 72 % | −5 to −3 % | −4 to 11 % | 1.82 / 1.21 | 121231, 122305 |

- **The ranking holds everywhere.**  On the three instruments with a sharper E, our method
  removes the most at every length, and the E SRF on both sides never lowers the line excess: from −7 to 0 %.
- **The two groups stay apart.**  At every length the lines stand out more on each
  instrument with a sharper E than on any with E ≈ L.
- **122302 passes everywhere.**  At every length at least 80 % of the sequences improve on
  122302 and 122304, and the level away from the lines stays within its limits on all five
  instruments that are judged.
- **The verdict on 122304 depends on the step.**  It falls short in 5 of the 6 combinations
  with a step of 0.5 or 1 nm; at (0.5 nm, ± 8 nm) it meets its minimum to within 0.2 points.
  With a step of 2 nm it passes with all three windows: 64 to 68 % against minima of 53 to
  54 %.  We keep the verdict of the lengths fixed beforehand.
- **Short steps see noise.**  0.5 nm is about one pixel.  The lines stand out less with a
  step of 0.5 nm (1.21 to 1.31 against 1.58 to 1.85 at 1 nm, lowest instrument with a sharper
  E), the measured reductions are smaller, and the minimum moves with the window.  A step of
  1 nm or more measures structure at the instrument's resolution, about 2.5 nm.
- **On the E ≈ L instruments** our method changes the line excess by between −11 and 4 % at
  steps of 0.5 and 1 nm, and from −27 to 14 % at 2 nm, most of it on 121231 in turbid water,
  where the lines hardly stand out (§6.2).  The wavelength-scale step we dropped fails its
  no-harm test on at least one instrument in 8 of the 9, and on 121231 in 6.  Dropping it
  holds at any length.

## References

- Chance, K., Kurosu, T. P. & Sioris, C. E. (2005), Undersampling correction for array
  detector-based satellite spectrometers, *Appl. Opt.* 44, 1296-1304.
- Coddington, O. M., et al. (2021), The TSIS-1 Hybrid Solar Reference Spectrum, *Geophys.
  Res. Lett.* 48, e2020GL091709.
- Coddington, O. M., et al. (2023), Version 2 of the TSIS-1 Hybrid Solar Reference Spectrum
  and Extension to the Full Spectrum, *Earth Space Sci.* 10(3), e2022EA002637.
- Dirksen, R. J., et al. (2011), Evaluation of stratospheric NO₂ retrieved from the Ozone
  Monitoring Instrument: intercomparison, diurnal cycle, and trending, *J. Geophys. Res.*
  116, D08305.
- Gordon, I. E., et al. (2022), The HITRAN2020 molecular spectroscopic database, *J. Quant.
  Spectrosc. Radiat. Transfer* 277, 107949.
- Hermans, C. (2011), O₂-O₂ absorption cross sections at 298 K, BIRA-IASB Spectroscopy Lab,
  as distributed by the MPI-Mainz UV/VIS Spectral Atlas (Keller-Rudek et al. 2013).
- Huber, D. E., et al. (2026), Global NO₂ changes between 2019 and 2024 as observed by
  TROPOMI in urban areas and emerging hotspots, *Atmos. Chem. Phys.* 26, 3783.
- Kasten, F. & Young, A. T. (1989), Revised optical air mass tables and approximation
  formula, *Appl. Opt.* 28, 4735-4738.
- Keller-Rudek, H., Moortgat, G. K., Sander, R. & Sörensen, R. (2013), The MPI-Mainz UV/VIS
  Spectral Atlas of gaseous molecules of atmospheric interest, *Earth Syst. Sci. Data* 5,
  365-373.
- Lee, Z., Carder, K. L. & Arnone, R. A. (2002), Deriving inherent optical properties from
  water color: a multiband quasi-analytical algorithm for optically deep waters, *Appl.
  Opt.* 41, 5755-5772.
- Reiners, A., Mrotzek, N., Lemke, U., Hinrichs, J. & Reinsch, K. (2016), The IAG solar
  flux atlas: accurate wavelengths and absolute convective blueshift in standard solar
  spectra, *Astron. Astrophys.* 587, A65.
- Ruddick, K. G., De Vis, P., Goyens, C., Kuusk, J., Lavigne, H. & Vanhellemont, Q. (2023),
  Second derivative water reflectance spectra for phytoplankton species detection: origin,
  impact and removal of spectral wiggles, *Proc. SPIE Remote Sensing*, Amsterdam.
- Serdyuchenko, A., Gorshelev, V., Weber, M., Chehade, W. & Burrows, J. P. (2014), High
  spectral resolution ozone absorption cross-sections – Part 2: Temperature dependence,
  *Atmos. Meas. Tech.* 7, 625-636.
- Vandaele, A. C., et al. (1998), Measurements of the NO₂ absorption cross-section from
  42 000 cm⁻¹ to 10 000 cm⁻¹ (238-1000 nm) at 220 K and 294 K, *J. Quant. Spectrosc. Radiat.
  Transfer* 59, 171-184.
- Westberry, T. K., Boss, E. & Lee, Z. (2013), Influence of Raman scattering on ocean color
  inversion models, *Appl. Opt.* 52, 5552-5561.

## Acknowledgements

[To be agreed.]  The field data and the laboratory calibrations were provided by the
HYPERNETS team.
