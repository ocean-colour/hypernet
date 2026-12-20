# Interpolating the irradiance: `InterpolationWavSRF`

`InterpolationWavSRF` is a Python class that moves the downwelling irradiance Ed
onto the wavelengths of the radiance. It can take the place of
`InterpolationWavLinear`, the class that does this today in the
[HYPERNETS processor](https://github.com/HYPERNETS/hypernets_processor). Its
purpose is to reduce the small wiggles that some HYPSTAR instruments show in the
water reflectance at the wavelengths of solar absorption lines.

It is written for people who run or maintain the processor, and for anyone who
computes reflectance from HYPSTAR radiance and irradiance themselves. If you only
read the Release 2 reflectance files, you do not need it.

The code is in `hypernet/snippets/interpolate_wav_srf.py`.

## What it is for

The water reflectance ρw is π times the water-leaving radiance, divided by Ed. A
HYPSTAR measures the two with different channels, called L (radiance) and E
(irradiance). The channels differ in two ways:

- **Their pixels lie at different wavelengths.** Ed therefore has to be moved to
  the L pixels before dividing.
- **On some instruments their resolution differs too.** Each channel smooths
  sunlight with its own spectral response function (SRF), about 2.6 nm wide. If
  the E channel's is narrower, E records deeper solar lines than L does.

Linear interpolation handles neither exactly. A line that the two channels saw
differently does not cancel in the ratio, and it leaves a wiggle in ρw. The
wiggles are up to a few percent of ρw, but they dominate its second derivative,
which is used to detect phytoplankton pigments.

![How a wiggle arises at the solar G band](../reports/figs/note/fig1_problem.png)

*A solar line near 431 nm, computed from a model solar spectrum. (a) The same
sunlight seen by the E and L channels of HYPSTAR 122304. (b) The error in the
reflectance of a perfectly smooth target, for three ways to interpolate Ed. The
method described here removes it, by construction in this ideal case.*

## How it works

The class uses a model of the solar irradiance at the ground, at high spectral
resolution. Write {math}`M_E(\lambda)` and {math}`M_L(\lambda)` for that model as the E and the
L channel would see it at wavelength {math}`\lambda`. An L pixel at {math}`\lambda_L` lies
between the E pixels {math}`\lambda_1` and {math}`\lambda_2`, a fraction {math}`w` of the way from
the first. Then

```{math}
E_d(\lambda_L) = M_L(\lambda_L)
  \left[ (1-w)\,\frac{E(\lambda_1)}{M_E(\lambda_1)}
         + w\,\frac{E(\lambda_2)}{M_E(\lambda_2)} \right] .
```

In words:

1. **Divide** the measured irradiance by the model as the E channel sees it. The
   solar lines cancel, and what remains is smooth.
2. **Interpolate** that smooth ratio linearly to the L pixel.
3. **Multiply** by the model as the *L* channel sees it. The lines come back, at
   the resolution of the radiance that Ed will be divided into.

Only the shape of the model matters, because its level cancels. The formula is
eq. 14 of Ruddick et al. (2023), with the model at the L pixel seen through the L
response, as intended there; their eq. 15 gives the model only at the E pixels. The
class calls the version above `srf`. It calls `ruddick2023` the reading with the E
response in step 3 as well, which corrects the different central wavelengths but
not the different widths.

### What it does for each instrument

The instrument and the date select a row of a table,
`hypernet/data/srf_table.csv`. It holds the response functions of both channels,
small corrections to their wavelength scales, and the method to use. The method is
`srf` where the E channel is narrower than L by at least 0.15 nm.

| HYPSTAR | from | L minus E width | method |
|---|---|---:|---|
| 120242 | Nov 2024 | 0.47 nm | `srf` |
| 122302 | Jan 2023 | 0.40 nm | `srf` |
| 122304 | Jan 2023 | 0.52 nm | `srf` |
| 122304 | Nov 2024 | 0.39 nm | `srf` |
| 121222 | Oct 2021 | −0.08 nm | `linear` |
| 121222 | Mar 2025 | 0.02 nm | `linear` |
| 121231 | Oct 2021 | −0.05 nm | `linear` |
| 122303 | Jan 2023 | 0.05 nm | `linear` |
| 122305 | Jan 2023 | 0.06 nm | `linear` |

*Widths are full widths at half maximum of Gaussian fits, 400–680 nm. Each row
holds from the calibration in the month given until the instrument's next row.*

**For the `linear` instruments nothing changes**: the output equals that of
`InterpolationWavLinear` exactly.

### Where it stays linear

Even with `srf`, some wavelengths keep linear interpolation:

- **Water-vapour bands**, 700–745, 785–845 and above 888 nm, and **oxygen bands**,
  681–700 and 755–775 nm. The model irradiance is not good enough there. The
  change-over at each edge is 3 nm wide.
- **Outside the model**, which covers 380–1000 nm.
- **Outside the E pixels**, where it extrapolates linearly, as
  `InterpolationWavLinear` does.

## Installing it

```bash
git clone https://github.com/ocean-colour/hypernet.git
cd hypernet
pip install -e .                  # Python 3.12 or later
export OS_COLOR=/path/to/a/data/folder
```

The model irradiance is built from three public datasets: the TSIS-1 solar
spectrum, HITRAN absorption lines, and ozone cross-sections. They are downloaded
the first time the `srf` method runs, into `$OS_COLOR/hypernet`. That needs a
network connection once, about a minute, and about 130 MB of disk; some progress
messages are printed. On a machine without network
access, copy that folder from another one. If `OS_COLOR` is not set, the files go
into the current directory.

If you would rather copy files than install the package, these are enough for the
class. Keep the folder layout, and put `hypernet` on the Python path:

```text
hypernet/__init__.py
hypernet/srf.py
hypernet/srfcal.py
hypernet/srftable.py
hypernet/edinterp.py
hypernet/emod.py
hypernet/refspec.py
hypernet/snippets/__init__.py
hypernet/snippets/interpolate_wav_srf.py
hypernet/data/srf_table.csv
```

[Adding an instrument](#adding-a-new-instrument) needs four more:

```text
hypernet/new_instrument.py
hypernet/whn_l1a.py
hypernet/whn_srf.py
hypernet/data/wavescale_window_pattern.csv
```

Besides the packages the processor already uses, they need `hitran-api`.

After the download, a model is built once for every 5° of solar zenith angle, which takes
a few seconds, and is kept on disk.

## Using it

Create the object, call `setup` once per sequence, then `meas_function`:

```python
from hypernet.snippets.interpolate_wav_srf import InterpolationWavSRF

interp = InterpolationWavSRF()
interp.setup(sza, "w", wav_irr, system_id="HYPSTAR_122304", date="20250825T1015")
ed = interp.meas_function(wav_rad, wav_irr, irr)
```

| variable | type | meaning |
|---|---|---|
| `sza` | float or array | solar zenith angle, degrees; an array is averaged |
| `"w"` | str | network name; the processor passes it, the class ignores it |
| `wav_irr` | array (n_E,) | wavelengths of the E pixels, nm |
| `wav_rad` | array (n_L,) | wavelengths of the L pixels, nm |
| `irr` | array (n_E,) or (n_E, n_scan) | irradiance on the E pixels, any unit |
| `ed` | array (n_L,) or (n_L, n_scan) | irradiance on the L pixels, same unit as `irr` |

`system_id` is the attribute of that name in the HYPSTAR files. `irr` must be on
the E channel's own pixels, as in the L1A and L1B files. From L1C
on, Ed has already been interpolated, so the class cannot be applied to those files.

### A complete example

This example needs no data files. It simulates what HYPSTAR 122304 would record
under a clear sky, so the right answer is known, and compares the two methods:

```python
import numpy as np

import hypernet
from hypernet import emod, srftable
from hypernet.snippets.interpolate_wav_srf import InterpolationWavSRF

instrument, date, sza = "HYPSTAR_122304", "20250825T1015", 40.0

# The real pixel wavelengths of the two channels, 390-900 nm
grids = np.load(hypernet.__path__[0] + "/data/hypstar_grids.npz")
wav_irr = grids["grid_E_122304"]
wav_rad = grids["grid_L_122304"]
wav_irr = wav_irr[(wav_irr > 390) & (wav_irr < 900)]
wav_rad = wav_rad[(wav_rad > 392) & (wav_rad < 898)]

# Simulate: the same sunlight, seen by the E channel and by the L channel
sun = emod.emod_for(sza)
irr = emod.emod_on_grid(sun, wav_irr, srftable.srf_for(instrument, "E", date))
truth = emod.emod_on_grid(sun, wav_rad, srftable.srf_for(instrument, "Ld", date))

# The simulated wavelengths are exact, so switch the wavelength corrections off.
# Leave these two arguments out for real data.
exact = dict(shift=0.0, stretch=0.0)

near = (wav_rad > 426) & (wav_rad < 436)        # around the solar G band
for method in ("linear", "srf"):
    interp = InterpolationWavSRF()
    interp.setup(sza, "w", wav_irr, instrument, date, method=method,
                 scale_irr=exact, scale_rad=exact)
    ed = interp.meas_function(wav_rad, wav_irr, irr)
    error = 100 * np.abs(ed / truth - 1)
    print(f"{method:7s} largest error near 431 nm: {error[near].max():.2f} %")
```

It prints:

```text
linear  largest error near 431 nm: 2.91 %
srf     largest error near 431 nm: 0.00 %
```

The `srf` error is zero because the same model made the spectrum and corrected it.
Real spectra do not match the model this well;
see [What to expect](#what-to-expect).

### In the HYPERNETS processor

Three changes are needed. They were written against commit `9a12819a`.

1. In `interpolation/measurement_functions/interpolation_factory.py`, import
   `InterpolationWavSRF` and add it to the list `interpolators`.
2. In `etc/processor_water_defaults.config`, set
   `measurement_function_interpolate_wav = InterpolationWavSRF`.
3. In `interpolation/interpolate.py`, function `interpolate_irradiance`, also pass
   the instrument and the date to `setup`:

   ```python
   interpolation_function_wav.setup(
       np.nanmean(dataset_l1b_irr["solar_zenith_angle"].values),
       self.context.get_config_value("network"),
       dataset_l1b_irr["wavelength"].values,
       system_id=dataset_l1b_irr.attrs["system_id"],
       date=np.datetime64(int(dataset_l1b_irr["acquisition_time"].values[0]), "s"),
   )
   ```

   The files store `acquisition_time` in seconds since 1970, so it has to be
   converted to a date.

If step 3 is left out, the class warns and interpolates linearly, as today.

We have tested the class on simulated spectra through the processor's own factory, with
and without Monte Carlo uncertainties, but **not in a full run of the processor**. The
processor at that commit calls `run()` of the `punpy` package, which was renamed in
`punpy` 1.0.7, so it needs `punpy` 1.0.6 or earlier whichever class you use.

## Options

All are keyword arguments of `setup`:

| argument | default | effect |
|---|---|---|
| `method` | from the table | force `"linear"`, `"srf"` or `"ruddick2023"` |
| `srf_irr`, `srf_rad` | from the table | your own response functions, as `hypernet.srf.SRFModel` |
| `scale_irr`, `scale_rad` | from the table; none for `linear` | your own wavelength corrections, `dict(shift=..., stretch=...)` in nm |
| `emod` | built for `sza` | your own model irradiance, `(wavelength, flux)` |
| `pwv_mm` | 15 | water-vapour column of the model, mm; the nearest of 7.5, 15 and 30 is used |
| `water` | `"linear"` | `"srf"` uses the method in the water-vapour bands; `"fit"` does too, after fitting the column to the spectrum given as `irr` |
| `o2` | `"linear"` | `"srf"` uses the method in the oxygen bands |
| `table` | the shipped table | another table with the same columns |

We leave `water` and `o2` at `"linear"`: in our tests the alternatives gave no
consistent gain.

If you pass the table's response functions yourself, without `system_id` and
`date`, pass `method` as well. The automatic choice then compares the widths in a
slightly different way, and gives `linear` for 122302.

## Uncertainties

`punpy` can propagate the uncertainties of the response functions and wavelength
scales into Ed. Build the object with `srf_inputs=True`, and after `setup` add the
extra variables to the irradiance dataset:

```python
from hypernet.snippets.interpolate_wav_srf import InterpolationWavSRF, add_srf_variables

interp = InterpolationWavSRF(prop=prop, corr_dims="wavelength",
                             yvariable="irradiance", srf_inputs=True)
interp.setup(sza, "w", wav_irr, system_id=system_id, date=date)
dataset_l1b_irr = add_srf_variables(dataset_l1b_irr, interp)
```

The processor's call to `propagate_ds_specific` then includes them, in the
component `systematic_indep`. Two things to know:

- In the processor, build the object directly as above, not through its factory.
  The factory passes the same arguments to every class, and the others do not know
  `srf_inputs`.
- The processor propagates uncertainties only if `mcsteps` is above 0. Its default
  for water is 0.

## Adding a new instrument

The class knows only the instruments in its table. To add one, you measure the
response functions of its two channels from its own field data. The command below
does this, with the recipe that made our table. It needs no laboratory data.

The same steps apply when an instrument already in the table is **recalibrated**.
Until you add the new calibration, the class keeps using the previous row.

### 1. Collect the files

You need the `L1A_IRR` and `L1A_RAD` files of several sequences:

- **L1A**, because there each channel is still on its own pixels. The public
  Release 2 holds only L2 files; the HYPERNETS team can provide L1A.
- **Clear sky.** Other sequences are recognised and left out.
- **All from the same calibration.** Files from several calibrations or instruments
  may share a folder; they are treated separately.
- **At least 3 sequences; better 5 or more**, on different days. To see how many are
  enough, we drew random subsets of our own sequences:

  | clear sequences | same method as with all of them, at least | scatter of the width difference |
  |---:|---:|---:|
  | 3 | 95 % | 0.04–0.08 nm |
  | 5 | 98 % | 0.04–0.06 nm |

Put them in one folder. Subfolders are searched too, and the file names must be the
original ones.

### 2. Build the table

```bash
python -m hypernet.new_instrument /path/to/L1A/files --output my_srf_table.csv
```

This takes a few seconds per sequence. In every sequence it fits the solar lines seen
by each channel, with the TSIS-1 solar spectrum as reference. That gives the channel's
width and its wavelength error from 390 to 870 nm. It then takes the medians over the
sequences and writes a copy of our table with two rows added, one for each channel.

### 3. Check what it prints

For each instrument and calibration you see the widths, their difference, the method
and the wavelength corrections. This is the output for a simulated instrument:

```text
HYPSTAR_999999  20260601T0900  sky clear
HYPSTAR_999999  20260601T1000  sky clear
HYPSTAR_999999  20260601T1100  sky clear
HYPSTAR_999999  20260601T1200  sky clear
HYPSTAR_999999  20260601T1300  sky clear
HYPSTAR_999999  20260601T1400  sky overcast

HYPSTAR_999999, calibrated 2026-05-01 (E) and 2026-05-01 (L), 5 clear sequences
  width at 550 nm: E 2.30, L 2.81 nm (Gaussian)
  L minus E, 400-680 nm: 0.50 +- 0.02 nm  ->  method srf
  wavelength scale of E: shift +0.049 +- 0.001, stretch -0.008 +- 0.001 nm
  wavelength scale of L: shift +0.001 +- 0.002, stretch -0.010 +- 0.001 nm

wrote my_srf_table.csv
```

- **The method** is `srf` if L minus E is 0.15 nm or more. With `linear`, the class will
  treat the instrument exactly as `InterpolationWavLinear` does, so nothing is gained,
  but nothing can go wrong either.
- **Widths** of our seven instruments lie between 2.1 and 2.8 nm, and the shift
  and stretch of the wavelengths are each below 0.15 nm. Values far outside these ranges point to a problem with the
  files or the calibration.
- **Lines that start with `CHECK`** name what is uncertain: too few sequences, a
  width difference too close to 0.15 nm to be sure of the method, or a poorly known
  wavelength scale. More sequences help with all three.

### 4. Use the new table

Pass it to `setup`:

```python
from hypernet.srftable import load_srf_table

my_table = load_srf_table("my_srf_table.csv")
interp.setup(sza, "w", wav_irr, system_id="HYPSTAR_123456", date="20260601T1000",
             table=my_table)
```

In the processor, add the same `table=` argument in step 3 of
[In the HYPERNETS processor](#in-the-hypernets-processor). The other instruments keep
the rows they had.

Then compare ρw with both methods on a few sequences that you did **not** use in
step 2. The wiggles at the solar lines should become smaller. If they do not, keep
`method="linear"` for this instrument.

### If you know the shape of the E channel

The fits assume a Gaussian response. On the three `srf` instruments the E channel has a
flatter top, described by a super-Gaussian with an exponent of about 2.5 to 2.9 (2 is a
Gaussian). If laboratory lamp lines give you this exponent, add it:

```bash
python -m hypernet.new_instrument /path/to/L1A/files --output my_srf_table.csv \
    --instrument HYPSTAR_123456 --shape-par 2.5
```

**The shape matters, so find it out if you can.** Assuming a Gaussian on our three
instruments changed Ed by 0.1 to 0.2 % (rms, 400–680 nm, on a model sky). That is small,
but it falls on the solar lines: in our simulations only 49 to 63 % of the gain remained.
The choice between `srf` and `linear` does not depend on the shape.

If you do not know the exponent, leave it out. The correction then still helps, but less.

### How far to trust this

We rebuilt the rows of our seven instruments with this command, as if each were new.
The method was the same every time, and the widths and wavelength corrections agreed
with the table within 0.005 nm. This shows that the command follows our recipe. It does
not show that the correction works on an instrument we have not seen, which is why step 4
asks for a comparison.

## When something goes wrong

| what you see | why | what to do |
|---|---|---|
| warning `no system_id/date; falling back to linear interpolation` | `setup` did not get both | pass `system_id` and `date` |
| `KeyError: no SRF table rows for ...` | the instrument is not in the table | [add it](#adding-a-new-instrument), or keep `InterpolationWavLinear` |
| `KeyError: ... is before the first calibration period in the table` | the date is too early, or was given in seconds since 1970 | check the date |
| warning `water-vapour fit failed` | `water="fit"` found no reliable column | nothing; the water bands are linear |

The class raises an error for an unknown instrument on purpose. The response
functions differ between instruments, so it does not guess.

## What to expect

We tested the method on sequences that had not been used to derive the response
functions. The score is how much the second derivative of ρw stands out near five
solar lines (the G band, Hβ, Mg b, Na D and Hα), above its level elsewhere.

| HYPSTAR | sequences tested | excess removed, median | 95 % interval |
|---|---:|---:|---:|
| 122302 | 30 | 64 % | 60–72 % |
| 122304 | 30 | 51 % | 46–55 % |
| 120242 | 4 | 56 % | 44–100 % |

- **A third to a half of the excess remains.** We do not know all of its causes.
- **For 122304 the gain is just below the 54 % we had set as a minimum** before the
  test. We recommend the method for it all the same, because all 30 sequences
  improved.
- **For 120242 the evidence is thin**, with four test sequences.
- **The other four instruments have weaker wiggles**, which a difference in resolution
  does not explain and this method does not address.
- **Broad features are kept.** The red peak, the height of ρw at 677-683 nm above
  its baseline, changes by less than 0.3 % in the median.

## Reference

Every function and argument is described in the docstrings:

```python
help(InterpolationWavSRF.setup)
```

The formula this method completes is from Ruddick, K. G., De Vis, P., Goyens, C.,
Kuusk, J., Lavigne, H. & Vanhellemont, Q. (2023), Second derivative water
reflectance spectra for phytoplankton species detection: origin, impact and removal
of spectral wiggles, *Proc. SPIE Remote Sensing*, Amsterdam.
