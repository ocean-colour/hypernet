Below are responses from Joel (normal text) to the
list of queries we sent him (text with ">")

> 1. The processor still uses the 2023_01 wavelength polynomials for 122304
>     after its November 2024 recalibration, and likewise for 122302.  The
>     2024_09 lab polynomials differ by 0.02-0.05 nm rms, and by up to 0.10 nm.
>     Is keeping the older wavelengths intentional?

That is intentional to some extent. The differences were within the
uncertainty of the wavelength scale calibration, and I have not
forwarded the September 2024 wavelength scale calibrations of units
122302 and 122304 for ingestion into the processor. Since the HYPSTAR
instruments deployed in the HYPERNETS network are prototypes from
different generations, I have performed more tests and calibrations on
them than are actually used in operational data processing. Without
periodic recalibrations, we cannot determine whether the wavelength
scale remains stable over time. A difference of 0.1 nm is well below the
spectral resolution, and therefore I did not consider it necessary to
update the wavelength scale coefficients used in processing.

> 2. Is there a lab wavelength calibration for 121222 from its March 2025
>     recalibration?  The zip has only the 2021_07 epochs for that unit.

No, the wavelength calibration was not performed during the March 2025
radiometric calibration. Unit 121222 has only a single wavelength
calibration, which was carried out in July 2021. In general, the
wavelength calibration of the VNIR modules has proven to be very stable,
provided that the optical path of the instrument has not been altered,
for example through disassembly and reassembly.

> 3. What is the wl column in lamp_vnir.dat?  It looks like a fixed nominal
>     grid for each instrument, perhaps the factory one, and deltawl is
>     measured against it.

Correct.

> 4. How does the lamp illuminate the irradiance entrance optic during the
>     wavelength calibration?  Is it into the diffuser, at what angle, and
>     does it fill it?  In the lab the E profile is flat-topped (exponent about
>     2.8), while our solar-line fit on the VEIT sequence gives about 2.2.  We
>     would like to know whether sunlight and skylight fill the diffuser
>     differently from the lamp.

During wavelength calibration, a Pen-Ray lamp is positioned
approximately 2 cm from the diffuser, with the optical axis of the
irradiance entrance intersecting roughly the centre of the Pen-Ray lamp
at a right angle. A white PTFE panel is placed behind the lamp, and the
radiance entrance measures the light scattered from the panel. Given the
diffusing properties of the irradiance entrance, the lamp can be
considered to illuminate the entrance reasonably uniformly. I have not
investigated any angular effects associated with the wavelength
calibration procedure.

> 5. Is there any news on the L1A delivery (L1A_IRR, L1A_RAD, L1C_ALL and
>     L2A_REF for the sequences in our request) and the RAD and IRR
>     calibration files?  The remaining checks, and the before-and-after test
>     on real data, depend on them.

I hope Kevin can provide you the processor files.

> 6. Which lines did you fit for the wavelength polynomials?  We have
>     assumed all the lines listed in deltawl_vnir.dat for each epoch.

Correct.

> A note on the data: I have committed two tables derived from your files
> to our hypernet repository, whose documentation is public.  They hold
> the polynomial coefficients of every epoch and the lab FWHM at each lamp
> line, with our own refits of the line shapes.  The raw files themselves
> are not in the repository.  If you would rather these tables were not
> public, please tell me and I will take them down.
I see no reason to hide these files. The calibration files are also
publicly accessible in the processor's github repository.