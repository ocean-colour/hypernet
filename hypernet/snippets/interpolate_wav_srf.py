"""Put the irradiance Ed on the radiance wavelengths, using the spectral
response functions (SRFs) of both HYPSTAR channels.

The module holds one class, :class:`InterpolationWavSRF`, a drop-in replacement
for ``InterpolationWavLinear`` of ``hypernets_processor``, and one helper,
:func:`add_srf_variables`, for the uncertainties.  A guide with a worked example
is in ``docs/wiggles_interpolate.md``.

**Why.**  The reflectance is a radiance divided by an irradiance, and the two
come from two channels of the instrument, L and E.  Their pixels lie at different
wavelengths, so Ed must first be moved to the L pixels.  On some instruments the
E channel is also sharper: it records deeper solar absorption lines than the L
channel does.  Linear interpolation leaves that difference in Ed, and it appears
in the reflectance as small wiggles at the solar lines.

**How.**  Let M be a model irradiance at high spectral resolution, and M_E(x) and
M_L(x) that model seen through the E or L SRF centred on wavelength x.  An L pixel
at x lies between the E pixels x1 and x2, a fraction w of the way from x1.  Then::

    linear        Ed(x) = (1 - w) E(x1) + w E(x2)
    srf           Ed(x) = M_L(x) [(1 - w) E(x1) / M_E(x1) + w E(x2) / M_E(x2)]
    ruddick2023   as srf, with M_E(x) in place of M_L(x)

With ``srf`` the result has the resolution of the L channel.  Only the shape of
the model matters: its absolute level cancels.

**What happens by default**, for an instrument and date in the SRF table
(``hypernet/data/srf_table.csv``):

- The table names the method: ``srf`` if the E channel is narrower than the L
  channel by 0.15 nm or more (both widths from Gaussian fits), else ``linear``.
- ``srf`` first corrects the wavelengths of E and L, by the shift and stretch in
  the table.
- ``linear`` corrects nothing, so its Ed is exactly that of
  ``InterpolationWavLinear``.
- With ``srf``, the water-vapour bands (700-745, 785-845, > 888 nm) and the O2
  bands (681-700, 755-775 nm) keep linear interpolation, at the corrected
  wavelengths.  The change-over is 3 nm wide.  The model irradiance is not good
  enough there.
- L pixels outside the E grid are extrapolated linearly, as
  ``InterpolationWavLinear`` does.

**Conventions.**  Wavelengths are in nm, in air.  The irradiance may be in any
unit, and the output is in the same one.  n_E and n_L are the numbers of E and L
pixels, n_scan the number of scans.

**What to change in hypernets_processor.**  The class was written against commit
``9a12819a``.  It has been tested through the processor's factory on simulated
spectra, but not in a full run of the processor.  That commit needs ``punpy``
1.0.6 or earlier, with or without this class: it calls ``run()``, renamed in 1.0.7.

1. ``interpolation/measurement_functions/interpolation_factory.py``: import
   ``InterpolationWavSRF`` and add it to the list ``interpolators``.
2. ``etc/processor_water_defaults.config``: set
   ``measurement_function_interpolate_wav = InterpolationWavSRF``.
3. ``interpolation/interpolate.py``, ``Interpolate.interpolate_irradiance``:
   pass the instrument and the date to ``setup``::

       interpolation_function_wav.setup(
           np.nanmean(dataset_l1b_irr["solar_zenith_angle"].values),
           self.context.get_config_value("network"),
           dataset_l1b_irr["wavelength"].values,
           system_id=dataset_l1b_irr.attrs["system_id"],
           date=np.datetime64(int(dataset_l1b_irr["acquisition_time"].values[0]), "s"))

   ``acquisition_time`` is in seconds since 1970, and ``setup`` needs a date,
   hence the conversion.  Without ``system_id`` and ``date`` the class warns and
   interpolates linearly, so an install that skips this step behaves as today.
4. Install ``hypernet`` next to the processor, or copy the ten files listed in
   ``docs/wiggles_interpolate.md`` ("Installing it").
5. Optional, for the uncertainties of the SRFs and wavelength scales: in
   ``interpolate_irradiance``, build the object directly rather than through the
   factory, which passes the same keywords to every class::

       interpolation_function_wav = InterpolationWavSRF(
           prop=prop, corr_dims="wavelength", yvariable="irradiance", srf_inputs=True)

   After ``setup``, call
   ``dataset_l1b_irr = add_srf_variables(dataset_l1b_irr, interpolation_function_wav)``.
   The processor's ``propagate_ds_specific`` call then includes them.  It runs
   only if ``mcsteps`` is above 0, and the default for water is 0.
"""
import warnings

import numpy as np
import scipy.interpolate
from punpy import MeasurementFunction

from hypernet import edinterp, srftable
from hypernet import srf as srfmod
from hypernet.srfcal import HALF, LAM0

#: Names (str) of the four extra inputs used with ``srf_inputs=True``: the width
#: coefficients of the E and L SRFs, then the wavelength-scale corrections of E
#: and L.  None of them may contain an existing input's name right after the component
#: (punpy finds ``u_*_<component>_<var>`` by substring: a name like
#: ``wavelength_scale_*`` would be taken as an uncertainty of ``wavelength``).
SRF_INPUT_NAMES = ['srf_coeffs_irradiance', 'srf_coeffs_radiance',
                   'wavescale_irradiance', 'wavescale_radiance']


def _first_col(w):
    """A wavelength array as one vector.

    ``punpy`` may repeat the wavelengths for every scan; the columns are then
    identical and the first is enough.

    Parameters
    ----------
    w : array_like of float, shape (n,) or (n, n_scan)
        Wavelengths, nm.

    Returns
    -------
    numpy.ndarray of float, shape (n,)
        The wavelengths, nm.
    """
    w = np.asarray(w, dtype=float)
    return w[:, 0] if w.ndim > 1 else w


def _scale_vec(scale):
    """A wavelength-scale correction as a vector.

    Parameters
    ----------
    scale : dict or None
        Correction with the keys ``'shift'`` and ``'stretch'`` (float, nm; 0 if
        missing).  None means no correction.

    Returns
    -------
    numpy.ndarray of float, shape (2,)
        ``[shift, stretch]``, nm.
    """
    if scale is None:
        return np.zeros(2)
    return np.array([scale.get('shift', 0.0), scale.get('stretch', 0.0)], dtype=float)


class InterpolationWavSRF(MeasurementFunction):
    """Ed on the L pixels, using the SRFs of the E and L channels.

    Call :meth:`setup` once per sequence, then :meth:`meas_function` (or let
    ``punpy`` call it).  The module docstring gives the method and the changes
    needed in the processor.

    Parameters
    ----------
    *args : tuple
        Positional arguments of ``punpy.MeasurementFunction``, passed on unchanged.
    srf_inputs : bool, optional
        If True, the SRF coefficients and wavelength scales become four extra
        inputs of :meth:`meas_function` (:data:`SRF_INPUT_NAMES`), so that
        ``punpy`` can propagate their uncertainties.  Default False.
    **kwargs : dict
        Keyword arguments of ``punpy.MeasurementFunction``, such as ``prop``
        (punpy.MCPropagation), ``corr_dims`` (str) or ``yvariable`` (str).  None
        is needed to call :meth:`meas_function` directly.

    Attributes
    ----------
    srf_inputs : bool
        As given to the constructor.
    method : str
        Method in use: ``'linear'``, ``'srf'`` or ``'ruddick2023'``.  It is
        ``'linear'`` until :meth:`setup` is called.
    srf_irr : hypernet.srf.SRFModel or None
        SRF of the E channel.
    srf_rad : hypernet.srf.SRFModel or None
        SRF of the L channel.
    scale_irr : dict or None
        Wavelength-scale correction of E (see :meth:`setup`); None means none.
    scale_rad : dict or None
        Wavelength-scale correction of L; None means none.
    emod : dict or tuple or None
        Model irradiance in use.  None with ``'linear'``, unless one was passed.
    linear_regions : tuple of (float, float)
        Wavelength ranges, nm, that keep linear interpolation although
        :attr:`method` is another one.
    pwv_fit : dict or None
        Result of the water-vapour fit (:func:`hypernet.emod.fit_pwv`), with the
        column ``'pwv'`` (float, mm), ``'ok'`` (bool) and ``'flags'`` (list of
        str).  None if no fit was asked for.

    Examples
    --------
    ``wav_irr`` (n_E,), ``irr`` (n_E, n_scan) and ``wav_rad`` (n_L,) are arrays from
    one sequence, with the sun 40 degrees from the zenith:

    >>> interp = InterpolationWavSRF()
    >>> interp.setup(40.0, 'w', wav_irr, 'HYPSTAR_122304', '20250825T1015')
    >>> interp.method
    'srf'
    >>> ed = interp.meas_function(wav_rad, wav_irr, irr)      # shape (n_L, n_scan)
    """

    def __init__(self, *args, srf_inputs=False, **kwargs):
        """Create the object, with linear interpolation until :meth:`setup`.

        Parameters
        ----------
        *args : tuple
            Positional arguments of ``punpy.MeasurementFunction``.
        srf_inputs : bool, optional
            Make the SRFs and wavelength scales extra inputs (see the class).
            Default False.
        **kwargs : dict
            Keyword arguments of ``punpy.MeasurementFunction``.
        """
        self.srf_inputs = bool(srf_inputs)
        self.method = 'linear'
        self.srf_irr = self.srf_rad = None
        self.scale_irr = self.scale_rad = None
        self.emod = None
        self.linear_regions = ()
        self.pwv_fit = None
        super().__init__(*args, **kwargs)

    def setup(self, szas, network, irr_wavs, system_id=None, date=None, *, method=None,
              srf_irr=None, srf_rad=None, scale_irr=None, scale_rad=None, emod=None,
              pwv_mm=15.0, table=None, water='linear', o2='linear', irr=None):
        """Choose the method and load what it needs, for one sequence.

        The first three arguments are those the processor passes today.  With
        ``system_id`` and ``date`` too, everything else comes from the SRF table and
        the model irradiance.  The keyword arguments override single choices.

        Parameters
        ----------
        szas : float or array_like of float
            Solar zenith angle(s) of the sequence, degrees.  Their mean, rounded to
            the nearest 5 degrees, selects the model irradiance.
        network : str
            Network name (``'w'`` or ``'l'``).  Accepted because the processor passes
            it; not used.
        irr_wavs : array_like of float, shape (n_E,) or (n_E, n_scan)
            Wavelengths of the E pixels, nm.  Used only with ``water='fit'``.
        system_id : str, optional
            Instrument, as in the files' ``system_id`` attribute, for example
            ``'HYPSTAR_122304'``.
        date : str, datetime.datetime, numpy.datetime64 or pandas.Timestamp, optional
            Date of the sequence, which selects the calibration period.  A string may
            be ``'YYYYMMDDTHHMM'`` or ISO, ``'YYYY-MM-DD'``.  Seconds since 1970 are
            not accepted; convert them with ``numpy.datetime64(seconds, 's')``.
        method : {'linear', 'srf', 'ruddick2023'}, optional
            Method to use instead of the table's.  Without ``system_id`` and ``date``
            the default is the choice of :func:`hypernet.edinterp.choose_method` for
            ``srf_irr`` and ``srf_rad``.  That function compares the SRF widths
            themselves, while the table compares Gaussian fits; for HYPSTAR_122302
            they disagree, so pass ``method`` if you pass the table's SRFs by hand.
        srf_irr : hypernet.srf.SRFModel, optional
            SRF of the E channel, instead of the table's.  Without ``system_id`` and
            ``date``, give both ``srf_irr`` and ``srf_rad``, or neither.
        srf_rad : hypernet.srf.SRFModel, optional
            SRF of the L channel, instead of the table's.
        scale_irr : dict, optional
            Wavelength-scale correction of the E channel, instead of the table's.
            Keys: ``'shift'`` and ``'stretch'`` (float, nm) and, for the
            uncertainties, ``'shift_err'`` and ``'stretch_err'`` (float, nm) or
            ``'cov'`` (array (2, 2), nm^2).  The corrected wavelength is
            ``wav + shift + stretch * (wav - 630) / 240``.  If given, it is applied
            with ``'linear'`` too.
        scale_rad : dict, optional
            The same for the L channel.
        emod : dict or tuple of array, optional
            Model irradiance to use instead of :func:`hypernet.emod.emod_for`:
            ``(lam, flux)``, or a dict with ``'lam'`` and one of ``'E'``, ``'Ed'`` or
            ``'Emod'``.  Wavelengths in nm (air), ascending and much finer than the
            SRF (the default has 0.01 nm); flux in any unit.
        pwv_mm : float, optional
            Water-vapour column of the model, mm.  The nearest of 7.5, 15 and 30 is
            used.  It has little effect while the water bands are linear.
            Default 15.
        table : pandas.DataFrame, optional
            SRF table to use instead of the shipped one, for example with a new
            instrument added (:mod:`hypernet.new_instrument`).  Read it with
            :func:`hypernet.srftable.load_srf_table`.
        water : {'linear', 'fit', 'srf'}, optional
            What to do in the water-vapour bands when the method is not ``'linear'``:

            - ``'linear'`` (default): linear interpolation.
            - ``'fit'``: fit the water-vapour column to ``irr``, then use the method.
              If the fit fails, warn and use linear interpolation.
            - ``'srf'``: use the method, with the column ``pwv_mm``.
        o2 : {'linear', 'srf'}, optional
            The same choice for the O2 bands.  Default ``'linear'``.
        irr : array_like of float, shape (n_E,) or (n_E, n_scan), optional
            Irradiance of the sequence, for ``water='fit'``.  Scans are averaged.

        Returns
        -------
        None
            The results are stored in the attributes listed under the class.

        Raises
        ------
        KeyError
            If the instrument is not in the table, or ``date`` is before its first
            calibration there.
        ValueError
            If ``water`` or ``o2`` is not one of the values above; if
            ``water='fit'`` is used without ``irr``, or together with ``emod``; or if
            ``srf_inputs=True`` and there are no SRFs.

        Warns
        -----
        UserWarning
            If there is neither a ``system_id`` with a ``date`` nor an ``srf_irr``,
            or if the water-vapour fit fails.  Linear interpolation is then used,
            everywhere or in the water bands respectively.
        """
        if water not in ('linear', 'fit', 'srf') or o2 not in ('linear', 'srf'):
            raise ValueError("water must be 'linear', 'fit' or 'srf'; o2 'linear' or 'srf'")
        self.pwv_fit, self.linear_regions = None, ()
        if system_id is not None and date is not None:
            self.srf_irr = srf_irr or srftable.srf_for(system_id, 'E', date, table)
            self.srf_rad = srf_rad or srftable.srf_for(system_id, 'Ld', date, table)
            self.method = method or srftable.method_for(system_id, date, table)
            self.scale_irr, self.scale_rad = scale_irr, scale_rad
            if self.method != 'linear':
                self.scale_irr = scale_irr or srftable.scale_for(system_id, 'E', date, table)
                self.scale_rad = scale_rad or srftable.scale_for(system_id, 'Ld', date, table)
        else:
            self.srf_irr, self.srf_rad = srf_irr, srf_rad
            self.scale_irr, self.scale_rad = scale_irr, scale_rad
            self.method = method or ('linear' if srf_irr is None else
                                     edinterp.choose_method(srf_irr, srf_rad))
            if srf_irr is None:
                warnings.warn('InterpolationWavSRF.setup: no system_id/date; falling back to '
                              'linear interpolation')
        if self.method != 'linear':
            from hypernet import emod as emodmod
            sza = float(np.nanmean(szas))
            if water == 'fit':
                if irr is None or emod is not None:
                    raise ValueError("water='fit' needs irr (and sets emod itself)")
                y = np.asarray(irr, dtype=float)
                self.pwv_fit = emodmod.fit_pwv(_first_col(irr_wavs), y if y.ndim == 1 else
                                               np.nanmean(y, axis=1), sza, self.srf_irr)
                if self.pwv_fit['ok']:
                    emod = emodmod.emod_for(sza, self.pwv_fit['pwv'], pwv_exact=True)
                else:
                    water = 'linear'
                    warnings.warn('InterpolationWavSRF.setup: water-vapour fit failed (%s); '
                                  'linear interpolation in the water bands'
                                  % ', '.join(self.pwv_fit['flags']))
            if emod is None:
                emod = emodmod.emod_for(sza, pwv_mm)
            self.linear_regions = ((edinterp.LINEAR_WATER if water == 'linear' else ()) +
                                   (edinterp.LINEAR_O2 if o2 == 'linear' else ()))
        self.emod = emod
        if self.srf_inputs and self.srf_irr is None:
            raise ValueError('srf_inputs=True needs SRFs (system_id/date or srf_irr/srf_rad)')

    def nominal_inputs(self):
        """The values of the four extra inputs used with ``srf_inputs=True``.

        Call :meth:`setup` first, with an instrument and date or with SRFs.

        Returns
        -------
        list of numpy.ndarray of float
            In the order of :data:`SRF_INPUT_NAMES`:

            - coefficients of the E width, shape (3,) for the table's SRFs, nm;
            - coefficients of the L width, shape (3,) likewise, nm;
            - ``[shift, stretch]`` of the E wavelengths, shape (2,), nm;
            - ``[shift, stretch]`` of the L wavelengths, shape (2,), nm.

            The width is a polynomial in ``(wav - lam_ref) / lam_scale``, constant
            term first (see :class:`hypernet.srf.SRFModel`).
        """
        return [np.asarray(self.srf_irr.coeffs, float), np.asarray(self.srf_rad.coeffs, float),
                _scale_vec(self.scale_irr), _scale_vec(self.scale_rad)]

    def meas_function(self, rad_wavs, irr_wavs, irr, *srf_args):
        """Put the irradiance on the L pixels.

        Call :meth:`setup` first.  ``punpy`` calls this function itself when it
        propagates uncertainties.

        Parameters
        ----------
        rad_wavs : array_like of float, shape (n_L,) or (n_L, n_scan)
            Wavelengths of the L pixels, nm, as the processor reports them (any
            correction is applied here).  If 2-D, the first column is used.
        irr_wavs : array_like of float, shape (n_E,) or (n_E, n_scan)
            Wavelengths of the E pixels, nm, strictly increasing.  If 2-D, the first
            column is used.
        irr : array_like of float, shape (n_E,) or (n_E, n_scan)
            Irradiance on the E pixels, in any unit.  A NaN affects only the L pixels
            next to it.
        *srf_args : array_like of float, optional
            Either nothing, or the four arrays of :meth:`nominal_inputs` in that
            order.  They replace the values from :meth:`setup`; ``punpy`` passes them
            when ``srf_inputs=True``.

        Returns
        -------
        numpy.ndarray of float, shape (n_L,) or (n_L, n_scan)
            Irradiance on the L pixels, in the unit of ``irr``.

        Raises
        ------
        ValueError
            If the shapes of ``irr`` and ``irr_wavs`` do not match or, with ``'srf'``
            or ``'ruddick2023'``, if the wavelengths are not finite or ``irr_wavs``
            does not increase.

        Notes
        -----
        L pixels outside the E grid are extrapolated linearly.  With ``'srf'`` and
        ``'ruddick2023'``, pixels whose SRF reaches beyond the model irradiance
        (380-1000 nm by default) are interpolated linearly.
        """
        wr, wi = _first_col(rad_wavs), _first_col(irr_wavs)
        irr = np.asarray(irr, dtype=float)
        if srf_args:
            cE, cL, sE, sL = (np.asarray(a, float).ravel() for a in srf_args)
        else:
            cE = cL = None
            sE, sL = _scale_vec(self.scale_irr), _scale_vec(self.scale_rad)
        wi_t = wi + sE[0] + sE[1] * (wi - LAM0) / HALF
        wr_t = wr + sL[0] + sL[1] * (wr - LAM0) / HALF
        if self.method == 'linear':
            return scipy.interpolate.interp1d(wi_t, irr, axis=0, fill_value='extrapolate')(wr_t)
        a = self._srf(self.srf_irr, cE)
        b = self._srf(self.srf_rad, cL)
        out = edinterp.interpolate_ed_to_l(wi_t, irr, wr_t, emod=self.emod, srf_irr=a,
                                           srf_rad=b, method=self.method)
        # linear outside the E grid and in the bands that stay linear
        share = edinterp.linear_share(wr, self.linear_regions)
        share[(wr_t < wi_t[0]) | (wr_t > wi_t[-1])] = 1.0
        k = share > 0
        if k.any():
            lin = scipy.interpolate.interp1d(wi_t, irr, axis=0, fill_value='extrapolate')(wr_t[k])
            s = share[k].reshape((-1,) + (1,) * (irr.ndim - 1))
            out[k] = np.where(s == 1.0, lin, s * lin + (1.0 - s) * out[k])
        return out

    @staticmethod
    def _srf(model, coeffs):
        """The SRF to convolve with, for given width coefficients.

        With unchanged coefficients it returns ``model`` itself, whose convolutions
        are cached.

        Parameters
        ----------
        model : hypernet.srf.SRFModel
            SRF from :meth:`setup`.
        coeffs : numpy.ndarray of float, shape (3,), or None
            Coefficients of the width, nm, for example one Monte Carlo draw.  None
            means those of ``model``.

        Returns
        -------
        hypernet.srf.SRFModel or hypernet.srf.ShapedFWHM
            ``model``, or an SRF of the same shape with the width given by
            ``coeffs``.
        """
        if coeffs is None or np.array_equal(coeffs, model.coeffs):
            return model
        shape, par = srfmod.srf_shape(model)
        return srfmod.ShapedFWHM(
            lambda lam: srfmod.fwhm_at(lam, coeffs, model.lam_ref, model.lam_scale), shape, par)

    @staticmethod
    def get_name():
        """The name by which the processor's configuration selects this class.

        Returns
        -------
        str
            ``'InterpolationWavSRF'``.
        """
        return 'InterpolationWavSRF'

    def get_argument_names(self):
        """The dataset variables that ``punpy`` passes to :meth:`meas_function`.

        Returns
        -------
        list of str
            ``['radiance_wavelength', 'wavelength', 'irradiance']``, followed by
            :data:`SRF_INPUT_NAMES` if ``srf_inputs=True``.
        """
        base = ['radiance_wavelength', 'wavelength', 'irradiance']
        return base + SRF_INPUT_NAMES if getattr(self, 'srf_inputs', False) else base


def add_srf_variables(ds_irr, mf):
    """Add the SRFs and wavelength scales, with uncertainties, to the irradiance.

    ``punpy`` takes its inputs from datasets, so with ``srf_inputs=True`` the four
    extra inputs must be in the irradiance dataset.  Call this after
    :meth:`InterpolationWavSRF.setup` and before the propagation.

    Parameters
    ----------
    ds_irr : xarray.Dataset
        The L1B irradiance dataset, with ``obsarray`` uncertainties.  It is not
        changed.
    mf : InterpolationWavSRF
        The object, built with ``srf_inputs=True`` and set up with an instrument
        and date, or with two SRFModels.

    Returns
    -------
    xarray.Dataset
        A copy of ``ds_irr`` with, for each name in :data:`SRF_INPUT_NAMES`:

        - ``<name>``: the values (float, nm), on the dimension ``srf_coeff`` (the
          two SRFs) or ``scale_param`` (the two wavelength scales);
        - ``u_rel_systematic_indep_<name>``: their 1-sigma uncertainties (float).
          They are absolute, in nm, despite the ``rel`` that the processor's naming
          requires;
        - ``err_corr_systematic_indep_<name>``: the correlation matrix of their
          errors (float).
    """
    ds = ds_irr.copy()
    covs = [mf.srf_irr.cov, mf.srf_rad.cov,
            edinterp._scale_cov(mf.scale_irr)[1], edinterp._scale_cov(mf.scale_rad)[1]]
    for name, val, cov in zip(SRF_INPUT_NAMES, mf.nominal_inputs(), covs):
        dim = 'srf_coeff' if name.startswith('srf') else 'scale_param'
        u, corr = edinterp._u_corr_from_cov(cov)
        cname = 'err_corr_systematic_indep_' + name
        ds[name] = ((dim,), val, {'units': 'nm'})
        ds[cname] = ((dim, dim + '_2'), corr)
        ds.unc[name]['u_rel_systematic_indep_' + name] = (
            (dim,), u, {'err_corr': [{'dim': dim, 'form': 'err_corr_matrix',
                                      'params': [cname], 'units': []}],
                        'pdf_shape': 'gaussian', 'units': 'nm'})
    return ds
