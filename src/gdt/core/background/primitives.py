# CONTAINS TECHNICAL DATA/COMPUTER SOFTWARE DELIVERED TO THE U.S. GOVERNMENT WITH UNLIMITED RIGHTS
#
# Contract No.: CA 80MSFC17M0022
# Contractor Name: Universities Space Research Association
# Contractor Address: 7178 Columbia Gateway Drive, Columbia, MD 21046
#
# Copyright 2017-2022 by Universities Space Research Association (USRA). All rights reserved.
#
# Developed by: William Cleveland and Adam Goldstein
#               Universities Space Research Association
#               Science and Technology Institute
#               https://sti.usra.edu
#
# Developed by: Daniel Kocevski
#               National Aeronautics and Space Administration (NASA)
#               Marshall Space Flight Center
#               Astrophysics Branch (ST-12)
#
# Licensed under the Apache License, Version 2.0 (the "License"); you may not use this file except
# in compliance with the License. You may obtain a copy of the License at
#
#    http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software distributed under the License
# is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or
# implied. See the License for the specific language governing permissions and limitations under the
# License.
#
import numpy as np
from gdt.core.data_primitives import ChannelBinAxis, ChannelBins, Ebounds, \
                                     EnergyBinAxis, EnergyBins, Gti, \
                                     TimeBinAxis, TimeChannelBins, \
                                     TimeEnergyBins, TimeRange, TimeBins

__all__ = ['BackgroundRates', 'BackgroundSpectrum', 'BackgroundChannelRates',
           'BackgroundChannelSpectrum']


class _BackgroundMixin:
    """Shared helpers for modeled background primitives
    """
    
    def rebin(self, *args, **kwargs):
        """Not implemented for modeled background primitives"""
        raise NotImplementedError(f'rebin is not implemented for ' \
                                  f'{self.__class__.__name__}')
    
    @staticmethod
    def _validate_rates(rates, rate_uncertainty, expected_shape=None, max_ndim=2):
        rates = np.asarray(rates, dtype=float)
        rate_uncertainty = np.asarray(rate_uncertainty, dtype=float)
        if rates.ndim == 0 or rates.ndim > max_ndim:
            raise TypeError(f'rates must be a {max_ndim}-dimensional array')
        if rate_uncertainty.shape != rates.shape:
            raise TypeError(f'rate_uncertainty must be the same shape as rates')
        if expected_shape is not None and rates.shape != expected_shape:
            rates = rates.reshape(expected_shape)
            rate_uncertainty = rate_uncertainty.reshape(expected_shape)
        return rates, rate_uncertainty
    

class _BackgroundSpectrumMixin(_BackgroundMixin):
    """Mixin for 1D modeled background spectra"""
    
    @classmethod
    def merge(cls, histos, **kwargs):
        """Not implemented for modeled background spectra."""
        raise NotImplementedError(f'rebin is not implemented for {cls.__name__}')
    
    def _init_1d_rates(self, rates, rate_uncertainty, axes, exposure, **kwargs):
        num_bins = len(axes[0])
        rates, rate_uncertainty = self._validate_rates(rates, rate_uncertainty,
                                                       expected_shape=(num_bins,),
                                                       max_ndim=1)
        if exposure is None:
            raise ValueError('exposure must be specified')
        exp_arr = np.asarray(exposure, dtype=float)
        if exp_arr.ndim == 0:
            exp_arr = np.full(num_bins, exp_arr, dtype=float)
        else:
            exp_arr = exp_arr.ravel()
        
        super().__init__(rates * exp_arr, axes=axes, exposure=exp_arr, 
                         count_uncerts=rate_uncertainty * exp_arr, **kwargs)


class _BackgroundRatesMixin(_BackgroundMixin):
    """Mixin for 2D temporal-spectral modeled background rates"""
    
    def _init_2d_rates(self, rates, rate_uncertainty, axes, exposure=None, **kwargs):
        shape = (len(axes[0]), len(axes[1]))
        rates, rate_uncertainty = self._validate_rates(rates, rate_uncertainty,
                                                       expected_shape=shape,
                                                       max_ndim=2)
        if exposure is None:
            exposure = axes[0].widths
        else:
            exposure = np.asarray(exposure, dtype=float).ravel()
        
        norm = self._compute_norm(axes, weights=exposure)
        super().__init__(rates * norm, axes=axes, exposure=exposure, 
                         count_uncerts=rate_uncertainty * norm, **kwargs)

    def _integrate_spectral(self, start=None, stop=None):
        """Integrate over the spectral axis (either channels or 
        energy-calibrated) and return a single-bin 2D background object
        """
        spec_lo = self._axes[1].range[0] if start is None else start
        spec_hi = self._axes[1].range[1] if stop is None else stop
        sliced = self.slice_axis(spec_lo, spec_hi, axis=1)
                
        spec_axis = sliced._axes[1]
        if len(spec_axis) == 0:
            raise ValueError(f'No bins found in range ({start}, {stop})')
        
        lc = sliced.integrate(axis=1)
        new_spec_axis = type(spec_axis)(np.array([spec_axis.lo_edges[0]]),
                                        np.array([spec_axis.hi_edges[-1]]),
                                        scale=spec_axis.scale)
        
        return type(self)(lc.counts[:, np.newaxis], 
                          axes=(lc._axes[0], new_spec_axis),
                          count_uncerts=lc.count_uncertainty[:, np.newaxis],
                          weights=lc.exposure,
                          quality=sliced._quality.copy(),
                          precalc_good_segments=(self._good_segments is not None)
        )


class BackgroundSpectrum(_BackgroundSpectrumMixin, EnergyBins):
    """A class defining an energy-calibrated modeled background spectrum.

    Parameters:
        rates (np.array): The array of background rates in each bin
        rate_uncertainty (np.array): The array of background rate uncertainties 
                                     in each bin
        lo_edges (np.array, optional): The low-value edges of the bins
        hi_edges (np.array, optional): The high-value edges of the bins
        exposure (np.array, optional): The exposure of each bin
        axes (:class:`EnergyBinAxis`, optional): The energy axis
    """
    def __init__(self, rates, rate_uncertainty=None, lo_edges=None, 
                 hi_edges=None, exposure=None, axes=None, **kwargs):
        
        if rate_uncertainty is None:
            super().__init__(rates, exposure=exposure, axes=axes, **kwargs)
            return
        
        if axes is None:
            if (lo_edges is None) or (hi_edges is None):
                raise ValueError('Must provide either (lo_edge, hi_edges)' \
                                 'or axes')
            axes = (EnergyBinAxis(lo_edges, hi_edges),)
        
        self._init_1d_rates(rates, rate_uncertainty, axes, exposure, **kwargs)


class BackgroundChannelSpectrum(_BackgroundSpectrumMixin, ChannelBins):
    """A class defining a modeled background spectrum without an energy 
    calibration

    Parameters:
        rates (np.array): The array of background rates in each bin
        rate_uncertainty (np.array): The array of background rate uncertainties 
                                     in each bin
        lo_edges (np.array, optional): The low-value edges of the bins
        hi_edges (np.array, optional): The high-value edges of the bins
        exposure (np.array, optional): The exposure of each bin
        axes (:class:`ChannelBinAxis`, optional): The energy axis
    """
    def __init__(self, rates, rate_uncertainty=None, chan_nums=None, 
                 exposure=None, axes=None, **kwargs):
        
        if rate_uncertainty is None:
            super().__init__(rates, exposure=exposure, axes=axes, **kwargs)
            return
        
        if axes is None:
            if chan_nums is None:
                raise ValueError('Must provide either chan_nums or axes')
            chans = np.asarray(chan_nums, dtype=int).ravel()
            axes = (ChannelBinAxis(chans, chans),)

        self._init_1d_rates(rates, rate_uncertainty, axes, exposure, **kwargs)


class BackgroundRates(_BackgroundRatesMixin, TimeEnergyBins):
    """Class containing an energy-calibrated modeled time-energy background

    Parameters:
        rates (np.array): The array of background rates in each bin
        rate_uncertainty (np.array): The array of background rate uncertainties 
                                     in each bin
        tstart (np.array): The low-value edges of the time bins
        tstop (np.array): The high-value edges of the time bins
        emin (np.array): The low-value edges of the energy bins
        emax (np.array): The high-value edges of the energy bins
        exposure (np.array, optional): The exposure of each bin    
        axes (2-tuple, optional): The axes (:class:`TimeBinAxis`, 
                                  :class:`EnergyBinAxis`)
    """
    _integrate_map = {0: BackgroundSpectrum, 1: TimeBins}
    
    def __init__(self, rates, rate_uncertainty=None, tstart=None, tstop=None, 
                 emin=None, emax=None, exposure=None, axes=None, **kwargs):
        
        if rate_uncertainty is None:
            super().__init__(rates, exposure=exposure, axes=axes, **kwargs)
            return
        
        if axes is None:
            if any(x is None for x in (tstart, tstop, emin, emax)):
                raise ValueError('Must provide either (tstart, tstop, emin, ' \
                                 'emax) or axes')
            axes = (TimeBinAxis(tstart, tstop), EnergyBinAxis(emin, emax))
        
        self._init_2d_rates(rates, rate_uncertainty, axes, exposure=exposure,
                            **kwargs)
    
    def integrate_energy(self, emin=None, emax=None):
        """Integrate the background model over the energy axis.
        
        Args:
            emin (int, optional): 
                The low end of the integration range. If not set, uses the 
                lowest energy edge.
            emax (int, optional): 
                The high end of the integration range. If not set, uses the 
                highest energy edge.
        
        Returns:           
            (:class:`BackgroundRates`)
        """
        return self._integrate_spectral(start=emin, stop=emax)
    
    def to_bak(self, time_range=None, **kwargs):
        """Integrate over the time axis and produce a BAK object.
        
        Args:
            time_range ((float, float) or :class:`TimeRange``, optional): 
                The time range to integrate over
            **kwargs: Options to pass to Bak.from_data()
        
        Returns:
            (:class:`~gdt.core.pha.Bak`)
        """
        from gdt.core.pha import Bak

        if time_range is None:
            time_range = self.time_range
        elif isinstance(time_range, TimeRange):
            time_range = time_range.as_tuple()
            
        back_spec = self.integrate_time(*time_range)
        gti = Gti.from_list([time_range])
        
        return Bak.from_data(back_spec, gti=gti, **kwargs)

    @classmethod
    def sum_time(cls, bkgds):
        """Sum multiple BackgroundRates together if they have the same time 
        range.  Example use would be summing two backgrounds from two detectors.
        
        Args:
            bkgds (list of :class:`BackgroundRates`):
                A list containing the BackgroundRates to be summed
        
        Returns:
            (:class:`BackgroundRates`)
        """
        if len(bkgds) == 1:
            return bkgds[0]
        
        ref = bkgds[0]
        if any(bkgd.shape != ref.shape for bkgd in bkgds[1:]):
            raise ValueError('All backgrounds must have the same shape')
        
        rates = np.add.reduce([bkgd.rates for bkgd in bkgds])
        rate_uncert = np.sqrt(np.add.reduce([np.square(bkgd.rate_uncertainty) \
                                             for bkgd in bkgds]))
                    
        ebounds = Ebounds.from_bounds(ref.emin, ref.emax)
        for bkgd in bkgds[1:]:
            eb = Ebounds.from_bounds(bkgd.emin, bkgd.emax)
            ebounds = Ebounds.merge(ebounds, eb)
        
        # averaged exposure, sampling times
        time_axis = TimeBinAxis(np.mean([bkgd.tstart for bkgd in bkgds], axis=0),
                                np.mean([bkgd.tstop for bkgd in bkgds], axis=0))
        exposure = np.mean([bkgd.exposure for bkgd in bkgds], axis=0)
        
        energy_axis = EnergyBinAxis.from_intervals(ebounds)
        
        return cls(rates, rate_uncert, axes=(time_axis, energy_axis), 
                   exposure=exposure, 
                   precalc_good_segments=(ref._good_segments is not None))


class BackgroundChannelRates(_BackgroundRatesMixin, TimeChannelBins):
    """Class containing the background rate data for non-energy calibrated data.

    Parameters:
        rates (np.array): The array of background rates in each bin
        rate_uncertainty (np.array): The array of background rate uncertainties 
                                     in each bin
        tstart (np.array): The low-value edges of the time bins
        tstop (np.array): The high-value edges of the time bins
        chan_nums (np.array): The channel numbers in ascending order
        exposure (np.array, optional): The exposure of each bin    
        axes (2-tuple, optional): The axes (:class:`TimeBinAxis`, 
                                  :class:`ChannelBinAxis`)
    """
    _integrate_map = {0: BackgroundChannelSpectrum, 1: TimeBins}
    
    def __init__(self, rates, rate_uncertainty=None, tstart=None, tstop=None, 
                 chan_nums=None, exposure=None, axes=None, **kwargs):
        
        if rate_uncertainty is None:
            super().__init__(rates, exposure=exposure, axes=axes, **kwargs)
            return
        
        if axes is None:
            if any(x is None for x in (tstart, tstop, chan_nums)):
                raise ValueError('Must provide either (tstart, tstop, ' \
                                 'chan_nums) or axes')
            chans = np.asarray(chan_nums, dtype=int).ravel()
            axes = (TimeBinAxis(tstart, tstop), ChannelBinAxis(chans, chans))
        
        self._init_2d_rates(rates, rate_uncertainty, axes, exposure=exposure,
                            **kwargs)

    def apply_ebounds(self, ebounds):
        """Apply an energy bounds calibration and return a BackgroundRates 
        object.
        
        Args:
            ebounds (:class:`Ebounds`): The energy bounds. Must match the number
                                        of channels as this object.
        
        Returns:
            (:class:`BackgroundRates`)
        """
        te = super().apply_ebounds(ebounds)
        return BackgroundRates(te.counts, axes=te._axes, 
                               count_uncerts=te.count_uncertainty, 
                               weights=te.exposure, quality=te.quality,
                               precalc_good_segments=(self._good_segments is not None))

    def integrate_channels(self, chan_min=None, chan_max=None):
        """Integrate the background model over the energy channels.
        
        Args:
            chan_min (int, optional): 
                The low end of the integration range. If not set, uses the 
                lowest energy channel
            chan_max (int, optional): 
                The high end of the integration range. If not set, uses the 
                highest energy channel
        
        Returns:           
            (:class:`BackgroundChannelRates`)
        """
        return self._integrate_spectral(start=chan_min, stop=chan_max)

    def to_bak(self, time_range=None, **kwargs):
        """Not implemented for BackgroundChannelRates"""
        raise NotImplementedError("No Energy Calibration")

    @classmethod
    def sum_time(cls, bkgds):
        """Sum multiple BackgroundChannelRates together if they have the same time 
        range.  Example use would be summing two backgrounds from two detectors.
        
        Args:
            bkgds (list of :class:`BackgroundChannelRates`):
                A list containing the BackgroundChannelRates to be summed
        
        Returns:
            (:class:`BackgroundChannelRates`)
        """
        if len(bkgds) == 1:
            return bkgds[0]
        
        ref = bkgds[0]
        if any(bkgd.shape != ref.shape for bkgd in bkgds[1:]):
            raise ValueError('All backgrounds must have the same shape')
        
        rates = np.add.reduce([bkgd.rates for bkgd in bkgds])
        rate_uncert = np.sqrt(np.add.reduce([np.square(bkgd.rate_uncertainty) \
                                             for bkgd in bkgds]))
        
        chan_axis = ChannelBinAxis(
            np.min([bkgd._axes[1].lo_edges for bkgd in bkgds], axis=0),
            np.min([bkgd._axes[1].hi_edges for bkgd in bkgds], axis=0)
        )
        
        # averaged exposure, sampling times
        time_axis = TimeBinAxis(np.mean([bkgd.tstart for bkgd in bkgds], axis=0),
                                np.mean([bkgd.tstop for bkgd in bkgds], axis=0))
        exposure = np.mean([bkgd.exposure for bkgd in bkgds], axis=0)

        return cls(rates, rate_uncert, axes=(time_axis, chan_axis), 
                   exposure=exposure, 
                   precalc_good_segments=(ref._good_segments is not None))    
