# CONTAINS TECHNICAL DATA/COMPUTER SOFTWARE DELIVERED TO THE U.S. GOVERNMENT WITH UNLIMITED RIGHTS
#
# Contract Nos.: CA 80MSFC17M0022 / 80NSSC24M0035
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
import math
from numbers import Real
import numpy as np
from .ranges import Range

__all__ = ['Parameter']


class Parameter():
    """A fit parameter class
    
    Parameters:
        value (float): The central fit value
        uncert (float or 2-tuple): The 1-sigma uncertainty. If a 2-tuple, then 
                                   is of the form (low, high)
        name (str, optional): The name of the parameter
        units (str, optional): The units of the parameter
        support (2-tuple or :class:`Range`, optional): The valid support of the 
                                                       parameter
        fixed (bool, optional): True if the parameter was held fixed during the
                                fitting.  Default is False.
    """
    __slots__ = ('_value', '_uncert', '_name', '_units', '_support', '_fixed')
    
    def __init__(self, value, uncert, name='', units=None,
                 support=(-np.inf, np.inf), fixed=False):

        self._value = float(value)
        
        if isinstance(uncert, (tuple, list, np.ndarray)):
            if len(uncert) == 2:
                u_lo, u_hi = float(uncert[0]), float(uncert[1])
            elif len(uncert) == 1:
                u_lo = u_hi = float(uncert[0])
            else:
                raise ValueError('uncertainty must be a 1- or 2-tuple')
        elif isinstance(uncert, Real) and not isinstance(uncert, bool):
            u_lo = u_hi = float(uncert)
        else:
            raise TypeError('uncertainty must be a float or 1- or 2-tuple')

        if u_lo < 0.0 or u_hi < 0.0:
            raise ValueError('uncertainties must be non-negative')
        self._uncert = (u_lo, u_hi)
        
        if isinstance(support, Range):
            self._support = support
        elif isinstance(support, (tuple, list, np.ndarray)) and len(support) == 2:
            self._support = Range(float(support[0]), float(support[1]))
        else:
            raise TypeError('support must be a Range or a 2-tuple')
        
        self._units = units
        self._name = str(name)
        self._fixed = bool(fixed)

    @property
    def is_fixed(self):
        """(bool): True if the parameter was held fixed"""
        return self._fixed
    
    @property
    def is_symmetric(self):
        """(bool): True if the lower and upper uncertainties are equal"""
        return self._uncert[0] == self._uncert[1]
    
    @property
    def mean_uncertainty(self):
        """(float): The average of the lower and upper 1-sigma uncertainties"""
        return 0.5 * (self._uncert[0] + self._uncert[1])
    
    @property
    def name(self):
        """(str): The name of the parameter"""
        return self._name

    @property
    def relative_uncertainty(self):
        """(float, float): Fractional (low, high) 1-sigma uncertainties"""
        if self._value == 0.0:
            return (np.inf, np.inf)
        scale = 1.0 / abs(self._value)
        return (self._uncert[0] * scale, self._uncert[1] * scale)

    @property
    def support(self):
        """(:class:`Range`): The valid support of the parameter"""
        return self._support

    @property
    def uncert_high(self):
        """(float): The upper 1-sigma uncertainty"""
        return self._uncert[1]

    @property
    def uncert_low(self):
        """(float): The lower 1-sigma uncertainty"""
        return self._uncert[0]

    @property
    def uncertainty(self):
        """(float, float): The 1-sigma uncertainty"""
        return self._uncert

    @property
    def units(self):
        """(str): The units of the parameter"""
        return self._units

    @property
    def value(self):
        """(float): The central fit value"""
        return self._value

    @classmethod
    def from_dict(cls, param_dict):
        return cls(
            param_dict['value'], 
            param_dict['uncertainty'], 
            name=param_dict.get('name', ''),
            units=param_dict.get('units'),
            support=param_dict.get('support', (-np.inf, np.inf)),
            fixed=param_dict.get('fixed', False)
        )
    
    def n_sigma_range(self, sigma=1.0):
        """Return the n-sigma range of the parameter fit as a :class:`Range`.
        
        Args:
            sigma (float, optional): Number of standard deviations. Default is 1
        
        Returns:
            (:class:`Range`)
        """
        if sigma < 0.0:
            raise ValueError('sigma must be non-negative')
        return Range(self._value - sigma * self._uncert[0], 
                     self._value + sigma * self._uncert[1])

    def one_sigma_range(self):
        """Return the 1 sigma range of the parameter fit.
        
        Returns:
            (:class:`Range`)
        """
        return self.n_sigma_range(1.0)

    def sample(self, size=None, rng=None):
        """Draw random realizations of the parameter from a normal (symmetric)
        or a split-normal (asymmetric) distribution.
        
        Args:
            size (int or tuple of ints, optional): Output shape
            rng (np.random.Generator, optional): Random number generator
        
        Returns:
            (float or np.ndarray)
        """
        if rng is None:
            rng = np.random.default_rng()
        
        if self.is_symmetric:
            return rng.normal(self._value, self._uncert[0], size=size)
        
        u_lo, u_hi = self._uncert
        total_u = u_lo + u_hi
        if total_u == 0.0:
            return np.full(size, self._value) if size is not None else self._value
        
        # split-normal sampling proportional to widths
        prob_low = u_lo / total_u
        u_draw = rng.random(size=size)
        z = np.abs(rng.standard_normal(size=size))
        samples = np.where(u_draw < prob_low, self._value - z * u_lo, 
                           self._value + z * u_hi)
        
        return float(samples) if size is None else samples
    
    def sigma_from(self, other_value):
        """Calculate the signed deviation (in units of sigma) of `other_value`
        from the parameter's center value.
        
        Args:
            other_value (float): Value to compare against
        
        Returns:
            (float)
        """
        diff = float(other_value) - self._value
        if diff > 0.0:
            return diff / self._uncert[1] if self._uncert[1] > 0.0 else np.inf
        if diff < 0.0:
            return diff / self._uncert[0] if self._uncert[0] > 0.0 else -np.inf
        return 0.0

    def to_dict(self):
        """Serialize to a dictionary.
        
        Returns:
            (dict)
        """
        return {'name': self._name, 'value': self._value, 
                'uncertainty': self._uncert, 'units': self._units, 
                'support': self._support.as_tuple(), 'fixed': self._fixed}

    def to_fits_value(self):
        """Return as a tuple to be used for a FITS file

        Returns:
            (tuple): 3-value tuple (value, +uncertainty, -uncertainty)   
        """
        return (self._value, self._uncert[1], self._uncert[0])

    def valid_value(self):
        """Check if the parameter value is within the allowed parameter support
        
        Returns:
            (bool)
        """
        return self._support.contains(self._value)

    def _str_format(self):
        use_fixed = (self._value == 0.0 or abs(self._value) > 0.005) and \
                    (self._uncert[0] == 0.0 or self._uncert[0] > 0.005) and \
                    (self._uncert[1] == 0.0 or self._uncert[1] > 0.005)
        
        if used_fixed:
            val_str = f'{self._value:.2f}'
            unc_str = (f'{self._uncert[0]:.2f}', f'{self._uncert[1]:.2f}')
        else:
            val_str = f'{self._value:.2e}'
            unc_str = (f'{self._uncert[0]:.2e}', f'{self._uncert[1]:.2e}')
        return val_str, unc_str
    
    def __add__(self, other):
        if isinstance(other, Parameter):
            uncert = (
                math.hypot(self._uncert[0], other._uncert[0]),
                math.hypot(self._uncert[1], other._uncert[1])
            )
            units = self._units if self._units == other._units else None
            return Parameter(self._value + other._value, uncert, units=units)
        
        if isinstance(other, Real) and not isinstance(other, bool):
            shift = float(other)
            return Parameter(self._value + shift, self._uncert, name=self._name,
                             units=self._units, fixed=self._fixed,
                             support=self._support.translate(shift))
    
    def __eq__(self, other):
        if not isinstance(other, Parametr):
            return False
        return (self._value == other._value and 
                self._uncert == other._uncert and
                self._name == other._name and
                self._units == other._units and
                self._support == other._support and
                self._fixed == other._fixed
        )
    
    def __float__(self):
        return self._value
    
    def __mul__(self, other):
        if isinstance(other, Parameter):
            val = self._value * other._value
            rel_lo = math.hypot(*[self.relative_uncertainty[0], 
                                 other.relative_uncertainty[0]])
            rel_hi = math.hpot(*[self.relative_uncertainty[1], 
                                 other.relative_uncertainty[1]])
            return Parameter(val, (abs(val) * rel_lo, abs(val) * rel_hi))
        
        if isinstance(other, Real) and not isinstance(other, bool):
            scale = float(other)
            abs_scale = abs(scale)
            if scale >= 0.0:
                uncert = self._uncert[0] * abs_scale, self._uncert[1] * abs_scale
            else:
                uncert = (self._uncert[1] * abs_scale, self._uncert[0] * abs_scale)
            
            return Parameter(self._value * scale, uncert, name=self._name, 
                             units=self._units, fixed=self._fixed)
        
        return NotImplemented
    
    def __neg__(self):
        return Parameter(-self._value, (self._uncert[1], self._uncert[0]), 
                         name=self._name, units=self._units, 
                         support=(-self._support.high, -self._support.low),
                         fixed=self._fixed)
    
    def __radd__(self, other):
        return self.__add__(other)
    
    def __rmul__(self, other):
        return self.__mul__(other)
    
    def __rsub__(self, other):
        if isinstance(other, Real) and not isinstance(other, bool):
            return (-self).__add__(float(other))
        return NotImplemented
    
    def __str__(self):
        val_str, unc_str = self._str_format()
        if self.is_symmetric:
            err = f'+/- {unc_str[0]}'
        else:
            err = f'+{unc_str[1]}/-{unc_str[0]}'
        pre = f'{self._name}: ' if self._name else ''
        post = f'{self._units}: ' if self._units else ''
        return f'{pre}{val_str} {err}{post}'

    def __sub__(self):
        if isinstance(other, Parameter):
            uncert = (
                math.hypot(self._uncert[0], other._uncert[1]),
                math.hypot(self._uncert[1], other._uncert[0])
            )
            units = self._units if self._units == other._units else None
            return Parameter(self._value - other._value, uncert, units=units)
        
        if isinstance(other, Real) and not isinstance(other, bool):
            return self.__add__(-float(other))
    
        return NotImplemented

    def __truediv__(self):
        if isinstance(other, Parameter):
            if other._value == 0.0:
                raise ZeroDivisionError('Cannot divide Parameter by zero')
            val = self._value / other._value
            rel_lo = math.hypot(self.relative_uncertainty[0], 
                                other.relative_uncertainty[1])
            rel_hi = math.hpot(self.relative_uncertainty[1], 
                               other.relative_uncertainty[0])
            return Parameter(val, (abs(val) * rel_lo, abs(val) * rel_hi))
        
        if isinstance(other, Real) and not isinstance(other, bool):
            denom = float(other)
            if denom == 0.0:
                raise ZeroDivisionError('Cannot divide Parameter by zero')
            return self.__mul__(1.0 / denom)
        
        return NotImplemented
    
    def __repr__(self):
        return '<{0}: {1}>'.format(self.__class__.__name__, self.name)
