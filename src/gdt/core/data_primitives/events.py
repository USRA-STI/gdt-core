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
import copy
import numpy as np
from .bins import Bins, ChannelBins, EnergyBins, TimeBins, TimeChannelBins, \
                  TimeEnergyBins
from .intervals import Ebounds, Intervals, Gti
from .ranges import TimeRange

__all__ = ['EventList', 'ChannelEventList', 'EnergyEventList', 
           'PixelChannelEventList', 'PixelEnergyEventList', 
           'SkyChannelEventList', 'SkyEnergyEventList']


class BaseEventList:
    """Base class for time-tagged event lists.

    Subclasses can extend `_fields` with additional `(name, dtype)` pairs and
    `_meta_attrs` with metadata attribute names to preserve across operations.

    Parameters:
        times (np.array, optional): The array of event times
        events (np.ndarray, optional): A structured array of events
        **columns: Additional field arrays matching `_fields`
    """
    _fields = (('TIME', float), )
    _meta_attrs = ()

    def __init__(self, times=None, events=None, **columns):
        
        # initialized with a pre-built numpy array of times and associated 
        # properties
        if events is not None:
            self._events = np.asarray(events)
            return
        
        # initialized with an array of times and separate property columns
        if times is not None:
            columns['TIME'] = times
        
        if not columns or columns.get('TIME') is None:
            self._events = np.empty(0, dtype=list(self._fields))
            return
        
        cols = {}
        num_events = None
        for field_name, field_dtype in self._fields:
            val = columns.get(field_name)
            if val is None:
                val = columns.get(field_name.lower())
            if val is None:
                raise ValueError(f'Missing event column: {field_name}')
            
            arr = np.asarray(val, dtype=field_dtype).ravel()
            if num_events is None:
                num_events = arr.size
            elif arr.size != num_events:
                raise ValueError('All event columns must have the same length')
            cols[field_name] = arr
        
        dtype = [(name, cols[name].dtype.type) for name, _ in self._fields]
        self._events = np.empty(num_events, dtype=dtype)
        for name, arr in cols.items():
            self._events[name] = arr

    @property
    def events(self):
        """(np.ndarray): The structured event array"""
        return self._events        
    
    @property
    def fields(self):
        """(tuple of str): The column names of the event list"""        
        return self._events.dtype.names
    
    @property
    def is_time_sorted(self):
        """(bool): True if event times are sorted in ascending order."""
        if self.size <= 1:
            return True
        return bool((self.times[:-1] <= self.times[1:]).all())
    
    @property
    def size(self):
        """(int): The number of events in the list"""
        return self._events.size

    @property
    def times(self):
        """(np.array): The event times"""
        return self._events['TIME']

    @property
    def time_range(self):
        """(float, float): The range of times in the event list"""
        if self.size > 0:
            return float(self.times.min()), float(self.times.max())

    def filter_gti(self, gti):
        """Filter the event list using a Gti object.
        
        Args:
            gti (:class:`Gti`): Good Time Intervals used to filter the event list
        
        Returns:
            (:class:`BaseEventList`)
        """
        if not isinstance(gti, Intervals):
            raise TypeError('gti must be an Intervals or Gti object')
        
        if self.size == 0 or len(gti) == 0:
            return self._from_events(self._events[:0])
        
        lo_edges = np.asarray(gti.low_edges())
        hi_edges = np.asarray(gti.high_edges())
        
        idx = np.searchsorted(hi_edges, self.times, side='left')
        valid = idx < lo_edges.size
        
        mask = np.zeros(self.size, dtype=bool)
        valid_idx = np.flatnonzero(valid)
        mask[valid_idx] = self.times[valid_idx] >= lo_edges[idx[valid_idx]]
        
        return self._from_events(self._events[mask])

    def get_exposure(self, time_ranges=None, event_deadtime=0.0, 
                     overflow_deadtime=0.0):
        """Calculate the total exposure, in seconds, of a time range or time 
        ranges of data.
        
        Args:
            time_ranges (TimeRange or Intervals or [(float, float), ...], optional): 
                The time range or time ranges over which to calculate the 
                exposure. If omitted, calculates the total exposure of the data.
            event_deadtime (float, optional): The deadtime per event in seconds. 
                                              Default is 0.
            overflow_deadtime (float, optional): 
                The deadtime per event in the overflow channel in seconds. 
                Default is 0.
        
        Returns:
            (float)
        """
        # empty event list
        if self.size == 0:
            return 0.0
        
        # use full range
        if time_ranges is None:
            time_ranges = [self.time_range]
        elif isinstance(time_ranges, TimeRange):
            time_ranges = [list(time_ranges.as_tuple())]
        elif isinstance(time_ranges, Intervals):
            time_ranges = time_ranges.as_list()
        else:
            try:
                iter(time_ranges[0])
            except TypeError:
                time_ranges = [time_ranges]
        
        exposure = 0.0
        for trange in time_ranges:
            tstart, tstop = self._assert_range(trange)
            mask = (self.times >= tstart) & (self.times <= tstop)
            deadtime = self._compute_deadtime(mask,
                                              event_deadtime=event_deadtime,
                                              overflow_deadtime=overflow_deadtime
            )
            exposure += (tstop - tstart) - deadtime
        
        return exposure

    @classmethod
    def merge(cls, eventlists, sort=False, force_unique=True):
        """Merge multiple event lists of the same type together in time.
        
        Args:
            eventlist (list of :class:`BaseEventList`): 
                A list containing the event lists to be merged
            sort (bool, optional): 
                If True, sorts by time after the merge. Default is False.
            force_unique (bool, optional): 
                If True, force all events to be unique via brute force sorting. 
                If False, the event lists will only be checked and masked for 
                overlapping time ranges. Events can potentially be lost if the 
                merged event lists contain overlapping times (but not necessarily 
                duplicate events), however this method is much faster.  
                Default is True.
        
        Returns:
            (:class:`BaseEventList`)
        """
        for ev in eventlists:
            if not isinstance(ev, cls):
                raise TypeError(f'All objects must be instances of {cls.__name__}')
        
        # empty lists
        non_empty = [ev for ev in eventlists if ev.size > 0]
        if not non_empty:
            ref = eventlists[0] if eventlists else cls()
            return ref._from_events(np.empty(0, dtype=list(cls._fields)))
        
        # sort event lists by minimum time
        order = np.argsort([ev.times.min() for ev in non_empty])
        sorted_lists = [non_empty[i] for i in order]
        
        chunks = []
        max_time = -np.inf
        for ev in sorted_lists:
            if not force_unique and chunks:
                mask = ev.times > max_time
                chunk = ev._events[mask]
            else:
                chunk = ev._events
            if chunk.size > 0:
                chunks.append(chunk)
                max_time = max(max_time, float(chunk['TIME'].max()))
        
        merged_events = np.concatenate(chunks) \
                        if chunks else np.empty(0, dtype=list(cls._fields))
        
        if force_unique and merged_events.size > 0:
            _, uidx = np.unique(merged_events['TIME'], return_index=True)
            merged_events = merged_events[uidx]
        
        # use metadata from the first event list that has metadata
        obj = cls(events=merged_events)
        for attr in cls._meta_attrs:
            for ev in eventlists:
                val = getattr(ev, attr, None)
                if val is not None:
                    setattr(obj, attr, copy.deepcopy(val))
                    break
        
        if sort and not force_unique:
            obj.sort_time()
        
        return obj

    def slice_by_field(self, field, lo=None, hi=None, inclusive=True):
        """Slice the event list based on any column name.
        
        Args:
            field (str): The column name (e.g., 'TIME', 'PHA')
            lo (float, optional): Lower bound
            hi (float, optional): Upper bound
            inclusive (bool, optional): Include boundaries. Default is True.
        
        Returns:
            (:class:`BaseEventList`)
        """
        col = self._events[field]
        mask = np.ones(self.size, dtype=bool)
        if lo is not None:
            mask &= (col >= lo) if inclusive else (col > lo)
        if hi is not None:
            mask &= (col <= hi) if inclusive else (col < hi)
        
        return self._from_events(self._events[mask])

    def sort(self, field='TIME', ascending=True):
        """In-place sort by and field name
        
        Args:
            field (str): The name of the field to sort over
            ascending (bool, optional): Default is True, which sorts in 
                                        ascending order
        """
        idx = np.argsort(self._events[field], kind='mergesort')
        if not ascending:
            idx = idx[::-1]
        self._events = self._events[idx]
    
    def sort_time(self):
        """In-place sort by time.
        """
        self.sort('TIME')

    def time_slice(self, tstart=None, tstop=None):
        """Perform a slice in time of the event list and return a new instance.
        
        Args:
            tstart (float, optional): The start of the time slice
            tstop (float, optional): The end of the time slice
        
        Returns:        
            (:class:`BaseEventList`)
        """
        return self.slice_by_field('TIME', lo=tstart, hi=tstop, inclusive=True)

    @staticmethod
    def _assert_range(valrange):
        if valrange[0] > valrange[1]:
            raise ValueError('Range must be in increasing order: (lo, hi)')
        return valrange
    
    def _compute_deadtime(self, mask, event_deadtime=0.0, overflow_deadtime=0.0):
        """Hook for calculating deadtime using a boolean mask of events
        """
        return int(mask.sum()) * event_deadtime
    
    def _from_events(self, events_arr):
        """Construct a new instance while preserving metadata attributes"""
        obj = type(self)(events=events_arr)
        for attr in self._meta_attrs:
            setattr(obj, attr, copy.deepcopy(getattr(self, attr, None)))
        return obj

    def _reproject_to_class(self, target_cls, events_slice=None):
        """Reproject the current event list into a lower dimensional event 
        list class"""
        
        source = self._events if events_slice is None else events_slice
        new_events = np.empty(source.size, dtype=list(target_cls._fields))
        for name, _ in target_cls._fields:
            new_events[name] = source[name]
        
        obj = target_cls(events=new_events)
        for attr in target_cls._meta_attrs:
            if hasattr(self, attr):
                setattr(obj, attr, copy.deepcopy(getattr(self, attr, None)))
        
        return obj
    
    def __add__(self, other):
        return self.merge([self, other])
    
    def __getitem__(self, s):
        if isinstance(s, str):
            return self._events[s]
        if isinstance(s, (int, np.integer)):
            return self._events[s]
        return self._from_events(self._events[s])
    
    def __iter__(self):
        return iter(self._events)

    def __len__(self):
        return self._events.size

    def __repr__(self):  # pragma: no cover
        return f'<{self.__class__.__name__}: {self.size} events; ' \
               f'time_range {self.time_range}>'

    
class ChannelEventList(BaseEventList):
    """Event list containing event times and discrete energy channels (PHA), 
    with an optional Ebounds energy calibration.
    
    Parameters:
        times (np.array, optional): The array of event times
        channels (np.array, optional): The corresponding array of energy channels
        ebounds (:class:`Ebounds`, optional): The energy bounds mapped to channels
        events (np.ndarray, optional): A structured array of events
    """
    _fields = (('TIME', float), ('PHA', int))
    _meta_attrs = ('_ebounds', )
    
    def __init__(self, times=None, channels=None, ebounds=None, events=None, 
                 **kwargs):
        if ebounds is not None and not isinstance(ebounds, Ebounds):
            raise TypeError('ebounds must be of type Ebounds')
        self._ebounds = ebounds
        
        super().__init__(times=times, PHA=channels, events=events, **kwargs)
    
    @property
    def channel_range(self):
        """(int, int): The range of the channels in the list"""
        if self.size > 0:
            return int(self.channels.min()), int(self.channels.max())

    @property
    def channels(self):
        """(np.array): The PHA channel array"""
        return self._events['PHA']

    @property
    def ebounds(self):
        """(:class:`Ebounds`): The energy bounds of the energy channels.
                               This property can be set.
        """
        return self._ebounds

    @ebounds.setter
    def ebounds(self, val):
        if val is not None and not isinstance(val, Ebounds):
            raise TypeError('ebounds must be an Ebounds object')
        self._ebounds = val

    @property
    def emax(self):
        """(float): The maximum energy"""
        if self._ebounds is not None:
            return self._ebounds.range[1]
        return None

    @property
    def emin(self):
        """(float): The minimum energy"""
        if self._ebounds is not None:
            return self._ebounds.range[0]
        return None

    @property
    def energy_range(self):
        """(float, float): The energy range of the channels"""
        if self.size > 0 and self._ebounds is not None:
            chan_min, chan_max = self.channel_range
            return (self._ebounds[chan_min].emin, self._ebounds[chan_max].emax)

    @property
    def num_chans(self):
        """(int): The number of energy channels. 
        Note that not all channels will necessarily have events, especially if a 
        slice is made over energy."""
        if self._ebounds is not None:
            return self._ebounds.num_intervals
        
        if self.size > 0:
            return int(self.channels.max() - self.channels.min()) + 1
    
    def bin(self, method, *args, tstart=None, tstop=None, event_deadtime=0.0,
            overflow_deadtime=0.0, **kwargs):
        """Bin the event list in time given a binning function and return a
        a 2D :class:`TimeEnergyBins` (if ebounds is set) or 
        :class:`TimeChannelBins` object.
         
        The binning function should take as input an array of times as well
        as a tstart and tstop keywords for partial list binning.  Additional 
        arguments and keyword arguments specific to the function are allowed.
        The function should return an array of time edges for the bins, such
        that, for `n` bins, there are `n` + 1 edges.
        
        Args:
            method (<function>): A binning function
            *args: Arguments to be passed to the binning function
            tstart (float, optional): 
                If set, defines the start time of the event list to be binned, 
                otherwise binning will begin at the time of the first event.
            tstop (float, optional): 
                If set, defines the end time of the event list to be binned, 
                otherwise binning will end at the time of the last event.
            event_deadtime (float, optional): The deadtime per event in seconds. 
                                              Default is 0.
            overflow_deadtime (float, optional): 
                The deadtime per event in the overflow channel in seconds. 
                Default is 0.
            **kwargs: Options to be passed to the binning function
        
        Returns:
            (:class:`TimeEnergyBins` or :class:`TimeChannelBins`)
        """
        if tstart is None:
            tstart = self.time_range[0]
        if tstop is None:
            tstop = self.time_range[1]
        
        mask = (self.times >= tstart) & (self.times <= tstop)
        bin_times = self.times[mask]
        kwargs['tstart'] = tstart
        kwargs['tstop'] = tstop
        
        time_edges = method(bin_times, *args, **kwargs)
        if self._ebounds is not None:
            chan_list = np.arange(self._ebounds.num_intervals + 1)
        else:
            chan_list = np.arange(self.channel_range[1] + 2)
        
        counts = np.histogram2d(bin_times, self.channels[mask], 
                                [time_edges, chan_list])[0]
        lo_edges = time_edges[:-1]
        hi_edges = time_edges[1:]
        overflow_counts = counts[:, -1]
        deadtime = (counts.sum(axis=1) * event_deadtime \
                    + overflow_counts * (overflow_deadtime - event_deadtime))
        exposure = (hi_edges - lo_edges) - deadtime
        
        if self._ebounds is None:
            return TimeChannelBins(counts, lo_edges, hi_edges, exposure, 
                                   chan_list[:-1])
        
        return TimeEnergyBins(counts, lo_edges, hi_edges, exposure, 
                              self._ebounds.low_edges(), 
                              self._ebounds.high_edges())
        
    def channel_slice(self, chanlo, chanhi):
        """Perform a slice in energy channels of the EventList and return a 
        new EventList
        
        Args:
            chanlo (int): The start of the channel slice
            chanhi (int): The end of the channel slice
        
        Returns:        
            (:class:`ChannelEventList`)
        """
        return self.slice_by_field('PHA', lo=chanlo, hi=chanhi, inclusive=True)

    def count_spectrum(self, time_ranges=None, **kwargs):
        """Extract a count spectrum from the ChannelEventList or for a segment 
        of the ChannelEventList. If the ebounds energy calibration is set, 
        returns an :class:`EnergyBins` object, otherwise returns a 
        :class:`ChannelBins` object.
        
        Args:
            time_ranges (TimeRange or Intervals or [(float, float), ...], optional): 
                The time range or time ranges over which to calculate the 
                exposure. If omitted, calculates the total exposure of the data.
            event_deadtime (float, optional): The deadtime per event in seconds. 
                                              Default is 0.
            overflow_deadtime (float, optional): 
                The deadtime per event in the overflow channel in seconds. 
                Default is 0.
        
        Returns:        
            (:class:`EnergyBins` or :class:`ChannelBins`)
        """
        if self._ebounds is not None:
            chan_list = np.arange(self._ebounds.num_intervals + 1)
        else:
            chan_list = np.arange(self.channel_range[1] + 2)
        
        if time_ranges is not None:
            if isinstance(time_ranges, TimeRange):
                gti = Gti(time_ranges)
            elif isinstance(time_ranges, Intervals):
                gti = time_ranges
            else:
                try:
                    iter(time_ranges[0])
                    gti = Intervals.from_list(time_ranges)
                except TypeError:
                    gti = Intervals.from_list([time_ranges])
            sliced = self.filter_gti(gti)
            chans = sliced.channels
        else:
            chans = self.channels
        
        counts = np.histogram(chans, bins=chan_list)[0]
        exposure = self.get_exposure(time_ranges=time_ranges, **kwargs)
        
        if self.ebounds is None:
            return ChannelBins(counts, chan_list[:-1], chan_list[:-1], exposure)
            
        return EnergyBins(counts, self._ebounds.low_edges(),
                          self._ebounds.high_edges(), exposure)

    def energy_slice(self, emin, emax):
        """Perform a slice in energy of the EventList and return a new EventList.
        Since energies are binned, an emin or emax falling inside of an energy
        channel bin will include that bin in the slice.
        
        Args:
            emin (float): The start of the energy slice
            emax (float): The end of the energy slice
        
        Returns:        
            (:class:`ChannelEventList`)
        """
        if self._ebounds is None:
            raise AttributeError('Ebounds has not been set, therefore the \
                                  the ChannelEventList cannot be sliced by energy')
        emins = np.asarray(self._ebounds.low_edges())
        emaxs = np.asarray(self._ebounds.high_edges())
        mask = (emins < emax) & (emaxs > emin)
        
        chan_nums = np.flatnonzero(mask)
        if chan_nums.size == 0:
            return self._from_events(self._events[:0])
        
        return self.channel_slice(int(chan_nums[0]), int(chan_nums[-1]))

    def rebin_energy(self, method, *args, **kwargs):
        """Rebin the energy channels using the specified binning algorithm.  
        This does not change the number of events in the ChannelEventList, but 
        changes their assignment to a channel and bins the energy bounds mapping
        to those channels (if applicable).  A new ChannelEventList object is 
        returned.
        
        Args:
            method (<function>): A binning function
            *args: Arguments to be passed to the binning function
            **kwargs: Deadtime arguments passed to get_exposure
        
        Returns:
           (:class:`ChannelEventList`)
        """
        # exposure and counts; not really used other than for some specific
        # binning algorithms
        exposure = np.full(self.num_chans, self.get_exposure(**kwargs))
        counts = np.bincount(self.channels, 
                             minlength=self.num_chans)[:self.num_chans]
        edges = np.arange(self.num_chans + 1)
                             
        # call the binning algorithm and get the new edges
        _, _, _, new_edges = method(counts, np.sqrt(counts), exposure, edges, *args)
        new_edges = np.asarray(new_edges, dtype=int)
        
        # keep only events falling within the rebinned edge bounds
        valid = (self.channels >= new_edges[0]) & (self.channels < new_edges[-1])
        filtered_events = self._events[valid].copy()
        filtered_events['PHA'] = (np.searchsorted(new_edges, 
                                                  filtered_events['PHA'], 
                                                  side='right') - 1)
        
        # rebin the ebounds
        new_ebounds = []
        if self._ebounds is not None:
            eb_list = [(self._ebounds[int(new_edges[i])].emin, 
                        self._ebounds[int(new_edges[i + 1]) - 1].emax) \
                       for i in range(len(new_edges) - 1)
            ]
            new_ebounds = Ebounds.from_list(eb_list)
        
        obj = self._from_events(filtered_events)
        obj._ebounds = new_ebounds
        return obj

    def sort_channels(self):
        """In-place sort by channel number."""
        self.sort('PHA')

    def _compute_deadtime(self, mask, event_deadtime=0.0, overflow_deadtime=0.0):
        deadtime = super()._compute_deadtime(mask, event_deadtime=event_deadtime,
                                             overflow_deadtime=overflow_deadtime)
        
        if overflow_deadtime != event_deadtime and self.size > 0:
            of_chan = (self._ebounds.num_intervals - 1 \
                       if self._ebounds is not None else self.channel_range[1])
            deadtime += int((self.channels[mask] == of_chan).sum()) * (
                overflow_deadtime - event_deadtime
            )
        return deadtime

    def __repr__(self):
        return f'<{self.__class__.__name__}: {self.size} events;\n' \
               f' time range {self.time_range};\n' \
               f' channel range {self.channel_range}>'  


# alias for backwards compatibility
EventList = ChannelEventList

class EnergyEventList(BaseEventList):
    """Event list containing event times and continuous event energies.
    
    Parameters:
        times (np.array, optional): The array of event times
        energies (np.array, optional): The array of event energies
        events (np.ndarray, optional): A structured array of events
    """
    _fields = (('TIME', float), ('ENERGY', float))
    
    def __init__(self, times=None, energies=None, events=None, **kwargs):
        super().__init__(times=times, ENERGY=energies, events=events, **kwargs)
    
    @property
    def emax(self):
        """(float): The maximum energy"""
        return self.energy_range[1] if self.size > 0 else None

    @property
    def emin(self):
        """(float): The minimum energy"""
        return self.energy_range[0] if self.size > 0 else None

    @property
    def energies(self):
        """(np.array): The event energies"""
        return self._events['ENERGY']
    
    @property
    def energy_range(self):
        """(float, float): The energy range"""
        if self.size > 0:
            return float(self.energies.min()), float(self.energies.max())
    
    def bin(self, method, *args, energy_edges=None, tstart=None, tstop=None, 
             event_deadtime=0.0, overflow_deadtime=0.0, **kwargs):
        """Bin the event list in time given a binning function (and energy given
        discrete binning edges) and return a 2D :class:`TimeEnergyBins` object.
         
        The binning function should take as input an array of times as well
        as a tstart and tstop keywords for partial list binning.  Additional 
        arguments and keyword arguments specific to the function are allowed.
        The function should return an array of time edges for the bins, such
        that, for `n` bins, there are `n` + 1 edges.
        
        Args:
            method (<function>): A binning function
            *args: Arguments to be passed to the binning function
            energy_edges (np.array or :class:`Ebounds`): Energy bin edges            
            tstart (float, optional): 
                If set, defines the start time of the event list to be binned, 
                otherwise binning will begin at the time of the first event.
            tstop (float, optional): 
                If set, defines the end time of the event list to be binned, 
                otherwise binning will end at the time of the last event.
            event_deadtime (float, optional): The deadtime per event in seconds. 
                                              Default is 0.
            overflow_deadtime (float, optional): 
                The deadtime per event in the overflow channel in seconds. 
                Default is 0.
            **kwargs: Options to be passed to the binning function
        
        Returns:
            (:class:`TimeEnergyBins`)
        """
        if energy_edges is None:
            raise ValueError('energy_edges (array or Ebounds) must be provided')
        
        if tstart is None:
            tstart = self.time_range[0]
        if tstop is None:
            tstop = self.time_range[1]
        
        emin, emax = self._parse_energy_edges(energy_edges)
        e_edges = np.append(emin, emax[-1])
        
        mask = (self.times >= tstart) & (self.times <= tstop)
        bin_times = self.times[mask]
        kwargs['tstart'] = tstart
        kwargs['tstop'] = tstop
        
        time_edges = method(bin_times, *args, **kwargs)
        counts = np.histogram2d(bin_times, self.energies[mask], 
                                [time_edges, e_edges])[0]
        
        lo_edges = time_edges[:-1]
        hi_edges = time_edges[1:]
        overflow_counts = counts[:, -1]
        deadtime = (counts.sum(axis=1) * event_deadtime \
                    + overflow_counts * (overflow_deadtime - event_deadtime))
        exposure = (hi_edges - lo_edges) - deadtime
        
        return TimeEnergyBins(counts, lo_edges, hi_edges, exposure, emin, emax)        
    
    def count_spectrum(self, energy_edges, time_ranges=None, **kwargs):
        """Create a count spectrum from the EnergyEventList or for a segment 
        of the EnergyEventList by binning according to input energy edges.
        
        Args:
            energy_edges (np.array or :class:`Ebounds`): Energy bin edges
            time_ranges (TimeRange or Intervals or [(float, float), ...], optional): 
                The time range or time ranges over which to calculate the 
                exposure. If omitted, calculates the total exposure of the data.
            event_deadtime (float, optional): The deadtime per event in seconds. 
                                              Default is 0.
            overflow_deadtime (float, optional): 
                The deadtime per event in the overflow channel in seconds. 
                Default is 0.
        
        Returns:        
            (:class:`EnergyBins`)
        """
        if time_ranges is not None:
            if isinstance(time_ranges, TimeRange):
                gti = Gti(time_ranges)
            elif isinstance(time_ranges, Intervals):
                gti = time_ranges
            else:
                try:
                    iter(time_ranges[0])
                    gti = Intervals.from_list(time_ranges)
                except TypeError:
                    gti = Intervals.from_list([time_ranges])
            sliced = self.filter_gti(gti)
        else:
            sliced = self


        emin, emax = sliced._parse_energy_edges(energy_edges)
        edges = np.append(emin, emax[-1])
        counts = np.histogram(sliced.energies, bins=edges)[0]
        exposure = sliced.get_exposure(time_ranges=time_ranges, **kwargs)
        return EnergyBins(counts, emin, emax, exposure)
     
    def energy_slice(self, emin=None, emax=None, **kwargs):
        """Perform a slice in energy of the event list and return a new event
        list.
        
        Args:
            emin (float): The start of the energy slice
            emax (float): The end of the energy slice
        
        Returns:        
            (:class:`EnergyEventList`)
        """
        return self.slice_by_field('ENERGY', lo=emin, hi=emax, **kwargs)
    
    def sort_energy(self):
        """In-place sort by energy"""
        self.sort('ENERGY')
        
    @staticmethod
    def _parse_energy_edges(energy_edges):
        if isinstance(energy_edges, Ebounds):
            return energy_edges.low_edges(), energy_edges.high_edges()
        
        edges = np.asarray(energy_edges, dtype=float)
        return edges[:-1], edges[1:]

    def __repr__(self):
        return f'<{self.__class__.__name__}: {self.size} events;\n' \
               f' time range {self.time_range};\n' \
               f' energy range {self.energy_range}>'


class PixelEventMixin:
    """Mixin to track pixel coordinates (DETX, DETY) in event lists"""
    
    @property
    def detx(self):
        """(np.array): Detector pixel X coordinates"""
        return self._events['DETX']
    
    @property
    def dety(self):
        """(np.array): Detector pixel Y coordinates"""
        return self._events['DETY']
    
    @property
    def detx_range(self):
        """(int, int): Range of pixel X coordinates"""
        if self.size > 0:
            return int(self.detx.min()), int(self.detx.max())
        return None

    @property
    def dety_range(self):
        """(int, int): Range of pixel Y coordinates"""
        if self.size > 0:
            return int(self.dety.min()), int(self.dety.max())
        return None
    
    def integrate_pixels(self, detx_range=None, dety_range=None):
        """Integrates over pixel coordinates and returns a new event list.
        
        Args:
            detx_range (2-tuple, optional): (min, max) of the box along the X
                                            axis.  If not specified, uses the 
                                            full range.
            dety_range (2-tuple, optional): (min, max) of the box along the Y
                                            axis.  If not specified, uses the 
                                            full range.
        
        Returns:
            (self)
        """
        sliced = self.pixel_slice(detx_range=detx_range, dety_range=dety_range)
        return sliced._reproject_to_class(self._spectral_event_class)
    
    def pixel_slice(self, detx_range=None, dety_range=None):
        """Slice events by a bounding box in (DETX, DETY).  The box is defined
        by the (min, max) range over DETX and DETY.
        
        Args:
            detx_range (2-tuple, optional): (min, max) of the box along the X
                                            axis.  If not specified, uses the 
                                            full range.
            dety_range (2-tuple, optional): (min, max) of the box along the Y
                                            axis.  If not specified, uses the 
                                            full range.
        
        Returns:
            (self)
        """
        mask = np.ones(self.size, dtype=bool)
        if detx_range is not None:
            mask &= (self.detx >= detx_range[0]) & (self.detx <= detx_range[1])
        if dety_range is not None:
            mask &= (self.dety >= dety_range[0]) & (self.dety <= dety_range[1])
        return self._from_events(self._events[mask])


class SkyEventMixin:
    """Mixin to track sky coordinates in event lists"""
    
    @property
    def ra(self):
        """(np.array): Right Ascension of events in decimal degrees"""
        return self._events['RA']
    
    @property
    def dec(self):
        """(np.array): Declination of events in decimal degrees"""
        return self._events['DEC']
    
    @property
    def ra_range(self):
        """(float, float): Range of Right Ascensions"""
        if self.size > 0:
            return float(self.ra.min()), float(self.ra.max())
        return None

    @property
    def dec_range(self):
        """(float, float): Range of Declinations"""
        if self.size > 0:
            return float(self.dec.min()), float(self.dec.max())
        return None

    def cone_slice(self, ra_center, dec_center, radius):
        """Slice events within a radius of (`ra_center`, `dec_center`).
        
        Args:
            ra_center (float): The center RA in decimal degrees
            dec_center (float): The center Dec in decimal degrees
            radius (float): The cone radius in decimal degrees.
        
        Returns:
            (self)
        """
        ra1, dec1 = np.deg2rad((ra_center, dec_center))
        ra2 = np.deg2rad(self.ra)
        dec2 = np.deg2rad(self.dec)
        
        d_ra = ra2 - ra1
        d_dec = dec2 - dec1
        a = np.sin(d_dec * 0.5)**2 + np.cos(dec1) * np.cos(dec2) \
            * np.sin(d_ra * 0.5)**2
        sep_deg = np.rad2deg(2.0 * np.arcsin(np.minimum(1.0, np.sqrt(a))))
        
        return self._from_events(self._events[sep_deg <= radius])
        
    def integrate_sky(self, ra_range=None, dec_range=None, ra_center=None, 
                      dec_center=None, radius=None):
        """Integrates over sky coordinates and returns a new event list.
        Can filter by either `ra_range` and `dec_range` or by a cone
        (`ra_center`, `dec_center`, `radius`).
        
        Args:
            ra_range (2-tuple, optional): (min, max) of the box along RA. If not 
                                          specified, uses the full range.
            dec_range (2-tuple, optional): (min, max) of the box along Dec. If 
                                            not specified, uses the full range.
            ra_center (float, optional): The center RA in decimal degrees
            dec_center (float, optional): The center Dec in decimal degrees
            radius (float, optional): The cone radius in decimal degrees.

        Returns:
            (self)
        """
        if ra_range is not None or dec_range is not None:
            sliced = self.sky_slice(ra_range=ra_range, dec_range=dec_range)
        if all(x is not None for x in (ra_center, dec_center, radius)):
            sliced = self.cone_slice(ra_center, dec_center, radius)

        return sliced._reproject_to_class(self._spectral_event_class)
    
    def sky_slice(self, ra_range=None, dec_range=None):
        """Slice events by a bounding box in (RA, Dec).  The box is defined
        by the (min, max) range over RA and Dec.
        
        Args:
            ra_range (2-tuple, optional): (min, max) of the box along RA. If not 
                                          specified, uses the full range.
            dec_range (2-tuple, optional): (min, max) of the box along Dec. If 
                                            not specified, uses the full range.
        
        Returns:
            (self)
        """
        mask = np.ones(self.size, dtype=bool)
        if ra_range is not None:
            mask &= (self.ra >= ra_range[0]) & (self.ra <= ra_range[1])
        if dec_range is not None:
            mask &= (self.dec >= dec_range[0]) & (self.dec <= dec_range[1])
        return self._from_events(self._events[mask])
    

class PixelChannelEventList(PixelEventMixin, ChannelEventList):
    """Event list tracking time, energy channel, and detector pixel coordinates
    
    Parameters:
        times (np.array, optional): The array of event times
        channels (np.array, optional): The corresponding array of energy channels
        detx (np.array, optional): The corresponding array of detector X coordinates
        dety (np.array, optional): The corresponding array of detector Y coordinates
        ebounds (:class:`Ebounds`, optional): The energy bounds mapped to channels
        events (np.ndarray, optional): A structured array of events
    """
    _fields = (('TIME', float), ('PHA', int), ('DETX', int), ('DETY', int))
    _spectral_event_class = ChannelEventList

    def __init__(self, times=None, channels=None, detx=None, dety=None, 
                 ebounds=None, events=None, **kwargs):
        super().__init__(times=times, channels=channels, DETX=detx, DETY=dety,
                         ebounds=ebounds, events=events, **kwargs)


class PixelEnergyEventList(PixelEventMixin, EnergyEventList):
    """Event list tracking time, energy, and detector pixel coordinates
    
    Parameters:
        times (np.array, optional): The array of event times
        energies (np.array, optional): The corresponding array of energies
        detx (np.array, optional): The corresponding array of detector X coordinates
        dety (np.array, optional): The corresponding array of detector Y coordinates
        events (np.ndarray, optional): A structured array of events
    """
    _fields = (('TIME', float), ('ENERGY', float), ('DETX', int), ('DETY', int))
    _spectral_event_class = EnergyEventList
           
    def __init__(self, times=None, energies=None, detx=None, dety=None, 
                 events=None, **kwargs):
        super().__init__(times=times, energies=energies, DETX=detx, DETY=dety,
                         events=events, **kwargs)


class SkyChannelEventList(SkyEventMixin, ChannelEventList):
    """Event list tracking time, energy channel, and sky coordinates (RA, Dec).
    
    Parameters:
        times (np.array, optional): The array of event times
        channels (np.array, optional): The corresponding array of energy channels
        ra (np.array, optional): The corresponding array of Right Ascensions
        dec (np.array, optional): The corresponding array of Declinations
        ebounds (:class:`Ebounds`, optional): The energy bounds mapped to channels
        events (np.ndarray, optional): A structured array of events
    """
    _fields = (('TIME', float), ('PHA', int), ('RA', float), ('DEC', float))
    _spectral_event_class = ChannelEventList

    def __init__(self, times=None, channels=None, ra=None, dec=None, 
                 ebounds=None, events=None, **kwargs):
        super().__init__(times=times, channels=channels, RA=ra, DEC=dec,
                         ebounds=ebounds, events=events, **kwargs)


class SkyEnergyEventList(SkyEventMixin, EnergyEventList):
    """Event list tracking time, energy channel, and sky coordinates (RA, Dec).
    
    Parameters:
        times (np.array, optional): The array of event times
        energies (np.array, optional): The corresponding array of energies
        ra (np.array, optional): The corresponding array of Right Ascensions
        dec (np.array, optional): The corresponding array of Declinations
        events (np.ndarray, optional): A structured array of events
    """
    _fields = (('TIME', float), ('ENERGY', float), ('RA', float), ('DEC', float))
    _spectral_event_class = EnergyEventList

    def __init__(self, times=None, energies=None, ra=None, dec=None, 
                 events=None, **kwargs):
        super().__init__(times=times, energies=energies, RA=ra, DEC=dec,
                         events=events, **kwargs)
