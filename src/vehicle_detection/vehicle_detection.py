#
# Copyright (c) 2025 Sudha Kapali
# Licensed under the MIT License. See LICENSE file in the project root.
#
from cmath import nan
from collections import deque
import math

# Number of seconds of lead data required by the algorithm. No events are returned if detected within the
# the duration of the lead buffer.
PREFETCH_DURATION = 600 
VERSION_NUMBER = 8 # Placeholder for an alternate way to keep track of the algorithm version number. Not sure if it is truly required.

"""
gmd_vehicle_detection : The class definition for vehicle detection from magnetometer data.
A instance of this class is created for each magnetometer in the network. 
The gmd_vehicle_detection.analyze() method is called each mag data record read for the station. It returns
the detection output as a dictionary.
"""
class gmd_vehicle_detection:
    """
     max_len: The longest duration (in number of samples/seconds) for which the magnetometer data is
     corrupted by a passing vehicle. 
     quiet_dbmag_sdev, quiet_dbz_sdev, quiet_cusum_dbz_sdev: These values are now user-defined. Eventually 
        they can be relayed from the QNL analysis program.
    """
    def __init__(self, 
        max_len,            # Length of the buffer for vehicle detection
        quiet_dbmag_sdev,   # The mean delta-bmag of the quiet (i.e. in the absence of vehicles) value for ||Delta B||
        quiet_dbz_sdev,     # The mean delta-bz of the quiet (i.e. in the absence of vehicles) value for ||Delta Bz||
        quiet_cusum_dbz_sdev  # The mean delta-bz of the quiet (i.e. in the absence of vehicles) for cumulative sum of Delta Bz
        ):

        self.max_len = max_len  # The maximum length of the data buffer currently held in the detector algorithm
        # following state variable define the initial characteristics of the magnetometer sensor for a given station
        self._init_quiet_dbmag_sdev = quiet_dbmag_sdev
        self._init_quiet_dbz_sdev = quiet_dbz_sdev
        self._init_quiet_cusum_dbz_sdev = quiet_cusum_dbz_sdev
        self.avg_cusum_dbz = 0.6 # initial guess; will be adjusted as data streams into the detector

        # The states that the vehicle detector can be in
        self.state_dict = {
            "Unknown":0, "No_event":1, "Vehicle_approach_maybe":2,
            "Vehicle_approach":3, "Inflection":4, "Vehicle_recede":5}
        # Each state has an associated state count, which indicates the 
        # minimum number of data row that must be in the observed state for 100% confidence in detection
        self.min_state_cnt = {
            "Unknown":1, "No_event":1, "Vehicle_approach_maybe":2,
            "Vehicle_approach":3, "Inflection":1, "Vehicle_recede":4}
        self.max_state_cnt = {
            "Unknown":10, "No_event":10, "Vehicle_approach_maybe":20,
            "Vehicle_approach":20, "Inflection":5, "Vehicle_recede":4}
        
        self._reset()

    def _reset(self):
        '''
        This function resets the internal state of the algorithm to the initial state. This function is
        called by the detection algorithm when it encounters handles bad/missing data, so that it does not
        carry over its state when there is a gap in the data. 
        '''
        self.state = 'Unknown'
        self.lead_buffer_len=0
        self.state_count = 0
        self.recede_state_count = 0
        self.test_vehicle = False
        self.prob_state = 0.0
        self.signal_length = 0
        # Following state variables are used to determine the attributes of a vehicle event:
        # start time, end time, maximum excursion in horizontal and vertical magnitude, 
        # probability of vehicle event etc.
        self.begin_ts = nan
        self.end_ts = nan
        self.prev_state = 'Unknown' 
        self.max_prob_state = 0.0
        self.vehicle_likelihood_term = 0.0
        self.approach_cusum_dbz = 0.0
        self.bx_min = nan
        self.bx_max = nan
        self.by_min = nan
        self.by_max = nan
        self.bz_min = nan
        self.bz_max = nan
        self.bhorz_mag = nan
        self.bz_mag = nan

        self.quiet_dbmag_sdev = self._init_quiet_dbmag_sdev
        self.quiet_dbz_sdev =  self._init_quiet_dbz_sdev
        self.quiet_cusum_dbz_sdev = self._init_quiet_cusum_dbz_sdev
        self.avg_cusum_dbz = 0.6 # initial guess; will be adjusted as data streams into the detector
        self.ts_window = deque(maxlen=self.max_len)
        self.bx_window = deque(maxlen=self.max_len)
        self.by_window = deque(maxlen=self.max_len)
        self.bz_window = deque(maxlen=self.max_len)
        self.bhorz_window = deque(maxlen=self.max_len)
        self.bmag_window = deque(maxlen=self.max_len)
        self.dbz_window = deque(maxlen=self.max_len)
        self.cusum_dbz_window = deque(maxlen=self.max_len) # cumulative sum of dbz (Takes out bias from bz)
        self.dbmag_window = deque(maxlen=self.max_len)
         
    def __append(self, data_element):
        '''
        This function appends the data_element to the end of the buffer.
        '''
        ts = float(data_element["timestamp"])
        bx = float(data_element["x"])
        by= float(data_element["y"])
        bz = float(data_element["z"])
        # NaNs indicated that there is bad or missing data. If so, reset the algorithm state to start over again
        if(math.isnan(ts) | math.isnan(bx) | math.isnan(by) | math.isnan(by)):
            self._reset()
        else:
            self.lead_buffer_len += 1 if (self.lead_buffer_len < PREFETCH_DURATION) else PREFETCH_DURATION
            self.ts_window.append(ts)
            self.bx_window.append(bx)
            self.by_window.append(by)
            self.bz_window.append(bz)
            bhorz_sq = bx*bx + by*by
            bhorz = math.sqrt(bhorz_sq)
            bmag = math.sqrt(bhorz_sq + bz*bz)
            self.bmag_window.append(bmag)
            self.bhorz_window.append(bhorz)

            # You need at least 2 data points to calculate first differences
            dbz = 0.0
            cusum_dbz = 0.0
            dbmag = 0.0
            drift_adjust = 0.0
            # compute first differences
            if(len(self.ts_window) >= 2):
                #if (abs(self.dbz_window[0]) < 5.0 * self.avg_cusum_dbz):
                drift_adjust = self.dbz_window[0]
                dbz = self.bz_window[-1] - self.bz_window[-2]
                cusum_dbz = self.cusum_dbz_window[-1] + dbz - drift_adjust
                dbmag = self.bmag_window[-1] - self.bmag_window[-2]
            self.dbz_window.append(dbz)
            self.cusum_dbz_window.append(cusum_dbz)
            self.dbmag_window.append(dbmag)

    def _reset_post_vehicle_detection(self):
        """
        :Synopis:
        This function resets the internal state of the vehicle detector
        after a passing vehicle has been detected.
        This function must be called after a vehicle detection clear the "state information"
        otherwise the residual state impacts the detection of an vehicle passing close on the
        heels of the current detection.
        """
        for i in range(len(self.cusum_dbz_window)):
            self.cusum_dbz_window[i] = 0
        for i in range(len(self.dbz_window)):
            self.dbz_window[i] = 0
 
    def _reset_cusum_dbz(self):
        # You need at least 2 data points to calculate first differences
        dbz = 0.0
        cusum_dbz = 0.0
        dbmag = 0.0
        drift_adjust = 0.0
        if(len(self.dbz_window) > 0):
            self.dbz_window[0] = drift_adjust
            self.cusum_dbz_window[0] = 0
            for i in range(1, len(self.cusum_dbz_window)):
                #if (abs(self.dbz_window[0]) < 5.0 * self.avg_cusum_dbz):
                dbz = self.bz_window[i] - self.bz_window[i-1]
                self.cusum_dbz_window[i] = self.cusum_dbz_window[i-1] + dbz 

    def _compute_current_state(self, data_element):
        """
        Main function that buffers the input magnetometer data for the duration needed for the 
        vehicle detection, analyzes the buffered data including the latest sample appended to the buffer,
        and returns the detection status after the analysis.
        Input: 
        data_element : A dictionary with the following keys: {timestamp, x, y, z}
        Output:
        A dictionary with a detection status and a number of diagnostic fields.
        A vehicle detection is inferred if the state_id is 5, (state is'Vehicle_recede'), and prob_state > 0.5
        """
        self.__append(data_element)
        force_state = False
        # Unknown state while the buffer is filling up
        if(len(self.ts_window) < self.max_len):
            self.state = 'Unknown'
            self.obs_state = 'Unknown'
            self.state_count += 1
            self.signal_length = 0
            return
        else:
            self.obs_state = 'No_event'

            # TO DO: Check if removing this test condition is ok. It seems redundant.
            if( ( -self.dbz_window[-1] < 2.0 * self.quiet_dbz_sdev) | 
                ( abs(self.dbmag_window[-1]) < 2.0 * self.quiet_dbmag_sdev) ):
                self.obs_state = 'No_event'

            # Approaching vehicles are characterized by decreasing bz. Test for a cumulative drop in bz
            # while allowing for the occassional blip in data. Set the state to 'Vehicle_approach_maybe'
            # initially with a lower threshold and then use a higher threshold for the more
            # definitive 'vehicle_approach'. 
            if( (self.dbz_window[-1] < 0.0) 
                & ((-self.cusum_dbz_window[-1] > (self.signal_length + 1) * self.quiet_dbz_sdev)) ):
                    self.obs_state = 'Vehicle_approach_maybe'

            if( (self.dbz_window[-1] < 0.0) & 
                ( -self.cusum_dbz_window[-1] > 1.5 * (self.signal_length + 1) * self.quiet_dbz_sdev)  ):
                    self.obs_state = 'Vehicle_approach'
                    # Handle the case where the initial vehicle approach ('vehicle_approach_maybe')
                    # is lost in the noise but a strong vehicle approach pattern is detected.
                    veh_approach_cnt = 0
                    check_window = 5
                    for i in range(1,check_window):
                        test_len = check_window-i + 1
                        test_cond = (( self.dbz_window[-i] < 0.0) &
                        ( -(self.bz_window[-i]-self.bz_window[-i-test_len]) > 0.3 * test_len * self.quiet_dbz_sdev) )
                        if(test_cond) :
                            veh_approach_cnt = veh_approach_cnt + 1
                    if(veh_approach_cnt >= 4):
                        self.obs_state = 'Vehicle_approach'
                        force_state = True

            # Handle the case where the initial vehicle approach ('vehicle_approach_maybe')
            # is lost in the noise but a strong vehicle approach pattern is detected.
            if( ( self.dbz_window[-1] < 0.0) &
                ( -self.cusum_dbz_window[-1] > 5 * self.quiet_dbz_sdev)):
                test_veh_approach = True
                for i in range(2,4):
                    test_cond = (( self.dbz_window[-i] < 0.0) &
                    ( -self.cusum_dbz_window[-i] > 2.0 * (self.signal_length + 1) * self.quiet_dbz_sdev) &
                    ( self.dbz_window[-i] <= self.dbz_window[-i-1]) )
                    test_veh_approach = test_veh_approach & test_cond
                if(test_veh_approach):
                    self.obs_state = 'Vehicle_approach'
                    force_state = True

            # If dbz is positive and was negative for the previous sample point, and if the bz excursion
            # was previously large enough to be considered an "approach", it is an inflection.
            # Reduce false positives by testing for a near stimultaneous swing in bmag.
            if( ( self.dbz_window[-2] < 0) & ( self.dbz_window[-1] > 0) &
                (-self.cusum_dbz_window[-2] > 1.0) &
                (-self.cusum_dbz_window[-2] > 3 * self.quiet_dbz_sdev)  &
                (abs(self.dbmag_window[-4] + self.dbmag_window[-3] + self.dbmag_window[-2] ) > 3.0 * self.quiet_dbmag_sdev) ):
                    self.obs_state = 'Inflection'

            # vehicle recede is when dbz is positive after the inflection is detected.
            if( ( (self.bz_window[-1] - self.bz_window[-3]) > 0.5 * self.quiet_dbz_sdev) &
                ( self.dbz_window[-2] * self.dbz_window[-1] >= 0)  &
                (abs(self.dbmag_window[-1]-self.dbmag_window[-3]) > 2.0 * self.quiet_dbmag_sdev)):
                    self.obs_state = 'Vehicle_recede'

            # If dbz is zero and was negative for the previous sample point, and if the bz excursion
            # was previously large enough to be considered an "approach", it is an inflection.
            # Reduce false positives by testing for a near stimultaneous swing in bmag.
            if( ( self.dbz_window[-1] == 0) & ( self.dbz_window[-2] < 0) &
                ( self.dbz_window[-3] < 0) &
                (-self.cusum_dbz_window[-2] > 1.0) &
                ( -self.cusum_dbz_window[-2] > 3 * self.quiet_dbz_sdev) &
                (abs(self.dbmag_window[-3] + self.dbmag_window[-2] + self.dbmag_window[-1]) > 3.0 * self.quiet_dbmag_sdev) ):
                    self.obs_state = 'Inflection'
       
        valid_obs_state = 0
        if( self.state.casefold() == self.obs_state.casefold()):
                self.state_count += 1
                if (self.state_count > self.max_state_cnt[self.state]):
                    self.state_count = self.max_state_cnt[self.state]
                valid_obs_state = 1
        
        if( ( self.state.casefold() == 'Unknown'.casefold() ) &
            ( self.obs_state.casefold() == 'No_event'.casefold() ) ) :
                self.state = self.obs_state
                self.state_count = 1
                valid_obs_state = 1
        if((( self.state.casefold() == 'Unknown'.casefold() ) |
            ( self.state.casefold() == 'No_event'.casefold() ) ) &
            ( self.obs_state.casefold() == 'Vehicle_approach_maybe'.casefold())) :
                self.state = self.obs_state
                self.state_count = 1
                valid_obs_state = 1
        if( ( self.state.casefold() == 'Vehicle_approach_maybe'.casefold()) &
           ( self.obs_state.casefold() == 'Vehicle_approach'.casefold()) ) :
                self.state = self.obs_state
                self.state_count = self.state_count + 1
                valid_obs_state = 1
        if( (( self.state.casefold() == 'Unknown'.casefold() ) |
            ( self.state.casefold() == 'No_event'.casefold() ) ) &
            (self.obs_state.casefold() == 'Vehicle_approach'.casefold() ) & force_state) :
                self.state = self.obs_state
                self.state_count = 4
                valid_obs_state = 1
        if( ( self.state.casefold() == 'Vehicle_approach'.casefold()) &
            (self.state_count >= self.min_state_cnt[self.state]) &
            ( self.obs_state.casefold() == 'Inflection'.casefold()) ) :
                self.state = self.obs_state
                self.state_count = 1
                valid_obs_state = 1
                self.approach_cusum_dbz = self.cusum_dbz_window[-2]

        # If bz decreases immediately after the inflection, maybe it was a blip in the approach signal?
        # allow for that, but put the checks in place to accomodate only weak "blips", i.e. dnz at 
        # inflection is a weak positive trend
        if( ( self.state.casefold() == 'Inflection'.casefold()) &
            ( self.obs_state.casefold() == 'Vehicle_approach'.casefold()) &
            (self.dbmag_window[-2] < 2.0 * self.quiet_dbz_sdev)):
                self.state = self.obs_state
                self.state_count = self.signal_length-1
                valid_obs_state = 1
 
        # test that the amplitude of dbz is the minimum for the given duration of the signal
        if( ( self.state.casefold() == 'Inflection'.casefold()) &
            ( self.obs_state.casefold() == 'Vehicle_recede'.casefold())):
            dbz_mag = abs(self.approach_cusum_dbz) #self.bz_max-self.bz_min
            test_dbz = (((self.signal_length <= 5) & (dbz_mag > 2) )|
                 ((self.signal_length > 5) & (self.signal_length <= 10) & (dbz_mag > 2)) |
                 ((self.signal_length > 10) & (self.signal_length <= 15) & (dbz_mag > 2)) |
                 ((self.signal_length > 15) & (self.signal_length <= 20) & (dbz_mag > 2)) |
                 (self.signal_length > 20) & (dbz_mag > 3))
            # detect the inflection when the dbz is 0.
            test_bz_factor = 20.0 - self.signal_length
            test_bz_strength = ( -self.approach_cusum_dbz > test_bz_factor * self.quiet_dbz_sdev)
            if (test_bz_strength & test_dbz):
                self.state = self.obs_state
                self.state_count = 2 # technically inflection is also part of vehicle-recede
                self.recede_state_count = 1
                valid_obs_state = 1

        if( ( self.state.casefold() == 'Vehicle_recede'.casefold()) &
            ( self.obs_state.casefold() == 'Vehicle_recede'.casefold())):
                self.recede_state_count += 1
                valid_obs_state = 1
    
        if(valid_obs_state == 0):
            self.state_count -= 1
            if(self.state_count == 0):
                self.state = 'Unknown'
                self.recede_state_count = 0
        
        if( (self.state.casefold()  == 'Vehicle_approach_maybe'.casefold()) |
            (self.state.casefold()  == 'Vehicle_approach'.casefold()) |
            (self.state.casefold()  == 'Inflection'.casefold()) |
            (self.state.casefold()  == 'Vehicle_recede'.casefold()) |
            (self.obs_state.casefold()  == 'Vehicle_approach_maybe'.casefold()) |
            (self.obs_state.casefold()  == 'Vehicle_approach'.casefold()) |
            (self.obs_state.casefold()  == 'Inflection'.casefold()) |
            (self.obs_state.casefold()  == 'Vehicle_recede'.casefold())):
            self.signal_length += 1
            
            if (math.isnan(self.bx_min) or (self.bx_min > self.bx_window[-1]) ):
                self.bx_min = self.bx_window[-1]
            if ( math.isnan(self.bx_max) or (self.bx_max  < self.bx_window[-1]) ):
                self.bx_max = self.bx_window[-1]
            if (math.isnan(self.by_min) or (self.by_min > self.by_window[-1]) ):
                self.by_min = self.by_window[-1]
            if ( math.isnan(self.by_max) or (self.by_max  < self.by_window[-1]) ):
                self.by_max = self.by_window[-1]
            if ( math.isnan(self.bz_min) or (self.bz_min > self.bz_window[-1]) ):
                self.bz_min = self.bz_window[-1]
            if ( math.isnan(self.bz_max) or (self.bz_max < self.bz_window[-1]) ):
                self.bz_max = self.bz_window[-1]
        else:
            self.signal_length = 0
            self.approach_cusum_dbz = 0
            self.bx_min = nan
            self.bx_max = nan
            self.by_min = nan
            self.by_max = nan
            self.bz_min = nan
            self.bz_max = nan
            #self._reset_cusum_dbz()

        # Assign probabilities to the detected state   
        self.vehicle_likelihood_term = 0.0
        self.prob_state = self.state_count/self.min_state_cnt[self.state]
        if(self.prob_state > 1.0): self.prob_state = 1.0
        if(self.state.casefold() == 'Vehicle_recede'.casefold()):
            if(self.prob_state >= 0.5):
                self.vehicle_likelihood_term = self.signal_length/self.quiet_dbz_sdev
                if (self.vehicle_likelihood_term < 10): self.prob_state = 0.25
                if ((self.vehicle_likelihood_term > 10) & (self.vehicle_likelihood_term < 40)): 
                    self.prob_state = 0.4
                if ((self.vehicle_likelihood_term > 40) & (self.vehicle_likelihood_term < 80)): 
                    self.prob_state = 0.75
                if (self.vehicle_likelihood_term > 80) : 
                    self.prob_state = 1.0
                if ((-self.approach_cusum_dbz < 1.0) | (-self.approach_cusum_dbz > 500.0)):
                    self.prob_state = self.prob_state * 0.75    

                dbz_mag = self.bz_max-self.bz_min
                test_dbz = self.signal_length * dbz_mag
                if (test_dbz < 30): self.prob_state = self.prob_state * 0.5 
                if (test_dbz < 40): self.prob_state = self.prob_state * 0.8 

        # Learn the average cumulative sum of dbz for this station over time. 
        # Memory_factor : fraction of the "old" averages we want to keep
        # learning_factor : Fraction of the new data point that we want to factor in.
        memory_factor = (1 - 1.0/self.max_len)
        learning_factor = 1.0 - memory_factor
        # use "non-vehicle" data points only when determining quiet_dbz_sdev
        not_vehicle_state = ( ( (self.obs_state.casefold() == 'Unknown'.casefold() ) |
                                ( self.obs_state.casefold() == 'No_event'.casefold() ) ) & 
                              ( (self.obs_state.casefold() == 'Unknown'.casefold() ) |
                                ( self.state.casefold() == 'No_event'.casefold() ) ) )  
        if( not_vehicle_state and len(self.cusum_dbz_window) > 2) :
            self.avg_cusum_dbz = memory_factor * self.avg_cusum_dbz + learning_factor * abs(self.cusum_dbz_window[-1])

        # use "non-vehicle" data points only when determining quiet_dbz_sdev
        if( not_vehicle_state and len(self.dbz_window) > 2) :
            self.quiet_dbz_sdev = memory_factor * self.quiet_dbz_sdev + learning_factor * abs(self.dbz_window[-1])

        # use "non-vehicle" data points only when updating quiet_dbmag_sdev
        if( not_vehicle_state and len(self.dbmag_window) > 2) :
            self.quiet_dbmag_sdev = memory_factor * self.quiet_dbmag_sdev + learning_factor * abs(self.dbmag_window[-1])

        # use "non-vehicle" data points only when updating quiet_cusum_dbz_sdev
        if( not_vehicle_state and len(self.cusum_dbz_window) > 2) :
            self.quiet_cusum_dbz_sdev = memory_factor * self.quiet_cusum_dbz_sdev + learning_factor * abs(self.cusum_dbz_window[-1])

    def _detect_event(self):
        '''
        THis function analyzes the current state of the vehicle detector and determines if there is a 
        vehicle event
        :Parameters: None
        :Returns: event of type dict
            If no events are currently detected, it returns an empty dictionary
            If an event has been detected it returns a dictionary with the following elements:
            *begin : Timestamp of the start of the event
            *end : Timestamp of the end of the event
            *probability : probability of event
            *detection_type : "vehicle"
            *bhorz_mag : Maximum excursion in the horizontal magnitude, due to the event, in nT
            *bz_mag : Maximum excursion in the vertical magnitude, due to the event, in nT
           '''
        event = dict()
        """ If the state toggles from "vehicle recede" then note
        that timestamp. If there is sufficient confidence in the detection,
        this timestamp will indicate the end of the event.
        """
        if (self.test_vehicle & (self.prev_state.casefold() == "vehicle_recede".casefold()) &
            (self.state.casefold() != self.prev_state.casefold()) ):
            if (self.max_prob_state >= 0.5):
                event = {
                    "begin":self.begin_ts,
                    "end":self.ts_window[-1],
                    "probability": self.max_prob_state,
                    "detection_type": "vehicle",
                    "bhorz_mag" : self.bhorz_mag,
                    "bz_mag" : self.bz_mag 
                }
            else:
                if ((self.max_prob_state >= 0.3)):
                    event = {
                        "begin":self.begin_ts,
                        "end":self.ts_window[-1],
                        "probability": self.max_prob_state,
                        "detection_type": "low_prob_vehicle",
                        "bhorz_mag" : self.bhorz_mag,
                        "bz_mag" : self.bz_mag 
                    }
            # Reset the probability to 0.0  after the event has been labelled
            self.max_prob_state = 0.0
            self.bhorz_mag = nan
            self.bz_mag = nan
            self.test_vehicle = False
            self._reset_post_vehicle_detection()

        """ If the state is "vehicle recede" then track the maximum probability
        recorded for this state. The maximum probability is used to determine if 
        there is sufficient confidence in the detection.
        """
        if ((self.state.casefold() == "vehicle_recede".casefold()) & (self.prob_state > self.max_prob_state)):
            bx_delta = self.bx_max - self.bx_min
            by_delta = self.by_max - self.by_min
            self.bhorz_mag = math.sqrt(bx_delta * bx_delta + by_delta * by_delta)
            self.bz_mag = (self.bz_max - self.bz_min)
            prob_adjust_term = 1.0
            if(self.bz_mag < 3.0):
                prob_adjust_term = min([1.0, 1.5 * self.bz_mag/self.bhorz_mag])
            adj_prob_state = self.prob_state * prob_adjust_term
            if (adj_prob_state > self.max_prob_state):
                self.max_prob_state = adj_prob_state
        test_recede_recovery = False        
        if ((self.recede_state_count >= 3) & (self.state.casefold() == "vehicle_recede".casefold())):
            for i in range(1, self.recede_state_count-1):
                 test_recede_recovery |= (self.cusum_dbz_window[-i] > 0.4 * self.approach_cusum_dbz)
            self.test_vehicle |= test_recede_recovery

        """ If the state toggles to "vehicle approach" then note
        that timestamp. In the case that a vehicle is eventually detected,
        this timestamp will indicate the start of the event.
        Note: The following test has to be done AFTER the test for the end of
        vehicle recede event, to handle the case where 2 vehicle detections are exactly
        back-to-back (correctly close the previous detection before starting a new one).
        """
        if ((self.state.casefold() == "vehicle_approach_maybe".casefold()) & (self.state != self.prev_state)):
            self.begin_ts = self.ts_window[-1]
        if ((self.state.casefold() == "vehicle_approach".casefold())  &
            (self.state != self.prev_state) & (self.prev_state != "vehicle_approach_maybe".casefold())):
            self.begin_ts = self.ts_window[-1]

        self.prev_state = self.state
        return event

    def get_current_state(self):
        if(len(self.ts_window)>=1):
            state =  { "ts": self.ts_window[-1], 
                "x": self.bx_window[-1],
                "y" : self.by_window[-1],
                "z" : self.bz_window[-1],
                "obs_state": self.obs_state,
                "state":self.state, 
                "state_id": self.state_dict[self.state],
                "prob_state": self.prob_state,
                "dbz": self.dbz_window[-1],
                "cusum_dbz": self.cusum_dbz_window[-1],
                "dbmag": self.dbmag_window[-1],
                "dbz_stdev": self.avg_cusum_dbz,
                "quiet_dbz": self.quiet_dbz_sdev,
                "quiet_dbmag" : self.quiet_dbmag_sdev,
                "signal_len": self.signal_length,
                "veh_term": self.vehicle_likelihood_term,
                "approach_cusum_dbz": self.approach_cusum_dbz}
        else:
            state =  { "ts": nan, 
                "x": nan,
                "y" : nan,
                "z" : nan,
                "obs_state": self.obs_state,
                "state":self.state, 
                "state_id": self.state_dict[self.state],
                "prob_state": self.prob_state,
                "dbz": nan,
                "cusum_dbz": nan,
                "dbmag": nan,
                "dbz_stdev": self.avg_cusum_dbz,
                "quiet_dbz": self.quiet_dbz_sdev,
                "quiet_dbmag" : self.quiet_dbmag_sdev,
                "signal_len": self.signal_length,
                "veh_term": self.vehicle_likelihood_term,
                "approach_cusum_dbz": self.approach_cusum_dbz}
        return state
    
    def get_detection_params(self):
        params = {
            "prefetch_len": PREFETCH_DURATION,
            "version" : VERSION_NUMBER
        }
        return params
    
    def analyze(self, data_element):
        new_event = dict()
        self._compute_current_state(data_element)
        new_event = self._detect_event()
        ssc_state = self.get_current_state()
        if(self.lead_buffer_len > PREFETCH_DURATION):
            return_event = new_event
        else:
            return_event = dict()
        return return_event, ssc_state

 
    '''
    .. function: analyze_list_verbose

    :synopsis: This function accepts a list of magnetometer data and returns a list of detected 
    vehicle events. The behavior of this function is identical to analyze_list()
    except that it also returns the state of the algorithm after processing each data element.
    
    :Input:
        :data (list):  Magnetometer data with a temporal resolution of 1 second
        Each element of the list is a dictionary with the following fields:
        data_element: {
            "timestamp": the timestamp of the data element in UTC. Represented as number of seconds since Jan 1, 1970
            "x" : "x" component of the temperature-corrected and rotated magnetic field measurement
            "y" : "y" component of the temperature-corrected and rotated magnetic field measurement
            "z" : "z" component of the temperature-corrected and rotated magnetic field measurement

    :Output:
        :events: Type  list 
        Each item in the list is a dictionary with 4 mandatory keys:
            begin: The timestamp at the start of the event (uses the same timestamp representation as the mag data)
            end: The timestamp at the end of the event (uses the same timestamp representation as the mag data)
            probability: Probability of detection (0-1)
            detection_type: "ssc" or "low_prob_ssc"
            There are several optional keys returned with each event. This are currently placeholders and will likely change
            as the algorithm is finalized. The current list of optional keys returned for each event are:
            bz_mag : The magnitude of the Bz excursion during the duration of the event
            bhorz_mag : The magnitude of the horizontal magnetic field during the duration of the event
            cusum_bz : Cumalative sum of Bz that effectively carries out a run-time detrending of Bz.
            p : The rate of increase of bhorz_mag over the duration of the event
        '''

    def analyze_list_verbose(self, data):
        """
        analyze_list_verbose accepts a list of magnetometer data and returns a list of detected events. It is identical to 
        analyze_list except that it returns the list of detected events as well as the state of the detector algorithm at
        each time instance.
        Each item in the events list is a dictionary with 4 keys:
            begin: The timestamp at the start of the event (uses the same timestamp representation as the mag data)
            end: The timestamp at the end of the event (uses the same timestamp representation as the mag data)
            probability: Probability of detection (0-1)
            detection_type: "vehicle" or "low_prob_vehicle"
        """
        events = []
        states = list()
        prev_ts = float('NaN')
        for s in data:
            current_ts = float(s["timestamp"])
            if(not math.isnan(prev_ts) and not math.isnan(current_ts)):
                while (current_ts - prev_ts > 1.0):
                    ''' 
                    There is a data gap. Create a data element with NaNs for the missing data and feed it to 
                    the algorithm. The vehicle detection algorithm is thus informed of bad/missing data
                    '''
                    prev_ts = prev_ts + 1
                    missing_data_filler ={"timestamp":"{0}".format(prev_ts), "x":float('NaN'), "y":float('NaN'), "z":float('NaN')}
                    event, state = self.analyze(missing_data_filler)
                    states.append(state)
                    # if event found, add it to the event list
                    if(len(event) > 0):
                        events.append(event)
                        
            event, state = self.analyze(s)
            states.append(state)
            # if event found, add it to the event list
            if(len(event) > 0):
                events.append(event)
            prev_ts = current_ts                  
                
        return events, states

    def analyze_list(self, data):
        """
        analyze_list accepts a list of magnetometer data and returns a list of detected events.
        Each item in the list is a dictionary with 4 keys:
        begin: The timestamp at the start of the event (uses the same timestamp representation as the mag data)
        end: The timestamp at the end of the event (uses the same timestamp representation as the mag data)
        probability: Probability of detection (0-1)
        detection_type: "vehicle" or "low_prob_vehicle"
        """
        events = []
        prev_ts = float('NaN')
        for s in data:
            current_ts = float(s["timestamp"])
            if(not math.isnan(prev_ts) and not math.isnan(current_ts)):
                while (current_ts - prev_ts > 1.0):
                    ''' 
                    There is a data gap. Create a data element with NaNs for the missing data and feed it to 
                    the algorithm. The vehicle detection algorithm is thus informed of bad/missing data
                    '''
                    prev_ts = prev_ts + 1
                    missing_data_filler ={"timestamp":"{0}".format(prev_ts), "x":float('NaN'), "y":float('NaN'), "z":float('NaN')}
                    event, _ = self.analyze(missing_data_filler)
                    # if event found, add it to the event list
                    if(len(event) > 0):
                        events.append(event)
                        
            event, _ = self.analyze(s)
            # if event found, add it to the event list
            if(len(event) > 0):
                events.append(event)
            prev_ts = current_ts                  
        return events

    '''
    .. function: analyze_vehicles

    :synopsis: This function is the top-level function that is the entry point for the validation function when invoked from the Saqia, 
    the continuous data processing service. It accepts a list of magnetometer data and returns a list of detected 
    vehicle events.     
    :Input:
        :data (list):  Magnetometer data with a temporal resolution of 1 second
        Each element of the list is a dictionary with the following fields:
        data_element: {
            "timestamp": the timestamp of the data element in UTC. Represented as number of seconds since Jan 1, 1970
            "x" : "x" component of the temperature-corrected and rotated magnetic field measurement
            "y" : "y" component of the temperature-corrected and rotated magnetic field measurement
            "z" : "z" component of the temperature-corrected and rotated magnetic field measurement

    :Output:
        :events: Type  list 
        Each item in the list is a dictionary with 4 mandatory keys:
            begin: The timestamp at the start of the event (uses the same timestamp representation as the mag data)
            end: The timestamp at the end of the event (uses the same timestamp representation as the mag data)
            probability: Probability of detection (0-1)
            detection_type: "ssc" or "low_prob_ssc"
            There are several optional keys returned with each event. This are currently placeholders and will likely change
            as the algorithm is finalized. The current list of optional keys returned for each event are:
            bz_mag : The magnitude of the Bz excursion during the duration of the event
            bhorz_mag : The magnitude of the horizontal magnetic field during the duration of the event
            cusum_bz : Cumalative sum of Bz that effectively carries out a run-time detrending of Bz.
            p : The rate of increase of bhorz_mag over the duration of the event
        '''
def analyze_vehicles(data):
    vehicle_detector = gmd_vehicle_detection(30, 0.1, 0.1, 0.1)
    events = vehicle_detector.analyze_list(data)
    return events