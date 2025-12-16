import os
from pytz import UTC
import pandas as pd
from magdata_reader import magdata_reader
import datetime
import pathlib
import csv
from vehicle_detection.vehicle_detection import gmd_vehicle_detection as gmd_vd
import plotting.dvf_plot_detections as dvf_plot_detections

from vehicle_detection.vehicle_detection import PREFETCH_DURATION as veh_prefetch_len

def csv_writer(data_list, output_file):
    keys = ["station_stub", "date", "begin", "end", "duration", "probability", "detection_type"]
    with open(output_file, 'w') as outfid:
            if( len(data_list) > 0):
                keys = data_list[0].keys()
            dw = csv.DictWriter(outfid, dialect='excel', lineterminator='\n', fieldnames=keys)
            dw.writeheader()
            for event in data_list:
                dw.writerow(event)

def read_input_magdata_files(magdata_dir, station_name, start_time, end_time):
    start_time_with_prefetch = start_time - datetime.timedelta(seconds = veh_prefetch_len)    
    magdata = magdata_reader.read_magdata_hires(
        start_time_with_prefetch, 
        end_time, station_name, magdata_dir)
    return magdata

def magdata_vehicle_detection(station_name, start_time, end_time, magdata_dir, output_plot_dir):
    # Read input magnetic field data
    magdata = read_input_magdata_files(str(magdata_dir), station_name, start_time, end_time)

    # Perform vehicle detection
    vehicle_detector = gmd_vd(30, 0.1, 0.1, 0.1)
    vehicle_events = vehicle_detector.analyze_list(magdata)

    # Plot detection events
    magdata_df = pd.DataFrame(magdata)
    # Plot detection events on magnetic field data
    region_start = [event["begin"] for event in vehicle_events]
    region_end = [event["end"] for event in vehicle_events]

    for event in vehicle_events:
        date_str = datetime.datetime.fromtimestamp(event["begin"], tz=UTC).strftime("%Y%m%d")
        event["station_stub"] = station_name
        event["date"] = date_str
        event["start_time"] = datetime.datetime.fromtimestamp(event["begin"], tz=UTC).strftime("%H:%M:%S")
        event["duration"] = event["end"] - event["begin"]

        plot_start_timeoffset_sec = 180
        plot_end_timeoffset_sec = 180
        
        dvf_plot_detections.plot_station_magdata_annotated(
            magdata_df,
            station_name,
            output_plot_dir = output_plot_dir,
            region_start=region_start,
            region_end=region_end,
            plot_start_ts = event["begin"] - plot_start_timeoffset_sec,
            plot_end_ts = event["end"] + plot_end_timeoffset_sec
        )
    return vehicle_events

if __name__ == "__main__":
    start_data_time = datetime.datetime(2025, 11, 10, 1, 0, 0, tzinfo=UTC)
    end_data_time = datetime.datetime(2025, 11, 10, 23, 59, 59, tzinfo=UTC)
    project_root = pathlib.Path(__file__).resolve().parents[1]
    magdata_dir = project_root / "examples"
    input_dir = magdata_dir / "input"
    output_dir = project_root / "outputs"
    plot_output_dir = output_dir / "plots" 
    station_name = "DASI_Haystack"
    output_file = output_dir / "dasi_vehicle_detections.csv"

    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(plot_output_dir, exist_ok=True)
    # Run vehicle detection
    vehicle_events = magdata_vehicle_detection(
        station_name, 
        start_data_time,
        end_data_time, 
        str(input_dir)+ os.sep,
        str(plot_output_dir)+ os.sep)
    
    # Write detection events to CSV
    csv_writer(vehicle_events, output_file)

