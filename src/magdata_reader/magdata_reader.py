import os
import pandas as pd
import datetime
from pytz import UTC


def read_magdata(magfile):
    with open(magfile, "r") as f:
        station_magdata = pd.read_csv(f, parse_dates=["Timestamp"])
        magdata = pd.DataFrame()
        magdata["timestamp"] = station_magdata['Timestamp'].apply(lambda ts : ts.timestamp())
        magdata["x"] = station_magdata["X"]
        magdata["y"] = station_magdata["Y"]
        magdata["z"] = station_magdata["Z"]       
    return magdata

def get_hires_magdata_filename(start_time, station_name, magdata_dir):
    date_stub = start_time.strftime("%Y%m%d")
    filename = magdata_dir + os.sep + station_name + "_" + date_stub + ".csv"
    return filename

def read_magdata_hires(start_time, end_time, station_name, magdata_dir):
    magdata = list()
    # get the start date
    # end the end date
    # compute number of days.
    # read magdata file. band limit by date range. append to magdata list
    file_start_time = start_time
    data_pending = (file_start_time <= end_time)
    while (data_pending):
        magfile = get_hires_magdata_filename(file_start_time, station_name, magdata_dir)
        if os.path.isfile(magfile) is True:
            magdata_df = read_magdata(magfile)
            #df_timestamps = pd.to_datetime(df['Timestamp'], utc=True)
            #df['ts'] = df_timestamps
            #df = df.set_index('ts')
            df_idx_start = magdata_df['timestamp'] >= start_time.timestamp()
            df_idx_end = magdata_df['timestamp'] <= end_time.timestamp()
            nsecs = (df_idx_end & df_idx_start)
            df_filtered = magdata_df[nsecs]
            magdata_buf = df_filtered.to_dict('records')
            magdata.extend(magdata_buf)
        file_start_time = datetime.datetime(file_start_time.year, file_start_time.month, file_start_time.day, tzinfo=UTC) + datetime.timedelta(days=1)
        data_pending = (file_start_time <= end_time)
    mag_df = pd.DataFrame(magdata)
    sm_df = pd.DataFrame()
    sm_df =  mag_df
    magdata = sm_df.to_dict('records')
    return magdata
