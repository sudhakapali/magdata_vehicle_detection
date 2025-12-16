import numpy as np
from pytz import UTC
import datetime
import matplotlib.pyplot as plt
from os import path, mkdir
from matplotlib import dates as mdates

def plot_station_magdata_annotated(mag_station_data, station_name, output_plot_dir, 
                                   region_start=[0], region_end=[100], plot_start_ts=0, plot_end_ts=86400):
    fig, axes = plt.subplots(3, sharex=True, figsize=(8, 4))
    axes[2].set_xlabel('Time (UT)')
    axes[0].set_ylabel('B_x (nT)')
    axes[1].set_ylabel('B_y (nT)')
    axes[2].set_ylabel('B_z (nT)')

    start_time = datetime.datetime.fromtimestamp(mag_station_data["timestamp"][0], tz=UTC )
    datestub = start_time.strftime("%m/%d/%Y")

    plot_magdata = mag_station_data.loc[(mag_station_data["timestamp"] >= plot_start_ts) & (mag_station_data["timestamp"] < plot_end_ts)]
    bx = plot_magdata["x"]
    by = plot_magdata["y"]
    bz = plot_magdata["z"]
    
    timestamps = plot_magdata["timestamp"]
    date_vals = list(map(lambda ts: datetime.datetime.fromtimestamp(ts, tz=UTC ), timestamps))

    axes[0].plot(date_vals, bx, label='X (North)')
    axes[0].xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
    axes[1].plot(date_vals, by, label='Y (East)')
    axes[1].xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))

    axes[2].plot(date_vals, bz, label='Z (Vertical Down)')
    axes[2].xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
    
    for annotate_start, annotate_end in zip(region_start, region_end):
        if((annotate_start > plot_start_ts) and (annotate_end < plot_end_ts)):
            ann_date_vals = list(datetime.datetime.fromtimestamp(ts, tz=UTC ) for ts in np.arange(annotate_start, annotate_end))
            y_lim = axes[0].get_ylim()
            axes[0].fill_between(ann_date_vals, y_lim[0], y_lim[1], alpha=0.3, color='r')
            y_lim = axes[1].get_ylim()
            axes[1].fill_between(ann_date_vals, y_lim[0], y_lim[1], alpha=0.3, color='r')
            y_lim = axes[2].get_ylim()
            axes[2].fill_between(ann_date_vals, y_lim[0], y_lim[1], alpha=0.3, color='r')
    
    fig.suptitle("Magnetic Field Data at " + station_name + " on " + datestub)
    plot_file = output_plot_dir + 'anno_magdata_plot_' + date_vals[0].strftime("%Y%m%d_%H%M%S") + '.png'
    plt.tight_layout()
    #plt.show()
    plt.legend()
    plt.savefig(plot_file)
    plt.close()


