# Vehicle Noise Detector for Magnetic Field Datasets

Detection of noise contamination in magnetic field data due to passing vehicles.

## Overview
The Vehicle Noise Detector for Magnetic Field Datasets is a Python tool for detecting
environmental disturbances in magnetic field data observed at a 1 Hz cadence.

## Features
- **Data Validation**: Analyze magnetic field data and detect environmental contaminations due to passing vehicles

## File Overview
- `src/magstar_runtest.py` – Main entry point for magnetic field data validation.  
- `src/vehicle_detection/vehicle_detection.py` – Detects disturbances in magnetic field data due to passing vehicles.
- `src/magdata_reader/magdata_reader.py` - Reads magnetic field data from the example input folder
- `src/plotting/dvf_plot_detections.py` - Visualization of the detected vehicle disturbance overlaid on the magnetic field

## Requirements
* Python 3.9+ 
* Pandas

## Installation

-  Clone the repository:

```bash
git clone git@github.com:sudhakapali/magdata_vehicle_detection.git
cd magdata_vehicle_detection
```

-  Install dependencies:

```bash
pip install -r requirements.txt
```

## Quick Start
1. Run from the project root:
```
python ./src/magstar_runtest.py
```
This runs the vehicle detection on the example input data and produces output in the `outputs/` folder.

## Output
Reference output for the example dataset is provided in `examples/expected_output/`.
Generated outputs are written to `outputs/`.

The software produces the following output:
- outputs/dasi_vehicle_detections.csv : A comma-separated text file with the vehicle detections

Example rows from `dasi_vehicle_detections.csv`:

```text
begin	end	probability	detection_type	bhorz_mag	bz_mag	station_stub	date	start_time	duration 
1762748259	1762748272	1	vehicle	6.641847953	5.772854237	DASI_Haystack	20251110	4:17:39	13 
1762748300	1762748309	1	vehicle	7.305482576	4.357192974	DASI_Haystack	20251110	4:18:20	9 
1762780890	1762780908	1	vehicle	2.324007335	9.451913045	DASI_Haystack	20251110	13:21:30	18 
1762781542	1762781557	1	vehicle	12.77492116	9.261647846	DASI_Haystack	20251110	13:32:22	15 
1762790543	1762790557	1	vehicle	29.12054683	10.48497105	DASI_Haystack	20251110	16:02:23	14 
1762792022	1762792034	1	vehicle	22.76068627	8.531743929	DASI_Haystack	20251110	16:27:02	12 
```

- outputs/plots/*.png : Plots to visualize the output of the vehicle detection algorithms
<p>
Example output is provided in the "examples/expected_output" folder for reference:
 <br/>
  <img src="examples/expected_output/plots/anno_magdata_plot_20251110_041439.png"> <br/>
  <img src="examples/expected_output/plots/anno_magdata_plot_20251110_041520.png">  
</p>
<br/>

## License
This project is licensed under the MIT License – see the LICENSE file for details.

## Acknowledgements
This project was funded in part by NASA Grant No. 80NSSC21K0005