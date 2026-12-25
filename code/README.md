# Conversion scripts

- `f2_convert_tdcs.py`, with its helper `b3w13_common.py`: produced version 1.0.0 from the five EDF files of Mendeley Data `10.17632/3krd4hrk86.1`. It masked the patient field and set the day of the header start date to 01, but still kept month, year and clock time.
- `jfb1030_fix_nm000451.py`: set `RecordingType` to `continuous` in the sidecars.

The files in this dataset differ from the direct output of these scripts. In version 1.0.4 the EDF header dates and times were replaced by fixed values (recording field `Startdate X X X X`, start date `01.01.85`, start time `00.00.00`), `acq_time` was set to `n/a`, and the figure and the duplicate EDF copies under `sourcedata/` were left out. That later step has no script here.
