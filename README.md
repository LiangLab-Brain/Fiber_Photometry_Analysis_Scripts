# Fiber Photometry Analysis

Use these MATLAB scripts with 20 Hz recordings from fear conditioning or extinction sessions.

## Requirements

- MATLAB with `readmatrix` and `exportgraphics`
- Statistics and Machine Learning Toolbox for both scripts
- Signal Processing Toolbox for the extinction script

## Prepare the CSV files

Use one CSV file per mouse per session. Name each file after the animal ID, such as `7.csv`. Keep fear conditioning and extinction data in separate folders, with one subfolder for each group.

| CSV column | Contents |
| --- | --- |
| 2 | 410 nm reference fluorescence |
| 3 | 470 nm GCaMP fluorescence |
| 5 | Session and event markers |

For fear conditioning, provide five separate nonzero marker pulses. Pulses 2–4 mark footshock onsets. For extinction, use marker value `1` at the start of the session and include 45 minutes of recording from that point.

## Configure and run

1. Open the fear conditioning or extinction `.m` script in MATLAB, depending on the session you want to analyze.
2. Set `group1_path` and `group2_path` to the LC and IL CSV folders, respectively. Include a trailing folder separator in both paths.
3. Set `group1_list` and `group2_list` to the animal IDs to include. Set `Data_path` to an existing, writable folder for the group figures.
4. Click **Run** in the MATLAB Editor. Check the Command Window for any files or animals that could not be processed.

## Find the outputs

Excel tables are saved in the respective group CSV folders. Group figures are saved to `Data_path`.

| Session | Excel files | Figure basename |
| --- | --- | --- |
| Fear conditioning | `Group_<group>_Summary.xlsx` | `GroupCompare_ShockAverageTrace` |
| Extinction | `Group_<group>_Transient.xlsx`, `Group_<group>_Summary.xlsx` | `GroupCompare_AverageTrace` |

In the supplied scripts, `<group>` is `lc` or `il`. To use the 10–45 min extinction results, filter the `Period` column to `Late`.
