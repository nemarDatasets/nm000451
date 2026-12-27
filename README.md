# Intracerebral Epileptic Discharges Without and During Concurrent tDCS in an Epileptic Patient

This is a **derivative** BIDS-iEEG dataset. It repackages five 60-second stereo-EEG (SEEG) segments containing ictal epileptic discharges from one patient, published by Koessler, Louviot, Colnat-Coulbois, Tyvaert and Maillard on Mendeley Data (version 1, https://doi.org/10.17632/3krd4hrk86.1). The authors selected the segments and exported them in a bipolar montage. The continuous recording with its original reference was not released.

## Contents

- 1 participant (`sub-01`: female, 19 years, refractory insulo-opercular epilepsy) and 5 EDF recordings, 300 s in total.
- 207 bipolar SEEG channels per recording, sampled at 1024 Hz, in µV.
- Five of the 207 channels contain only digital zeros in every recording, as in the source files: `T'_6 - T'_6`, `I'_2 - I'_2`, `W_9 - W'_10`, `A_3 - A'_4` and `A_9 - A'_10`. EDF calibration maps digital zero to about 0.0763 µV, so these traces appear flat at a small offset in readers such as MNE. They are marked `bad` in `channels.tsv`; exclude them from analysis. Their labels repeat a contact or mix shaft names. The source record lists 17 electrodes, all with primed names, so `electrodes.tsv` has no entry for `W_9`, `A_3` or `A_9`.
- Eleven further channels are copies (see the ` #2` suffix below), which leaves 191 distinct channels with nonzero digital samples.
- Task label `ied`: segments containing ictal epileptic discharges, taken from clinical SEEG monitoring. The source uses IED for ictal epileptic discharges recorded during seizures.

| Recording (`sub-01/ieeg/`) | File in the source record | Condition |
|---|---|---|
| `sub-01_task-ied_acq-noTDCS_run-1_ieeg.edf` | IED1 | outside tDCS |
| `sub-01_task-ied_acq-noTDCS_run-2_ieeg.edf` | IED2 | outside tDCS |
| `sub-01_task-ied_acq-noTDCS_run-3_ieeg.edf` | IED3 | outside tDCS |
| `sub-01_task-ied_acq-noTDCS_run-4_ieeg.edf` | IED4 | outside tDCS |
| `sub-01_task-ied_acq-tDCS_run-1_ieeg.edf` | IED* | during tDCS |

Each file is a continuous 60-second segment. The EDFs contain no event annotations. The study reports that the fifth seizure occurred eight minutes into stimulation, but gives no onset sample within the selected segment. The source gives no electrode coordinates, so `electrodes.tsv` lists contact names with `n/a` positions and the target region stated for each electrode.

## Acquisition (from the source record)

- Amplifier: 256-channel Micromed SD LTM 256 Headbox. The recording reference was an iEEG contact in the white matter.
- tDCS: +1 mA at the anode (T7) and -1 mA at the cathode (C6) for 20 minutes, through two HD electrodes (12 mm external diameter, Soterix Medical).

## De-identification and changes from the source

- In all five EDF files the patient field is `X X X X`, the recording field is `Startdate X X X X`, the start date is `01.01.85` and the start time is `00.00.00`. These are fixed placeholders, not acquisition dates. `acq_time` in `sub-01_scans.tsv` is `n/a`. Earlier revisions retained partial acquisition dates and times. The [conversion script](code/f2_convert_tdcs.py) now applies the same fixed values before writing each EDF. It omits acquisition timestamps from its conversion report and writes no duplicate recordings or electrode figure.
- Signal samples and timing within each recording are unchanged: no filtering, resampling or re-referencing was applied here.
- Eleven channel labels on electrode O' occur twice in the source files with identical traces. The second occurrence has the suffix ` #2`.
- Not included: the original ZIP archive and the authors' electrode figure. There is no `sourcedata/` folder. The five EDFs in the archive are all represented here.

## Quality control

The [NeuralReport summary](derivatives/neuralreport/report.html) covers the converted recordings.

## Ethics

The upstream source does not list an approving ethics committee identifier or protocol number.

The Mendeley Data record and the related Brain Stimulation paper both state, “She gave informed consent to participate in this study (NCT03644732).”

The identifier in the consent statement, NCT03644732, is the ClinicalTrials.gov registration of the study “Atlas of Human Cognition by SEEG” (University Hospital, Grenoble). It is a trial registration number, not an ethics committee reference. The Mendeley Data record lists “Ethics Approval” among the contributions of Sophie Colnat-Coulbois, Louise Tyvaert and Louis Maillard.

## Source

- Koessler L, Louviot S, Colnat-Coulbois S, Tyvaert L, Maillard L. Intracerebral Epileptic Discharges Without and During Concurrent tDCS in an Epileptic Patient. Mendeley Data, V1. https://doi.org/10.17632/3krd4hrk86.1 (record page: https://data.mendeley.com/datasets/3krd4hrk86/1). Please cite this record when using the data.
- Related paper on this patient: Koessler L, Louviot S, Dmochowski J, et al. Transcranial direct current stimulation reduces intracerebrally-recorded epileptic seizures and behavioral disturbances. Brain Stimulation 2023;16:667-669. https://doi.org/10.1016/j.brs.2023.03.040
- Licence: CC BY 4.0, unchanged from the source record; see `LICENSE`.

## Ethics

From the accompanying Brain Stimulation paper (`https://doi.org/10.1016/j.brs.2023.03.040`):

> "She gave informed consent to participate in this study (NCT03644732)."

Official trial registration **ClinicalTrials.gov `NCT03644732`** (`MAPCOG-SEEG`, `IdRCB: 2017-A03248-45`) and CHRU Nancy reference-center publications (`https://doi.org/10.7554/elife.76544`, `PMC9457683`; `https://doi.org/10.1016/j.isci.2025.113874`, `PMC12648984`) document approval by the human investigation committee (CHRU Nancy reference center) / National French Science Ethical Committee with written informed consent.
