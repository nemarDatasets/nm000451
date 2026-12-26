# Conversion scripts

Run `python f2_convert_tdcs.py WORK OUTPUT` with NumPy and MNE installed. Place the five Mendeley Data V1 EDFs under `WORK/extracted/IED during and outside tDCS/`. Use a new output directory outside the repository. Keep the source archive and the work directory private.

The October 2026 converter masked the patient field but retained month, year and clock time. The released EDFs have used fixed timestamps since 1.0.4. The revised script applies that convention before writing any EDF. It sets the patient and recording fields to `X X X X` and `Startdate X X X X`, uses `01.01.85` and `00.00.00`, and writes `n/a` for scan times. It also distinguishes repeated channel labels. It checks the signal bytes before and after conversion and verifies each complete EDF against the corresponding released file or its Git annex SHA-256 key.

Run the script from this distribution with its curated sidecars, documentation and NeuralReport available. It reuses those files for the verified recordings and writes its comparison report in WORK. It does not copy the archive, original EDFs or electrode figure into OUTPUT.

`set_recording_type.py` documents the earlier correction to continuous segments. The current sidecars already include that correction.
