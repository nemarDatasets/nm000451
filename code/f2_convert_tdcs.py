#!/usr/bin/env python3
# Shipped Oct 2026 (external review): the converter used for this dataset (copy of utilities/f2_convert_tdcs.py).
# The released tree = this output + code/jfb1030_fix_nm000451.py (RecordingType continuous).
"""F2 d3-mendeley-tdcs-seeg (Mendeley doi:10.17632/3krd4hrk86.1, CC-BY-4.0) -> DERIVATIVE BIDS-iEEG (1 subject, 5 x 60 s bipolar
SEEG segments selected by the authors, without (IED1-4) and during (IED*) tDCS).

SCRUB FIRST (header only; data records byte-identical, sha256 checked before/after):
  EDF patient field (80 B)   -> 'X X X X'
  EDF recording field (80 B) -> 'Startdate 01-<MON>-<YYYY>' (day -> 01, month/year kept; nothing else kept)
  EDF startdate dd.mm.yy     -> 01.mm.yy (start time kept)
  duplicate signal labels (the source EDF carries some bipolar labels twice) -> 2nd occurrence gets the suffix ' #2'
    (16-char EDF label limit checked); whether the duplicated traces are identical is measured and stated.
No identifier is ever written in clear by this script: the patient-field tokens are read from the original header at run
time and used only to scan the output tree (file names + all bytes of every file). The original EDFs, the source zip and the
original figure file name are NOT shipped; the figure is shipped byte-identical under a neutral name.
Usage: f2_convert_tdcs.py <work_dir> <bids_root>  (writes <work_dir>/F2_CONVERT.json; RT_OK + SCRUB_OK on success)
"""
import glob, hashlib, json, os, re, shutil, sys
from collections import Counter
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from b3w13_common import wjson, wtsv  # noqa: E402

W, OUT = sys.argv[1], sys.argv[2]
SRCD = os.path.join(W, "extracted", "IED during and outside tDCS")
SUB, TASK = "01", "ied"
MON = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"]
rep = {"files": []}
sha = lambda b: hashlib.sha256(b).hexdigest()

# file -> (acq, run): file names state IED1-4 = outside tDCS, IED* = during tDCS (record description)
MAP = []
for fn in sorted(glob.glob(os.path.join(SRCD, "IED*-bipol_Segment_1.edf"))):
    b = os.path.basename(fn)
    m = re.match(r"IED(\d|\*)-bipol_Segment_1\.edf$", b)
    assert m, b
    MAP.append((fn, ("tDCS", 1) if m.group(1) == "*" else ("noTDCS", int(m.group(1)))))
assert len(MAP) == 5 and sorted(r for _, (a, r) in MAP if a == "noTDCS") == [1, 2, 3, 4]

TOKENS = set()
os.makedirs(f"{OUT}/sub-{SUB}/ieeg", exist_ok=True)
labels_ref = None; scans = []
for fn, (acq, run) in MAP:
    b = bytearray(open(fn, "rb").read())
    hlen = int(b[184:192]); ns = int(b[252:256])
    assert bytes(b[0:8]).strip() == b"0" and hlen == 256 * (ns + 1)
    data_sha_before = sha(bytes(b[hlen:]))
    pat = bytes(b[8:88]).decode("latin1"); recf = bytes(b[88:168]).decode("latin1")
    for t in re.findall(r"[A-Za-z]{3,}", pat):
        TOKENS.add(t.lower())
    sd = bytes(b[168:176]).decode(); stt = bytes(b[176:184]).decode()
    dd, mm, yy = sd.split(".")
    yyyy = 2000 + int(yy) if int(yy) < 85 else 1900 + int(yy)
    # recording field must be 'Startdate dd-MON-yyyy' only (checked; anything else -> abort, nothing guessed)
    mrec = re.fullmatch(r"([A-Za-z]{9}) (\d\d)-([A-Za-z]{3})-(\d{4})", recf.strip())
    assert mrec and mrec.group(3).upper() == MON[int(mm) - 1] and int(mrec.group(4)) == yyyy and mrec.group(2) == dd, "unexpected recording field layout"
    rep.setdefault("recording_field_first_word_is_startdate", []).append(mrec.group(1).lower() == "startdate")
    b[8:88] = "X X X X".ljust(80).encode("ascii")
    b[88:168] = f"Startdate 01-{MON[int(mm) - 1]}-{yyyy}".ljust(80).encode("ascii")
    b[168:176] = f"01.{mm}.{yy}".encode("ascii")
    # labels
    labs = [bytes(b[256 + i * 16: 256 + (i + 1) * 16]).decode("latin1").strip() for i in range(ns)]
    seen = Counter(); new = []
    for l in labs:
        seen[l] += 1
        new.append(l if seen[l] == 1 else f"{l} #{seen[l]}")
    assert all(len(x.encode("latin1")) <= 16 for x in new) and len(set(new)) == ns
    for i, l in enumerate(new):
        b[256 + i * 16: 256 + (i + 1) * 16] = l.ljust(16).encode("latin1")
    data_sha_after = sha(bytes(b[hlen:]))
    assert data_sha_before == data_sha_after
    stem = f"sub-{SUB}_task-{TASK}_acq-{acq}_run-{run}"
    outp = f"{OUT}/sub-{SUB}/ieeg/{stem}_ieeg.edf"
    open(outp, "wb").write(bytes(b))
    # duplicate-label trace comparison (digital values)
    nrec = int(b[236:244]); nsamp = [int(bytes(b[256 + ns * 216 + i * 8: 256 + ns * 216 + (i + 1) * 8])) for i in range(ns)]
    assert len(set(nsamp)) == 1
    dig = np.frombuffer(bytes(b[hlen:]), dtype="<i2").reshape(nrec, ns, nsamp[0]).transpose(1, 0, 2).reshape(ns, -1)
    dups = {}
    for i, l in enumerate(new):
        if " #" in l:
            j = labs.index(labs[i])
            dups[l] = {"first_index": j, "second_index": i, "identical": bool(np.array_equal(dig[i], dig[j])),
                       "corr": float(np.corrcoef(dig[i].astype(float), dig[j].astype(float))[0, 1]) if dig[i].std() and dig[j].std() else None}
    rep["files"].append(dict(source=os.path.basename(fn), bids=os.path.basename(outp), acq=acq, run=run, n_channels=ns, n_records=nrec,
                             sfreq=nsamp[0], data_sha256=data_sha_after, data_sha_equal=True, start_time=stt,
                             date_kept=f"{yyyy}-{mm}-01", duplicates=dups))
    scans.append(dict(filename=f"ieeg/{stem}_ieeg.edf", acq_time=f"{yyyy}-{mm}-01T{stt.replace('.', ':')}",
                      source_file=os.path.basename(fn), condition="during tDCS" if acq == "tDCS" else "without tDCS"))
    if labels_ref is None:
        labels_ref = new
    assert new == labels_ref, "channel sets differ between files"
    # sidecars
    phys = [bytes(b[256 + ns * 96 + i * 8: 256 + ns * 96 + (i + 1) * 8]).decode("latin1").strip() for i in range(ns)]
    wjson(f"{OUT}/sub-{SUB}/ieeg/{stem}_ieeg.json", {
        "TaskName": TASK,
        "TaskDescription": "Resting clinical SEEG monitoring; 60-s segments containing epileptic discharges selected by the authors, " + ("during concurrent tDCS (file IED* in the deposit)." if acq == "tDCS" else f"outside tDCS (file IED{run} in the deposit)."),
        "SamplingFrequency": float(nsamp[0]), "PowerLineFrequency": "n/a", "SoftwareFilters": "n/a", "HardwareFilters": "n/a",
        "Manufacturer": "Micromed", "ManufacturersModelName": "SD LTM 256 Headbox (256-channel amplifier)",
        "iEEGReference": "Bipolar derivations between adjacent contacts of the same electrode, as exported by the authors (e.g. \"S'_1 - S'_2\"). Recording reference (record description): an iEEG contact located in the white matter.",
        "SEEGChannelCount": ns, "ECOGChannelCount": 0, "EEGChannelCount": 0, "EOGChannelCount": 0, "ECGChannelCount": 0, "EMGChannelCount": 0, "MiscChannelCount": 0, "TriggerChannelCount": 0,
        "RecordingDuration": nrec * 1.0, "RecordingType": "continuous",  # Oct 2026: was epoched (one uninterrupted segment per file)
        "iEEGPlacementScheme": "Depth electrodes A', B', C', P' (temporal pole, mesial and neocortical temporal lobe); H', I', L', O', R', S', T' (insular cortex and operculum); G', J', K', M', W', X' (mesial and neocortical frontal lobe), as stated in the record description.",
        "ElectricalStimulation": acq == "tDCS",
        "ElectricalStimulationParameters": ("Transcranial direct current stimulation: +1 mA at the anode (T7 scalp position), -1 mA at the cathode (C6 scalp position), 20 min total duration, two HD electrodes (12 mm external diameter, Soterix Medical), impedance < 5 kOhm (record description). Segment selected during tDCS." if acq == "tDCS" else "n/a (segment outside tDCS)")})
    wtsv(f"{OUT}/sub-{SUB}/ieeg/{stem}_channels.tsv", ["name", "type", "units", "low_cutoff", "high_cutoff", "reference", "group", "status", "status_description"],
         [dict(name=l, type="SEEG", units="µV" if phys[i] in ("µV", "uV") else phys[i], low_cutoff="n/a", high_cutoff="n/a", reference="bipolar",
               group=l.split("_")[0], status="good",
               status_description=(f"second channel with the label '{labs[i]}' in the source EDF; trace {'identical to' if dups[l]['identical'] else 'differs from'} the first one" if l in dups else "n/a"))
          for i, l in enumerate(new)])

# electrodes: contact names from the bipolar labels; no coordinates released
contacts = []
for l in labels_ref:
    base = l.split(" #")[0]
    for c in [x.strip() for x in base.split(" - ")]:
        if c not in contacts:
            contacts.append(c)
TARGET = {}
for g, t in ((["A'", "B'", "C'", "P'"], "temporal pole, mesial and neocortical temporal lobe"),
             (["H'", "I'", "L'", "O'", "R'", "S'", "T'"], "insular cortex and operculum"),
             (["G'", "J'", "K'", "M'", "W'", "X'"], "mesial and neocortical frontal lobe")):
    for s in g:
        TARGET[s] = t
wtsv(f"{OUT}/sub-{SUB}/ieeg/sub-{SUB}_space-Other_electrodes.tsv", ["name", "x", "y", "z", "size", "group", "target_stated"],
     [dict(name=c, x="n/a", y="n/a", z="n/a", size="n/a", group=c.split("_")[0], target_stated=TARGET.get(c.split("_")[0], "n/a")) for c in contacts])
wjson(f"{OUT}/sub-{SUB}/ieeg/sub-{SUB}_space-Other_coordsystem.json", {
    "iEEGCoordinateSystem": "Other", "iEEGCoordinateUnits": "n/a",
    "iEEGCoordinateSystemDescription": "No contact coordinates were released. Contact names are taken from the bipolar channel labels; target_stated is the per-electrode target from the Mendeley record description (electrode level, not a per-contact anatomical label). Electrode entry points are shown in sourcedata/figure2_electrode_positions.jpg (authors' figure)."})
wjson(f"{OUT}/sub-{SUB}/ieeg/sub-{SUB}_space-Other_electrodes.json", {
    "SpatialReference": "none: no electrode coordinates are included in the source release (x, y, z = n/a)",
    "target_stated": {"Description": "Target region of the electrode (shaft) as stated in the Mendeley record description; not a per-contact label"},
    "group": {"Description": "electrode (shaft) name"}})
with open(f"{OUT}/sub-{SUB}/sub-{SUB}_scans.tsv", "w") as g:
    g.write("filename\tacq_time\tsource_file\tcondition\n")
    for s in sorted(scans, key=lambda r: r["filename"]):
        g.write(f"{s['filename']}\t{s['acq_time']}\t{s['source_file']}\t{s['condition']}\n")
wjson(f"{OUT}/sub-{SUB}/sub-{SUB}_scans.json", {
    "acq_time": {"Description": "EDF start date/time; the day of month is set to 01 for de-identification (year, month and time of day kept)"},
    "source_file": {"Description": "file name in the deposit zip 'IED during and outside tDCS.zip'"},
    "condition": {"Description": "per the record: IED1-4 outside tDCS, IED* during tDCS"}})
wtsv(f"{OUT}/participants.tsv", ["participant_id", "sex", "age", "diagnosis"], [dict(participant_id=f"sub-{SUB}", sex="F", age=19, diagnosis="refractory insulo-opercular epilepsy")])
wjson(f"{OUT}/participants.json", {"sex": {"Description": "record description ('female')", "Levels": {"F": "female"}},
                                   "age": {"Description": "record description ('19 yo')", "Units": "year"},
                                   "diagnosis": {"Description": "record description"}})

# sourcedata: authors' figure only, byte-identical, neutral name (original file name carries a name-derived token)
os.makedirs(f"{OUT}/sourcedata", exist_ok=True)
figs = glob.glob(os.path.join(W, "sourcedata_dl", "*.jpg")); assert len(figs) == 1
FIGTOK = os.path.basename(figs[0]).split("_Figure")[0]
shutil.copyfile(figs[0], f"{OUT}/sourcedata/figure2_electrode_positions.jpg")
rep["figure_sha256"] = sha(open(figs[0], "rb").read())

AUTH = ["Laurent Koessler", "Samuel Louviot", "Sophie Colnat-Coulbois", "Louise Tyvaert", "Louis Maillard"]
wjson(f"{OUT}/dataset_description.json", {
    "Name": "Intracerebral epileptic discharges without and during concurrent tDCS in an epileptic patient (bipolar SEEG segments, derivative)",
    "BIDSVersion": "1.10.0", "DatasetType": "derivative", "License": "CC-BY-4.0", "Authors": AUTH,
    "HowToAcknowledge": "Cite the data: Koessler, L. et al. (2023), 'Intracerebral Epileptic Discharges Without and During Concurrent tDCS in an Epileptic Patient', Mendeley Data, V1, doi:10.17632/3krd4hrk86.1.",
    "Funding": ["DrEAM (City College of New York; Universite de Lorraine)", "PhD grant, Conseil regional du Grand Est"],
    "EthicsApprovals": ["n/a (record: informed consent; clinical trial NCT03644732)"],
    "ReferencesAndLinks": ["https://doi.org/10.17632/3krd4hrk86.1", "https://clinicaltrials.gov/study/NCT03644732"],
    "SourceDatasets": [{"DOI": "doi:10.17632/3krd4hrk86.1", "URL": "https://data.mendeley.com/datasets/3krd4hrk86/1", "Version": "1"}],
    "GeneratedBy": [
        {"Name": "Authors' segment selection and bipolar export (data authors)", "Description": "Per the record: five 60-s segments with epileptic discharges, outside (IED1-4) and during tDCS (IED*), selected and exported in a bipolar montage as EDF (1024 Hz). Raw referential recordings not released."},
        {"Name": "NEMAR iEEG repackaging (f2_convert_tdcs.py)", "Version": "1.0.0", "Description": "EDF header de-identification only (patient field, recording field and start date day -> 01; duplicate labels suffixed ' #2'); data records byte-identical (SHA-256 checked). Sidecars added."}]})
README = f"""# Intracerebral epileptic discharges without and during concurrent tDCS (bipolar SEEG segments, derivative)

**This is a DERIVATIVE dataset.** It repackages the five EDF files of the Mendeley Data record
doi:10.17632/3krd4hrk86.1 (Koessler, Louviot, Colnat-Coulbois, Tyvaert, Maillard; Universite de Lorraine / CHU de Nancy;
CC-BY-4.0). These are **five 60-second bipolar SEEG segments selected by the authors** from one patient's intracerebral
monitoring; **the raw (referential, continuous) recording was not released.** Total signal: 5 x 60 s = 300 s.

## From the record description (quoted facts only)
- One patient (female, 19 years) with refractory insulo-opercular epilepsy; informed consent; study NCT03644732.
- Electrodes: A', B', C' and P' targeted the temporal pole and the mesial and neocortical temporal lobe; H', I', L', O', R',
  S' and T' the insular cortex and the operculum; G', J', K', M', W' and X' the mesial and neocortical frontal lobe.
- Recorded at 1024 Hz with a 256-channel amplifier (SD LTM 256 Headbox, Micromed, Italy); reference: an iEEG contact in the
  white matter.
- tDCS: +1 mA at the anode (T7) and -1 mA at the cathode (C6), 20 min, two HD electrodes (12 mm, Soterix Medical), Z < 5 kOhm.
- Five spontaneous seizures occurred over four days; ictal discharges were recorded in S'1-2 to 8-9 and O'5-6 to O'9-10;
  seizure 5 occurred after 8 min of tDCS.
- "Five datasets of ictal epileptic discharges outside (IED1-4) and during tDCS (IED*) were identified and selected ... with
  the same 60 seconds duration (bipolar montage)."

## Layout
- `sub-01/ieeg/sub-01_task-ied_acq-noTDCS_run-1..4_ieeg.edf` = deposit files IED1..IED4 (outside tDCS);
  `sub-01_task-ied_acq-tDCS_run-1_ieeg.edf` = deposit file IED* (during tDCS). Mapping in `sub-01_scans.tsv`.
- {len(labels_ref)} channels per file, all bipolar derivations between adjacent contacts (type SEEG, µV). The EDFs carry no
  annotations, so there are no events files; the discharges are not marked in the release.
- `electrodes.tsv` (space-Other) lists the contact names found in the channel labels with n/a coordinates (none released)
  and the electrode-level target stated by the record. `sourcedata/figure2_electrode_positions.jpg` is the authors' figure
  of electrode positions (byte-identical; renamed).

## Changes made here (CC-BY "indicate if changes were made")
- De-identification of the EDF headers only: patient field -> `X X X X`; recording field -> `Startdate 01-MON-YYYY`; start
  date day -> 01 (year, month and time of day kept). The original headers held identifying fields and full dates, so the
  original EDFs and the original zip are not redistributed here. The SHA-256 of the data records (all bytes after the
  header) is identical before and after for every file (values in the conversion report).
- The source EDFs contain {len(rep['files'][0]['duplicates'])} bipolar labels twice (electrode(s) {', '.join(sorted({k.split('_')[0] for k in rep['files'][0]['duplicates']}))}); the second occurrence is renamed with the suffix ` #2`
  (channels.tsv says whether the two traces are identical). No sample value was changed, no filtering, resampling or
  re-referencing was applied.

## Source and licence
Koessler, L., Louviot, S., Colnat-Coulbois, S., Tyvaert, L., Maillard, L. (2023). Intracerebral Epileptic Discharges Without
and During Concurrent tDCS in an Epileptic Patient. Mendeley Data, V1. doi:10.17632/3krd4hrk86.1. Licence CC-BY-4.0 (kept).
Funding (record): DrEAM (City College of New York, Universite de Lorraine); PhD grant, Conseil regional du Grand Est.
"""
open(f"{OUT}/README", "w").write(README)
open(f"{OUT}/CHANGES", "w").write("1.0.0 2026-10-01\n  - Derivative BIDS-iEEG repackaging (de-identified EDF headers) of Mendeley Data doi:10.17632/3krd4hrk86.1 for NEMAR.\n")

# ---- scrub verification: tokens from the original patient field + figure name token, all files, names + bytes ----
toks = sorted(t for t in TOKENS | {FIGTOK.lower()} if len(t) >= 3 and t not in ("x",))
hits = []
for dp, ds, fs in os.walk(OUT):
    for fn in fs:
        p = os.path.join(dp, fn); low = open(p, "rb").read().lower(); rel = os.path.relpath(p, OUT)
        for k, t in enumerate(toks):
            if t in rel.lower():
                hits.append(f"name:{rel}:tok{k}")
            if t.encode("latin1") in low:
                hits.append(f"bytes:{rel}:tok{k}")
rep["scrub_tokens_n"] = len(toks); rep["scrub_hits"] = hits

# ---- round trip: MNE reads scrubbed EDF == original EDF values; header fields scrubbed ----
import mne, mne_bids
mne.set_log_level("ERROR")
rt = True
for fn, (acq, run) in MAP:
    a = mne.io.read_raw_edf(fn, preload=True, verbose="ERROR")
    # RecordingType 'epoched' makes mne_bids.read_raw_bids refuse; read the BIDS EDF directly with MNE
    bb = mne.io.read_raw_edf(f"{OUT}/sub-{SUB}/ieeg/sub-{SUB}_task-{TASK}_acq-{acq}_run-{run}_ieeg.edf", preload=True, verbose="ERROR")
    ok = bool(np.array_equal(a.get_data(), bb.get_data())) and bb.info["sfreq"] == 1024.0 and bb.n_times == a.n_times
    md = bb.info["meas_date"]; si = bb.info.get("subject_info") or {}
    ok_hdr = (md is None or md.day == 1) and not any(str(v).lower() in TOKENS for v in si.values())
    ok = bool(ok); ok_hdr = bool(ok_hdr)
    rep["files"][[x["source"] for x in rep["files"]].index(os.path.basename(fn))].update(rt_equal=ok, meas_date_day1=ok_hdr,
                                                                                        subject_info_keys=sorted(si.keys()))
    rt = rt and ok and ok_hdr
rep["rt_all"] = rt; rep["hours_signal"] = 5 * 60 / 3600
json.dump(rep, open(f"{W}/F2_CONVERT.json", "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print(json.dumps({k: v for k, v in rep.items() if k != "files"}), "\n", json.dumps([{k: v for k, v in f.items() if k != "duplicates"} for f in rep["files"]])[:3000])
print("dups", json.dumps(rep["files"][0]["duplicates"])[:1500])
if rt and not hits:
    open(f"{W}/RT_OK", "w").write("ok\n"); open(f"{W}/SCRUB_OK", "w").write("ok\n"); print("CONVERT_DONE rt_all true scrub clean")
else:
    print("CONVERT_DONE FAIL rt", rt, "scrub hits", len(hits)); sys.exit(3)
