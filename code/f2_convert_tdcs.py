#!/usr/bin/env python3
# Updated from the original October 2026 converter. See code/README.md.
"""F2 d3-mendeley-tdcs-seeg (Mendeley doi:10.17632/3krd4hrk86.1, CC-BY-4.0) -> DERIVATIVE BIDS-iEEG (1 subject, 5 x 60 s bipolar
SEEG segments selected by the authors, without (IED1-4) and during (IED*) tDCS).

SCRUB FIRST (header only; data records byte-identical, sha256 checked before/after):
  EDF patient field (80 B)   -> 'X X X X'
  EDF recording field        -> 'Startdate X X X X'
  EDF date and clock time    -> '01.01.85' and '00.00.00'
  duplicate signal labels (the source EDF carries some bipolar labels twice) -> 2nd occurrence gets the suffix ' #2'
    (16-char EDF label limit checked); whether the duplicated traces are identical is measured and stated.
Only the five source EDFs are needed. Use a fresh output directory. The
curated metadata shipped alongside this script is specific to this release.
Usage: f2_convert_tdcs.py <work_dir> <bids_root>  (writes <work_dir>/F2_CONVERT.json; RT_OK + SCRUB_OK on success)
"""
from pathlib import Path
import glob, hashlib, json, os, re, shutil, sys
from collections import Counter
import numpy as np


W, OUT = sys.argv[1], sys.argv[2]
release = Path(__file__).resolve().parents[1]
if Path(OUT).exists():
    raise FileExistsError("Choose a new output directory")
if not __debug__:
    raise RuntimeError("Conversion requires assertions enabled")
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
    sd = bytes(b[168:176]).decode()
    dd, mm, yy = sd.split(".")
    yyyy = 2000 + int(yy) if int(yy) < 85 else 1900 + int(yy)
    # recording field must be 'Startdate dd-MON-yyyy' only (checked; anything else -> abort, nothing guessed)
    mrec = re.fullmatch(r"([A-Za-z]{9}) (\d\d)-([A-Za-z]{3})-(\d{4})", recf.strip())
    assert mrec and mrec.group(3).upper() == MON[int(mm) - 1] and int(mrec.group(4)) == yyyy and mrec.group(2) == dd, "unexpected recording field layout"
    rep.setdefault("recording_field_first_word_is_startdate", []).append(mrec.group(1).lower() == "startdate")
    b[8:88] = "X X X X".ljust(80).encode("ascii")
    b[88:168] = b"Startdate X X X X".ljust(80)
    b[168:184] = b"01.01.8500.00.00"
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
    # Validate the complete scrubbed file before writing, including reserved
    # header fields, against the reviewed EDF for this exact source version.
    expected = release / Path(outp).relative_to(OUT)
    if expected.is_symlink():
        match = re.fullmatch(r"SHA256E-s[0-9]+--([a-f0-9]{64})[.]edf", expected.readlink().name)
        assert match, "Unexpected annex key"
        digest = match.group(1)
    else:
        digest = sha(expected.read_bytes())
    if sha(b) != digest:
        raise ValueError("Converted EDF differs from the reviewed release")
    Path(outp).write_bytes(b)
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
                             sfreq=nsamp[0], data_sha256=data_sha_after, data_sha_equal=True,
                             fixed_start=True, duplicates=dups))
    scans.append(dict(filename=f"ieeg/{stem}_ieeg.edf", acq_time="n/a",
                      source_file=os.path.basename(fn), condition="during tDCS" if acq == "tDCS" else "without tDCS"))
    if labels_ref is None:
        labels_ref = new
    assert new == labels_ref, "channel sets differ between files"
    # Use the reviewed sidecars, including channel quality flags and the
    # electrode inventory curated after the original conversion.
    for suffix in ("_ieeg.json", "_channels.tsv"):
        sidecar = Path(f"sub-{SUB}/ieeg/{stem}{suffix}")
        shutil.copyfile(release / sidecar, Path(OUT) / sidecar)

for name in ("participants.json", "participants.tsv", "README.md", "CHANGES",
             "LICENSE", "dataset_description.json", ".gitattributes",
             f"sub-{SUB}/sub-{SUB}_scans.json"):
    shutil.copyfile(release / name, Path(OUT) / name)
for sidecar in (release / f"sub-{SUB}/ieeg").glob("*_space-Other_*"):
    if sidecar.suffix in (".tsv", ".json"):
        shutil.copyfile(sidecar, Path(OUT) / sidecar.relative_to(release))

with open(f"{OUT}/sub-{SUB}/sub-{SUB}_scans.tsv", "w") as g:
    g.write("filename\tacq_time\tsource_file\tcondition\n")
    for s in sorted(scans, key=lambda r: r["filename"]):
        g.write(f"{s['filename']}\t{s['acq_time']}\t{s['source_file']}\t{s['condition']}\n")
# Include the referenced documentation and quality report for these exact EDFs.
for folder in ("code", "derivatives/neuralreport"):
    for src in (release / folder).iterdir():
        if src.is_file() and src.suffix in (".py", ".md", ".html", ".json"):
            dest = Path(OUT) / src.relative_to(release)
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, dest)

# ---- scrub verification: header and file name tokens, all files, names + bytes ----
toks = sorted(t for t in TOKENS if len(t) >= 3 and t not in ("x",))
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
import mne
mne.set_log_level("ERROR")
rt = True
for fn, (acq, run) in MAP:
    a = mne.io.read_raw_edf(fn, preload=True, verbose="ERROR")
    bb = mne.io.read_raw_edf(f"{OUT}/sub-{SUB}/ieeg/sub-{SUB}_task-{TASK}_acq-{acq}_run-{run}_ieeg.edf", preload=True, verbose="ERROR")
    ok = bool(np.array_equal(a.get_data(), bb.get_data())) and bb.info["sfreq"] == 1024.0 and bb.n_times == a.n_times
    md = bb.info["meas_date"]; si = bb.info.get("subject_info") or {}
    ok_hdr = (md is not None and md.isoformat() == "1985-01-01T00:00:00+00:00" and len(bb.annotations) == 0) and not any(str(v).lower() in TOKENS for v in si.values())
    ok = bool(ok); ok_hdr = bool(ok_hdr)
    rep["files"][[x["source"] for x in rep["files"]].index(os.path.basename(fn))].update(rt_equal=ok, fixed_header=ok_hdr,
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
