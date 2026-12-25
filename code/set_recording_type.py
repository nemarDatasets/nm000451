#!/usr/bin/env python3
"""Recording type correction (external review by J. Gadonneix, Oct 2026). Idempotent; run from the dataset root (or pass it
as argv[1]); prints what it changed. Text files only.

Issue: RecordingType was 'epoched' although each file is one continuous 60-s segment. Evidence: every EDF is plain EDF
(reserved field blank, i.e. not EDF+D), 60 data records of 1 s, one segment per file (record description: 'the same 60
seconds duration'). BIDS 'epoched' means several fixed-length epochs concatenated; one uninterrupted segment is
'continuous'. -> RecordingType continuous, EpochLength removed, in all 5 ieeg.json; README states it.
"""
import glob, json, os, sys

ROOT = sys.argv[1] if len(sys.argv) > 1 else "."
os.chdir(ROOT)
changed = []


def rd(p):
    return open(p, encoding="utf-8").read()


def wr(p, s):
    if os.path.exists(p) and rd(p) == s:
        return
    open(p, "w", encoding="utf-8", newline="").write(s)
    changed.append(p)


for p in sorted(glob.glob("sub-*/ieeg/*_ieeg.json")):
    d = json.loads(rd(p))
    d["RecordingType"] = "continuous"
    d.pop("EpochLength", None)
    wr(p, json.dumps(d, indent=2, ensure_ascii=False) + "\n")
readme = "README" if os.path.exists("README") else "README.md"
r = rd(readme)
old = "- 207 channels per file, all bipolar derivations"
new = ("- Each file is one uninterrupted 60-s segment (plain EDF, 60 records of 1 s), so `RecordingType` is `continuous`\n"
       "  (it was `epoched` before Oct 2026); the five segments are separate runs, not epochs of one recording.\n" + old)
if "uninterrupted 60-s segment" not in r:
    r = r.replace(old, new, 1)
wr(readme, r)
c = rd("CHANGES")
B = ("  - (Oct 2026, external review by J. Gadonneix) ieeg.json: RecordingType continuous (each file is one uninterrupted 60-s "
     "segment), EpochLength removed.\n")
if B not in c:
    a, b = c.split("\n", 1)
    c = a + "\n" + B + b
wr("CHANGES", c)
print("Files changed:", changed if changed else "nothing (already applied)")
