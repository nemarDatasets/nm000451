"""b3w13 shared helpers: minimal BrainVision (IEEE_FLOAT_32, multiplexed) writer/reader, TSV/JSON writers.
The channel lines carry no unit field (BrainVision default = microvolts) because the releases do not state units;
channels.tsv says units n/a and the README explains this."""
import json, os
import numpy as np


def wjson(p, d):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        json.dump(d, f, indent=2, ensure_ascii=False)
        f.write("\n")


def wtsv(p, cols, rows):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join("n/a" if r.get(c) in (None, "", "nan") else str(r.get(c)) for c in cols) + "\n")


def write_bv(stem, data, sfreq, ch_names, markers=()):
    """data: (n_ch, n_times) -> float32. stem: path without extension. markers: [(type, description, onset_sample0)]"""
    d = np.ascontiguousarray(np.asarray(data, dtype=np.float32).T)  # multiplexed
    base = os.path.basename(stem)
    os.makedirs(os.path.dirname(stem), exist_ok=True)
    d.tofile(stem + ".eeg")
    with open(stem + ".vhdr", "w", encoding="utf-8") as f:
        f.write("Brain Vision Data Exchange Header File Version 1.0\n; Written by b3w13 (NEMAR repackaging)\n\n[Common Infos]\nCodepage=UTF-8\n"
                f"DataFile={base}.eeg\nMarkerFile={base}.vmrk\nDataFormat=BINARY\nDataOrientation=MULTIPLEXED\nNumberOfChannels={len(ch_names)}\n"
                f"SamplingInterval={1e6 / sfreq:.10g}\n\n[Binary Infos]\nBinaryFormat=IEEE_FLOAT_32\n\n[Channel Infos]\n")
        for i, c in enumerate(ch_names, 1):
            f.write(f"Ch{i}={c.replace(',', chr(92) + '1')},,1\n")
    with open(stem + ".vmrk", "w", encoding="utf-8") as f:
        f.write("Brain Vision Data Exchange Marker File, Version 1.0\n\n[Common Infos]\nCodepage=UTF-8\n"
                f"DataFile={base}.eeg\n\n[Marker Infos]\nMk1=New Segment,,1,1,0\n")
        for k, (typ, desc, s0) in enumerate(markers, 2):
            f.write(f"Mk{k}={typ},{desc},{int(s0) + 1},1,0\n")


def read_bv(stem, n_ch):
    x = np.fromfile(stem + ".eeg", dtype="<f4")
    return x.reshape(-1, n_ch).T
