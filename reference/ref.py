"""Reference fixtures and demo files for pulse.

Runs systole 0.3.5 and sleepecg 0.6.0 on the reference cases, writes the demo files under
data/demo/ and the generated Rust fixture module src/testdata.rs, and
asserts every golden value in the plan before writing anything.

Usage (from the repo root):
    nice <venv>/bin/python reference/ref.py <data dir>

The data dir holds the PhysioNet records f1y01, f1o01 (Fantasia) and nsr001 (nsr2db, .ecg
annotations only) plus systole's rr.txt. Missing Fantasia records are downloaded into it.
"""
import json
import os
import shutil
import sys
import warnings

import numpy as np
import pandas as pd
import scipy.signal as ss
from scipy import interpolate

warnings.filterwarnings("ignore")

import sleepecg  # noqa: E402
import wfdb  # noqa: E402
from systole.correction import correct_rr  # noqa: E402
from systole.detection import ecg_peaks, rr_artefacts  # noqa: E402
from systole.hrv import all_domain, psd  # noqa: E402

DATA = sys.argv[1]
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
DEMO = os.path.join(ROOT, "public", "pulse", "demo")
OUT_RS = os.path.join(ROOT, "apps", "pulse", "src", "testdata.rs")
FS = 250
ST, EN = 30 * 60 * FS, 35 * 60 * FS
FANT_CITE = (
    "Iyengar N, Peng C-K, Morin R, Goldberger AL, Lipsitz LA. Age-related alterations in the "
    "fractal scaling of cardiac interbeat interval dynamics. Am J Physiol 1996;271:R1078-R1084. "
    "Goldberger AL et al. PhysioBank, PhysioToolkit, and PhysioNet. Circulation 2000;101(23):e215-e220."
)


# ---------------------------------------------------------------- metrics (systole, unrounded)
def metrics(rr):
    """The engine's METRICS layout, computed the way systole 0.3.5 does, without its rounding."""
    rr = np.asarray(rr, dtype=float)
    n = len(rr)
    out = [np.nan] * 16
    out[0] = n + 1
    out[1] = rr.sum() / 1000
    if n < 10:
        return out
    d = np.diff(rr)
    out[2] = np.mean(rr)
    out[3] = rr.std(ddof=1)
    out[4] = np.sqrt(np.mean(np.square(d)))
    out[5] = 100 * np.sum(np.abs(d) > 50) / len(d)
    out[6] = np.sqrt(np.std(d) ** 2 * 0.5)
    out[7] = np.sqrt(2 * np.std(rr) ** 2 - 0.5 * np.std(d) ** 2)
    out[15] = np.mean(60000 / rr)
    f, p = psd(rr)
    bands = []
    for lo, hi in [(0.003, 0.04), (0.04, 0.15), (0.15, 0.4)]:
        m = (f >= lo) & (f < hi)
        bands.append((np.trapezoid(x=f[m], y=p[m]) * 1e6, round(f[m][np.argmax(p[m])], 6)))
    out[8], out[9], out[10] = bands[0][0], bands[1][0], bands[2][0]
    out[11] = out[9] / out[10]
    out[12], out[13], out[14] = bands[0][1], bands[1][1], bands[2][1]
    if out[1] < 120:
        out[9] = out[10] = out[11] = np.nan
    # Cross-check against systole's own rounded output.
    s = all_domain(rr)
    s = dict(zip(s.Metric, s.Values))
    for k, i in [("MeanRR", 2), ("SDNN", 3), ("RMSSD", 4), ("pnn50", 5), ("MeanBPM", 15)]:
        assert abs(s[k] - out[i]) <= 1e-6 + 1e-12 * abs(out[i]), (k, s[k], out[i])
    for k, i in [("SD1", 6), ("SD2", 7), ("vlf_power", 8), ("vlf_peak", 12)]:
        assert s[k] == out[i] or abs(s[k] - out[i]) < 1e-9 * abs(out[i]), (k, s[k], out[i])
    if out[1] >= 120:
        for k, i in [("lf_power", 9), ("hf_power", 10), ("lf_hf_ratio", 11), ("lf_peak", 13), ("hf_peak", 14)]:
            assert abs(s[k] - out[i]) < 1e-9 * abs(out[i]), (k, s[k], out[i])
    return out


def flags(rr):
    a = rr_artefacts(np.asarray(rr, dtype=float))
    return (a["missed"] * 1 + a["extra"] * 2 + a["ectopic"] * 4 + a["long"] * 8 + a["short"] * 16).astype(int)


def corrected(rr):
    c, counts = correct_rr(np.asarray(rr, dtype=float), verbose=False)
    return np.asarray(c, dtype=float), [int(x) for x in counts]


def spline(rr):
    t = np.cumsum(rr)
    return interpolate.interp1d(t, rr, kind="cubic")(np.arange(t[0], t[-1], 200.0))


def inject(rr, missed, extra, ectopic):
    """One missed, one extra and one ectopic beat, applied in that order to the evolving series
    (each position refers to the series after the previous step), exactly as the spike did."""
    x = list(map(float, rr))
    x[missed] = x[missed] + x[missed + 1]
    del x[missed + 1]
    e = x[extra]
    x[extra : extra + 1] = [e * 0.4, e * 0.6]
    x[ectopic] *= 0.75
    x[ectopic + 1] *= 1.25
    return np.array(x)


def default_positions(n):
    return (50, 150, 250) if n >= 260 else (n // 6, n // 2, 5 * n // 6)


def refine(ecg, beats, half):
    out = []
    for b in beats:
        lo, hi = max(0, b - half), min(len(ecg), b + half)
        out.append(lo + int(np.argmax(ecg[lo:hi])))
    return np.array(out)


def rmssd(rr):
    return float(np.sqrt(np.mean(np.diff(rr) ** 2)))


# ---------------------------------------------------------------- Fantasia demos
def ensure(rec):
    if not os.path.exists(os.path.join(DATA, rec + ".dat")):
        wfdb.dl_database("fantasia", DATA, records=[rec], annotators=["ecg"])


def resp_peak(resp):
    f, p = ss.welch(resp - resp.mean(), fs=FS, nperseg=FS * 60)
    band = (f > 0.1) & (f < 0.6)
    return float(f[band][p[band].argmax()])


os.makedirs(DEMO, exist_ok=True)
fant = {}
for rec, label in [("f1y01", "Young heart (23)"), ("f1o01", "Older heart (77)")]:
    ensure(rec)
    r = wfdb.rdrecord(os.path.join(DATA, rec))
    a = wfdb.rdann(os.path.join(DATA, rec), "ecg")
    assert r.fs == FS
    sig = dict(zip(r.sig_name, r.p_signal.T))
    age = int(r.comments[0].split("Age:")[1].split()[0])
    sex = r.comments[0].split("Sex:")[1].split()[0]
    ecg, resp = sig["ECG"][ST:EN], sig["RESP"][ST:EN]
    sym = np.array(a.symbol)
    keep = np.isin(sym, list("NSVAJ")) & (a.sample >= ST) & (a.sample < EN)
    ann, annsym = a.sample[keep] - ST, sym[keep]
    head = [
        f"# Fantasia database record {rec}, minutes 30-35 (samples {ST}-{EN - 1}), from PhysioNet.",
        "# Licence: Open Data Commons Attribution License v1.0 (ODC-By 1.0).",
        f"# Citation: {FANT_CITE}",
        f"# fs={FS}",
        f"# age={age} sex={sex}",
    ]
    with open(os.path.join(DEMO, f"{rec}.csv"), "w") as fh:
        fh.write("\n".join(head) + "\necg_mV,resp\n")
        for e, s in zip(ecg, resp):
            fh.write(f"{e:.4f},{s:.4f}\n")
    with open(os.path.join(DEMO, f"{rec}.beats.txt"), "w") as fh:
        fh.write("\n".join(head[:3]) + "\n# Reference beat annotations (sample index from the excerpt start, symbol).\n")
        for s, y in zip(ann, annsym):
            fh.write(f"{s} {y}\n")
    back = pd.read_csv(os.path.join(DEMO, f"{rec}.csv"), comment="#")
    ecg_b, resp_b = back.ecg_mV.to_numpy(), back.resp.to_numpy()
    assert len(ecg_b) == 75000
    assert np.abs(ecg_b - ecg).max() < 1e-9, "ECG must be exact at 4 decimals"
    det = sleepecg.detect_heartbeats(ecg_b, FS)
    ref = refine(ecg_b, det, int(0.1 * FS))
    fant[rec] = dict(label=label, age=age, sex=sex, ecg=ecg_b, resp=resp_b, ann=ann,
                     rr=np.diff(ann) / FS * 1000, det=det, ref=ref, resp_peak=resp_peak(resp_b))

# ---------------------------------------------------------------- systole rr.txt
rr_txt = pd.read_csv(os.path.join(DATA, "rr.txt")).rr.to_numpy(dtype=float)
shutil.copyfile(os.path.join(DATA, "rr.txt"), os.path.join(DEMO, "rr.txt"))

# ---------------------------------------------------------------- nsr2db nsr001 windows
nann = wfdb.rdann(os.path.join(DATA, "nsr001"), "ecg")
nfs = nann.fs
nsym = np.array(nann.symbol)
nb = np.isin(nsym, list("NSVFQAJaejn"))
nsamp = nann.sample[nb]
nrr = np.diff(nsamp) / nfs * 1000
nt = nsamp[1:] / nfs
nsr = {}
for name, st in [("NSR_CLEAN", 7200.0), ("NSR_V", 8760.0)]:
    m = (nt >= st) & (nt < st + 300)
    nsr[name] = nrr[m]

cases = {"RR_TXT": rr_txt, "F1Y01": fant["f1y01"]["rr"], "F1O01": fant["f1o01"]["rr"], **nsr}

# ---------------------------------------------------------------- golden asserts
def close(a, b, nd):
    return round(a, nd) == round(b, nd) or abs(a - b) <= 0.5 * 10 ** -nd + 1e-12


M = {k: metrics(v) for k, v in cases.items()}
g = M["RR_TXT"]
for i, v, nd in [(2, 883.238, 3), (3, 84.691, 3), (4, 45.547, 3), (5, 26.23, 2), (6, 32.205, 3), (7, 115.105, 3),
                 (8, 4063.166, 3), (9, 2339.544, 3), (10, 551.831, 3), (11, 4.24, 2), (12, 0.032, 3), (13, 0.065, 3), (14, 0.311, 3)]:
    assert close(g[i], v, nd), ("rr.txt", i, g[i], v)
assert len(rr_txt) == 245
g = M["F1Y01"]
assert len(cases["F1Y01"]) == 354
for i, v, nd in [(2, 845.616, 3), (3, 82.453, 3), (4, 96.112, 3), (5, 54.391, 3), (6, 67.962, 3), (7, 94.551, 3),
                 (9, 1267.933, 3), (10, 4060.894, 3), (14, 0.316, 3), (11, 0.312, 3)]:
    assert close(g[i], v, nd), ("f1y01", i, g[i], v)
g = M["F1O01"]
assert len(cases["F1O01"]) == 288
for i, v, nd in [(2, 1038.125, 3), (3, 31.526, 3), (4, 15.569, 3), (5, 1.045, 3), (6, 11.003, 3), (7, 43.125, 3),
                 (9, 203.58, 2), (10, 52.412, 3), (14, 0.25, 3), (11, 3.884, 3)]:
    assert close(g[i], v, nd), ("f1o01", i, g[i], v)
assert close(fant["f1y01"]["resp_peak"], 0.317, 3) and close(fant["f1o01"]["resp_peak"], 0.250, 3)

tol = int(0.05 * FS)
for rec, n, rm in [("f1y01", 355, 96.39), ("f1o01", 289, 15.70)]:
    d, a = fant[rec]["det"], fant[rec]["ann"]
    assert len(d) == n, (rec, len(d))
    se = (np.abs(a[:, None] - d[None, :]).min(1) <= tol).mean()
    ppv = (np.abs(d[:, None] - a[None, :]).min(1) <= tol).mean()
    assert se == 1.0 and ppv == 1.0, (rec, se, ppv)
    fant[rec]["det_rmssd"] = rmssd(np.diff(d) / FS * 1000)
    fant[rec]["ref_rmssd"] = rmssd(np.diff(fant[rec]["ref"]) / FS * 1000)
    assert close(fant[rec]["det_rmssd"], rm, 2), (rec, fant[rec]["det_rmssd"])
    assert abs(fant[rec]["ref_rmssd"] - rm) < 0.1, (rec, fant[rec]["ref_rmssd"])

inj = {}
for key, rec in [("F1Y01", "f1y01"), ("F1O01", "f1o01")]:
    x = inject(cases[key], *default_positions(len(cases[key])))
    c, counts = corrected(x)
    inj[key] = dict(rr=x, m=metrics(x), flags=flags(x), corr=c, counts=counts, cm=metrics(c))
a, b = inj["F1O01"]["m"], inj["F1O01"]["cm"]
assert close(a[4], 98.42, 2) and close(b[4], 14.33, 2) and close(a[14], 0.207, 3) and close(b[14], 0.25, 3)
a, b = inj["F1Y01"]["m"], inj["F1Y01"]["cm"]
assert close(a[4], 131.47, 2) and close(b[4], 79.21, 2), (a[4], b[4])
assert close(a[14], 0.312, 3) and close(b[14], 0.164, 3) and close(M["F1Y01"][11], 0.31, 2) and close(b[11], 0.50, 2)
cc = {k: corrected(v) for k, v in cases.items()}
assert close(metrics(cc["F1Y01"][0])[4], 77.39, 2) and len(cc["F1Y01"][0]) == 356
assert close(metrics(cc["F1O01"][0])[4], 15.05, 2)

# Negative control for the write-up: systole's Pan-Tompkins on the older heart's raw ECG.
_, pk = ecg_peaks(fant["f1o01"]["ecg"], sfreq=FS, method="pan-tompkins", find_local=True)
pt = np.round(np.where(pk)[0] * FS / 1000).astype(int)
pt_rmssd = rmssd(np.diff(pt) / FS * 1000)
pt_det = len(pt)
assert abs(pt_rmssd - 84.0) <= 0.1, pt_rmssd

# ---------------------------------------------------------------- filters
sos = {fs: ss.butter(2, (5, 30), "bandpass", output="sos", fs=fs) for fs in [128, 250, 360, 500, 1000]}
filt = ss.sosfiltfilt(sos[250], fant["f1o01"]["ecg"][:5000])

# ---------------------------------------------------------------- demos.json and NOTICE
demos = [
    {"key": "f1o01", "label": fant["f1o01"]["label"], "file": "demo/f1o01.csv", "kind": "ecg", "fs": FS,
     "beats": "demo/f1o01.beats.txt", "resp_peak_hz": round(fant["f1o01"]["resp_peak"], 4),
     "age": fant["f1o01"]["age"], "sex": fant["f1o01"]["sex"],
     "citation": "Fantasia f1o01 (PhysioNet, ODC-By 1.0); Iyengar et al. 1996; Goldberger et al. 2000"},
    {"key": "f1y01", "label": fant["f1y01"]["label"], "file": "demo/f1y01.csv", "kind": "ecg", "fs": FS,
     "beats": "demo/f1y01.beats.txt", "resp_peak_hz": round(fant["f1y01"]["resp_peak"], 4),
     "age": fant["f1y01"]["age"], "sex": fant["f1y01"]["sex"],
     "citation": "Fantasia f1y01 (PhysioNet, ODC-By 1.0); Iyengar et al. 1996; Goldberger et al. 2000"},
    {"key": "rr", "label": "RR file (systole)", "file": "demo/rr.txt", "kind": "rr", "fs": None, "beats": None,
     "resp_peak_hz": None, "age": None, "sex": None,
     "citation": "systole example rr.txt (Apache-2.0), Legrand and Allen 2022",
     # Kubios HRV 2.2 on the same file, from the comments in systole's tests/test_hrv.py.
     "kubios": {"mean_rr": 883.24, "sdnn": 84.691, "rmssd": 45.545, "pnn50": 26.230, "sd1": 32.273, "sd2": 115.38,
                "vlf": 4504.4, "lf": 2393.9, "hf": 566.30, "lf_hf": 4.227, "vlf_peak": 0.031250, "lf_peak": 0.066406,
                "hf_peak": 0.31250}},
]
with open(os.path.join(DEMO, "demos.json"), "w") as fh:
    json.dump(demos, fh, indent=1)


# ---------------------------------------------------------------- testdata.rs
def f64s(v):
    return "&[" + ", ".join("f64::NAN" if not np.isfinite(x) else repr(float(x)) for x in v) + "]"


def ints(v):
    return "&[" + ", ".join(str(int(x)) for x in v) + "]"


L = ["// Generated by reference/ref.py from systole 0.3.5 and sleepecg 0.6.0. Do not edit.",
     "// Fantasia and nsr2db excerpts: PhysioNet, ODC-By 1.0 (see reference/README.md).",
     "#![allow(dead_code)]"]
for k, rr in cases.items():
    c, counts = cc[k]
    L.append(f"pub const {k}: &[f64] = {f64s(rr)};")
    L.append(f"pub const {k}_METRICS: &[f64] = {f64s(M[k])};")
    L.append(f"pub const {k}_FLAGS: &[u8] = {ints(flags(rr))};")
    L.append(f"pub const {k}_CORR: &[f64] = {f64s(c)};")
    L.append(f"pub const {k}_CORR_COUNTS: &[u32] = {ints(counts)};")
    L.append(f"pub const {k}_CORR_METRICS: &[f64] = {f64s(metrics(c))};")
for k, d in inj.items():
    L.append(f"pub const {k}_INJ: &[f64] = {f64s(d['rr'])};")
    L.append(f"pub const {k}_INJ_METRICS: &[f64] = {f64s(d['m'])};")
    L.append(f"pub const {k}_INJ_FLAGS: &[u8] = {ints(d['flags'])};")
    L.append(f"pub const {k}_INJ_CORR: &[f64] = {f64s(d['corr'])};")
    L.append(f"pub const {k}_INJ_CORR_COUNTS: &[u32] = {ints(d['counts'])};")
    L.append(f"pub const {k}_INJ_CORR_METRICS: &[f64] = {f64s(d['cm'])};")
for k in ["RR_TXT", "F1Y01", "F1O01"]:
    f, p = psd(cases[k])
    L.append(f"pub const {k}_PSD_FREQ: &[f64] = {f64s(f)};")
    L.append(f"pub const {k}_PSD_POWER: &[f64] = {f64s(p)};")
    L.append(f"pub const {k}_SPLINE: &[f64] = {f64s(spline(cases[k]))};")
for rec in ["f1y01", "f1o01"]:
    R = rec.upper()
    L.append(f"pub const {R}_ANN_BEATS: &[u32] = {ints(fant[rec]['ann'])};")
    L.append(f"pub const {R}_DETECT: &[u32] = {ints(fant[rec]['det'])};")
    L.append(f"pub const {R}_REFINED: &[u32] = {ints(fant[rec]['ref'])};")
    L.append(f"pub const {R}_REFINED_RMSSD: f64 = {fant[rec]['ref_rmssd']!r};")
for fs, s in sos.items():
    L.append(f"pub const SOS_{fs}: [[f64; 6]; 2] = [{f64s(s[0])[1:]}, {f64s(s[1])[1:]}];")
L.append(f"pub const FILTFILT_F1O01_5000: &[f64] = {f64s(filt)};")
with open(OUT_RS, "w") as fh:
    fh.write("\n".join(L) + "\n")

# ---------------------------------------------------------------- report
names = ["n", "dur", "MeanRR", "SDNN", "RMSSD", "pNN50", "SD1", "SD2", "VLF", "LF", "HF", "LF/HF", "VLFpk", "LFpk", "HFpk", "HR"]
for k, m in M.items():
    print(k, {n: round(v, 3) for n, v in zip(names, m)})
for k, d in inj.items():
    print(k, "injected RMSSD", round(d["m"][4], 3), "HFpk", d["m"][14], "-> corrected", round(d["cm"][4], 3),
          "HFpk", d["cm"][14], "LF/HF", round(d["cm"][11], 3), "counts", d["counts"], "flagged", int((d["flags"] > 0).sum()))
for k in cases:
    print(k, "auto-correct on clean: RMSSD", round(M[k][4], 3), "->", round(metrics(cc[k][0])[4], 3), "n",
          len(cases[k]), "->", len(cc[k][0]), "counts", cc[k][1], "flagged", int((flags(cases[k]) > 0).sum()))
for rec in fant:
    print(rec, "resp peak", round(fant[rec]["resp_peak"], 4), "detected", len(fant[rec]["det"]),
          "RMSSD det", round(fant[rec]["det_rmssd"], 3), "refined", round(fant[rec]["ref_rmssd"], 3))
print("pan-tompkins f1o01: n", pt_det, "RMSSD", round(pt_rmssd, 2))
size = sum(os.path.getsize(os.path.join(DEMO, f)) for f in os.listdir(DEMO))
print("demo folder", round(size / 1e6, 2), "MB")
assert size < 3e6
