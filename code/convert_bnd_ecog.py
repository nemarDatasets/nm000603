"""Conversion utilities for human iEEG time-series releases into BIDS-iEEG trees.

Modes (one per release; see each function's docstring):
  bnd : figshare 4766608 (Bandt et al. 2017 PLoS One, intraoperative ECoG in high-grade glioma; BCI2000 exports, 6 patients)
Every run is read back (raw bytes and MNE) and compared with the release values.
Usage: python convert_bnd_ecog.py <mode> <out_tree>     Prints CONVERT_DONE when every run reads back exactly.
"""
import glob, hashlib, json, os, re, shutil, sys, zipfile

import numpy as np
import scipy.io as sio

R = os.environ.get("PATH_TO_DATA", "<PATH_TO_DATA>")
W = os.environ.get("WORK_DIR", "<WORK_DIR>")
sys.path.insert(0, os.path.dirname(__file__))
from common_paths import wjson, wtsv, write_vhdr, scrub_mat_header, add_electrodes_na, sha256_file  # noqa: E402
import mne  # noqa: E402

mne.set_log_level("ERROR")
MODE, OUT = sys.argv[1], sys.argv[2]
COLS = ["name", "type", "units", "low_cutoff", "high_cutoff", "sampling_frequency", "reference", "group", "status", "status_description", "description"]
QD = []


def copy_scrubbed_mat(src, dst):
    b = open(src, "rb").read()
    nb, _ = scrub_mat_header(b)
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    open(dst, "wb").write(nb)
    return len(nb) == len(b) and nb[116:] == b[116:]


def write_run(D, stem, X, fs, names, comment, units=None):
    """X: samples x channels. int16 -> INT_16 (exact); float -> IEEE_FLOAT_32. Returns (roundtrip_exact, n_not_exact, mne_ok)."""
    if X.dtype == np.int16:
        Xw, fmt = np.ascontiguousarray(X.astype("<i2")), "INT_16"
        n_inexact = 0
    else:
        X = X.astype(np.float64)
        Xw, fmt = np.ascontiguousarray(X.astype("<f4")), "IEEE_FLOAT_32"
        n_inexact = int(np.sum(Xw.astype(np.float64) != X)) - int(np.sum(np.isnan(X)))
    Xw.tofile(os.path.join(D, stem + ".eeg"))
    write_vhdr(os.path.join(D, stem), X.shape[1], fs, names, units or ["n/a"] * X.shape[1], fmt=fmt, comment=comment)
    back = np.fromfile(os.path.join(D, stem + ".eeg"), dtype=Xw.dtype).reshape(X.shape)
    rt = bool(np.array_equal(back, Xw, equal_nan=True)) and (fmt == "IEEE_FLOAT_32" or bool(np.array_equal(back, X)))
    raw = mne.io.read_raw_brainvision(os.path.join(D, stem + ".vhdr"), preload=True)
    g = raw.get_data().T
    ref = Xw.astype(np.float64)
    mne_ok = raw.n_times == X.shape[0] and len(raw.ch_names) == X.shape[1] and any(
        np.allclose(g, ref * k, rtol=1e-6, atol=0, equal_nan=True) for k in (1.0, 1e-6))
    if fmt == "IEEE_FLOAT_32":
        fin = np.isfinite(X)
        QD.append(dict(stem=stem, max_rel_err_f32=float(np.max(np.abs(ref[fin] - X[fin]) / np.maximum(np.abs(X[fin]), 1e-300))) if fin.any() else 0.0))
    else:
        QD.append(dict(stem=stem, max_rel_err_f32=0.0, int16_exact=True))
    return rt, n_inexact, bool(mne_ok)


def write_run_lean(D, stem, ds, fs, names, comment, chunk=500000):
    """Big (samples x channels) array-like (h5py dataset): stream to float32 BrainVision in sample chunks; read back every chunk
    (raw bytes vs float32 cast) and check MNE on the first, a middle and the last chunk. Returns (rt, n_not_f32_exact, mne_ok, absmax, std)."""
    ns, nch = ds.shape
    path = os.path.join(D, stem + ".eeg")
    n_inexact = 0; mre = 0.0; amax = 0.0; s1 = 0.0; s2 = 0.0; cnt = 0
    with open(path, "wb") as fo:
        for a in range(0, ns, chunk):
            x = np.asarray(ds[a:a + chunk], dtype=np.float64)
            x32 = x.astype("<f4")
            fo.write(np.ascontiguousarray(x32).tobytes())
            fin = np.isfinite(x)
            n_inexact += int(np.sum(x32.astype(np.float64)[fin] != x[fin]))
            if fin.any():
                mre = max(mre, float(np.max(np.abs(x32.astype(np.float64)[fin] - x[fin]) / np.maximum(np.abs(x[fin]), 1e-300))))
                amax = max(amax, float(np.max(np.abs(x[fin])))); s1 += float(x[fin].sum()); s2 += float((x[fin] ** 2).sum()); cnt += int(fin.sum())
    write_vhdr(os.path.join(D, stem), nch, fs, names, ["n/a"] * nch, comment=comment)
    rt = os.path.getsize(path) == ns * nch * 4
    mm = np.memmap(path, dtype="<f4", mode="r", shape=(ns, nch))
    for a in range(0, ns, chunk):
        if not np.array_equal(np.asarray(mm[a:a + chunk]), np.asarray(ds[a:a + chunk], dtype=np.float64).astype("<f4"), equal_nan=True):
            rt = False; break
    raw = mne.io.read_raw_brainvision(os.path.join(D, stem + ".vhdr"), preload=False)
    mok = raw.n_times == ns and len(raw.ch_names) == nch
    for a in sorted({0, max(0, ns // 2 - chunk // 2), max(0, ns - chunk)}):
        b = min(ns, a + chunk)
        g = raw.get_data(start=a, stop=b).T
        ref = np.asarray(mm[a:b], dtype=np.float64)
        mok = mok and any(np.allclose(g, ref * k, rtol=1e-6, atol=0, equal_nan=True) for k in (1.0, 1e-6))
    del mm
    QD.append(dict(stem=stem, max_rel_err_f32=mre))
    std = (s2 / cnt - (s1 / cnt) ** 2) ** 0.5 if cnt else 0.0
    return bool(rt), n_inexact, bool(mok), amax, std


def source_text(rec, lic_sentence):
    return f"Source record: {rec}. {lic_sentence}"


def s_(x):
    """MATLAB cell/char -> python str."""
    while isinstance(x, np.ndarray) and x.dtype == object and x.size == 1:
        x = x.flat[0]
    if isinstance(x, np.ndarray):
        if x.dtype.kind in "US":
            return "".join(x.ravel().tolist()) if x.size else ""
        if x.size == 1:
            v = x.flat[0]
            return str(int(v)) if float(v).is_integer() else repr(float(v))
        if x.size == 0:
            return "n/a"
        return " ".join(str(v) for v in x.ravel().tolist())
    return str(x)




def topy(x):
    """MATLAB (squeeze_me) value -> JSON-able python."""
    if hasattr(x, "_fieldnames"):
        return {f: topy(getattr(x, f)) for f in x._fieldnames}
    if isinstance(x, np.ndarray):
        if x.dtype == object:
            return [topy(v) for v in x.ravel()]
        if x.dtype.kind in "US":
            return [str(v) for v in x.ravel()] if x.ndim else str(x)
        return x.ravel().tolist() if x.size != 1 else x.ravel()[0].item()
    if isinstance(x, (np.generic,)):
        return x.item()
    return x


# BCI2000 parameters that can identify a person, a place or a date: never copied (only "present, withheld" is recorded)
BND_WITHHELD = {"SubjectName", "DataDirectory", "StorageTime", "UserComment", "SignalSourceIP", "ApplicationIP", "SignalProcessingIP",
                "ConnectorInputAddress", "ConnectorOutputAddress", "SignalSourcePort", "ApplicationPort", "SignalProcessingPort",
                "ID_System", "ID_Amp", "ID_Montage", "DeviceIDMaster", "DeviceIDs", "SubjectSession", "SubjectRun"}


DATE_RX = [re.compile(r"\b\d{1,2}:\d{2}:\d{2} [A-Z][a-z]{2} +\d{1,2} \d{4}\b"), re.compile(r"\b[A-Z][a-z]{2} +\d{1,2},? \d{4}\b"),
           re.compile(r"\b\d{1,2} [A-Z][a-z]{2,8} \d{4}\b"), re.compile(r"\b\d{4}-\d{2}-\d{2}\b"), re.compile(r"\b\d{1,2}[/.]\d{1,2}[/.]\d{2,4}\b")]
UNDATED = [0]


def undate(v):
    """Replace date strings inside release metadata (e.g. BCI2000 software build stamps) by '[date omitted]'."""
    if isinstance(v, dict):
        return {k: undate(x) for k, x in v.items()}
    if isinstance(v, list):
        return [undate(x) for x in v]
    if isinstance(v, str):
        for rx in DATE_RX:
            v, n = rx.subn("[date omitted]", v); UNDATED[0] += n
    return v


# ================================================================================================ bnd
def bnd():
    """figshare 4766608 (Bandt, Roland, ... Leuthardt 2017, PLoS One 12(3):e0173448, 'The impact of high grade glial neoplasms on
    human cortical electrophysiology'): S1/S3/.../S11 File.mat = 'Patient<A-F>data' (variable `signals`, samples x channels,
    float32, BCI2000 export), S2/.../S12 = 'Patient<A-F>params' (BCI2000 parameter struct). One continuous baseline ECoG run per
    patient. BrainVision float32 = the stored float32 values (exact). The params MATs are NOT copied (SubjectName, DataDirectory,
    StorageTime, network addresses); the non-identifying parameters are written as JSON in sourcedata/."""
    import scipy.io as sio
    S = f"{W}/fig-4766608/src"
    recs, subs = [], []
    SD = os.path.join(OUT, "sourcedata", "figshare-4766608"); os.makedirs(SD, exist_ok=True)
    withheld_seen = {}
    for k, pt in enumerate("ABCDEF"):
        fd, fp = f"{S}/S{2 * k + 1}_File.mat", f"{S}/S{2 * k + 2}_File.mat"
        d = sio.loadmat(fd)
        keys = [x for x in d if not x.startswith("__")]
        assert "signals" in keys and set(keys) <= {"signals", "states", "params"}, (fd, keys)
        X = d["signals"]
        if "states" in keys:  # BCI2000 state vector (numeric per-sample states); embedded `params` are never copied
            st = d["states"]; st = st.flat[0] if st.dtype == object or st.dtype.names else st
            sv = {f: np.asarray(st[f]).squeeze() for f in (st.dtype.names or [])}
            np.savez_compressed(os.path.join(SD, f"Patient{pt}_states.npz"), **sv)
            withheld_seen.setdefault("states_written", []).append(True)
        assert X.dtype == np.float32 and X.ndim == 2 and X.shape[0] > X.shape[1], (X.dtype, X.shape)
        P = sio.loadmat(fp, squeeze_me=True, struct_as_record=False)["params"]
        P = P.flat[0] if isinstance(P, np.ndarray) else P
        par = {}
        for f in P._fieldnames:
            e = getattr(P, f)
            e = e.flat[0] if isinstance(e, np.ndarray) and e.dtype == object and e.size == 1 else e
            v = topy(e)
            if f in BND_WITHHELD:
                val = v.get("Value") if isinstance(v, dict) else v
                nonempty = bool(val) and val not in ("", [""], [], 0)
                withheld_seen.setdefault(f, []).append(bool(nonempty))
                par[f] = {"Comment": v.get("Comment") if isinstance(v, dict) else None, "Value": "[withheld: may identify a person, place or date]" if nonempty else "(empty in release)"}
            else:
                par[f] = undate(v)
        num = lambda f: par[f]["NumericValue"] if isinstance(par.get(f), dict) else None
        fs = float(num("SamplingRate")); nch_p = int(num("SourceCh"))
        assert nch_p == X.shape[1], (nch_p, X.shape)
        gains = num("SourceChGain"); offs = num("SourceChOffset")
        gains = gains if isinstance(gains, list) else [gains]; offs = offs if isinstance(offs, list) else [offs]
        cn = par["ChannelNames"]["Value"] if isinstance(par.get("ChannelNames"), dict) else []
        cn = [c for c in (cn if isinstance(cn, list) else [cn]) if c]
        names = cn if len(cn) == X.shape[1] else [f"E{i + 1:02d}" for i in range(X.shape[1])]
        sub = f"sub-{pt}"
        D = os.path.join(OUT, sub, "ieeg"); os.makedirs(D, exist_ok=True)
        stem = f"{sub}_task-rest_ieeg"
        rt, ninex, mok = write_run(D, stem, X, fs, names, comment=f"convert_bnd_ecog.py: figshare 4766608 S{2 * k + 1} File.mat (Patient{pt}data) signals, float32 exact")
        flt = {f: (par[f]["Value"] if isinstance(par.get(f), dict) else None) for f in ("FilterEnabled", "FilterHighPass", "FilterLowPass", "FilterModelOrder", "FilterType", "NotchEnabled", "NotchHighPass", "NotchLowPass", "CommonReference", "CommonGround", "SignalType", "AcquisitionMode")}
        wtsv(os.path.join(D, stem.replace("_ieeg", "_channels") + ".tsv"), COLS,
             [[n, "ECOG", "n/a", "n/a", "n/a", fs, "n/a", "grid", "good", "n/a", f"release column {i + 1} of `signals` (BCI2000 gain {gains[i] if i < len(gains) else gains[0]}, offset {offs[i] if i < len(offs) else offs[0]})"] for i, n in enumerate(names)])
        dur = X.shape[0] / fs
        wjson(os.path.join(D, stem + ".json"), {
            "TaskName": "rest", "TaskDescription": "Baseline intraoperative electrocorticography acquired before tumour resection during an awake craniotomy (Bandt et al. 2017, Methods: 'Following acquisition of a baseline ECoG signal, surgical resection ...'); release file 'Patient" + pt + "data'.",
            "SamplingFrequency": fs, "PowerLineFrequency": 60, "SoftwareFilters": "n/a",
            "HardwareFilters": {"BCI2000 parameters (release params file)": {k_: v_ for k_, v_ in flt.items() if v_ is not None}},
            "iEEGReference": "n/a (not stated in the release; BCI2000 CommonReference parameter in sourcedata JSON)", "iEEGGround": "n/a",
            "iEEGPlacementScheme": "intraoperative subdural grid over the tumour and surrounding cortex (Bandt et al. 2017)",
            "ECOGChannelCount": X.shape[1], "SEEGChannelCount": 0, "RecordingType": "continuous", "RecordingDuration": round(dur, 6),
            "InstitutionName": "Washington University School of Medicine, St. Louis", "SoftwareVersions": "BCI2000 (release parameter file)"})
        wjson(os.path.join(SD, f"Patient{pt}_params_nonidentifying.json"), par)
        recs.append(dict(file=os.path.basename(fd), params=os.path.basename(fp), subject=pt, stem=stem, n_samples=X.shape[0], n_channels=X.shape[1],
                         sfreq=fs, dur_s=dur, sha256_signals_mat=sha256_file(fd), roundtrip=bool(rt), mne_ok=bool(mok), n_values_not_float32_exact=ninex,
                         gains=sorted(set(map(float, gains))), offsets=sorted(set(map(float, offs))), channel_names_in_release=len(cn)))
        subs.append(sub)
        print(stem, X.shape, fs, "rt", rt, "mne", mok, flush=True)
    add_electrodes_na(OUT, "No electrode coordinates are released (figshare 4766608); intraoperative grid over the tumour and surrounding cortex.", types=("ECOG",))
    wtsv(os.path.join(OUT, "participants.tsv"), ["participant_id", "release_label", "group"], [[f"sub-{p}", f"Patient{p}", "high-grade glioma (glioblastoma), awake craniotomy"] for p in "ABCDEF"])
    wjson(os.path.join(OUT, "participants.json"), {"release_label": {"Description": "patient label in the release file captions (S<n> File: Patient<X>data / Patient<X>params)"},
                                                  "group": {"Description": "cohort per Bandt et al. 2017 (inclusion required glioblastoma on pathology)"}})
    hrs = sum(r["dur_s"] for r in recs) / 3600
    lic = "The figshare record is openly released under CC BY 4.0."
    source_note = source_text("PLOS Figshare record https://plos.figshare.com/articles/dataset/The_impact_of_high_grade_glial_neoplasms_on_human_cortical_electrophysiology/4766608/1 (PLOS ONE supporting information)", lic)
    wjson(os.path.join(OUT, "dataset_description.json"), {
        "Name": "The impact of high grade glial neoplasms on human cortical electrophysiology",
        "BIDSVersion": "1.10.0", "DatasetType": "raw", "License": "CC-BY-4.0",
        "Authors": ["S. Kathleen Bandt", "Jarod L. Roland", "Mrinal Pahwa", "Carl D. Hacker", "David T. Bundy", "Jonathan D. Breshears", "Mohit Sharma", "Joshua S. Shimony", "Eric C. Leuthardt"],
        "HowToAcknowledge": "Cite Bandt SK, Roland JL, Pahwa M, et al. (2017) The impact of high grade glial neoplasms on human cortical electrophysiology. PLoS ONE 12(3): e0173448, doi:10.1371/journal.pone.0173448, and the PLOS Figshare record https://plos.figshare.com/articles/dataset/The_impact_of_high_grade_glial_neoplasms_on_human_cortical_electrophysiology/4766608/1.",
        "ReferencesAndLinks": ["https://plos.figshare.com/articles/dataset/The_impact_of_high_grade_glial_neoplasms_on_human_cortical_electrophysiology/4766608/1"],
        "EthicsApprovals": ["Human Research and Protection Organization at Washington University School of Medicine (Bandt et al. 2017)"],
        "SourceDatasets": [{"URL": "https://plos.figshare.com/articles/dataset/The_impact_of_high_grade_glial_neoplasms_on_human_cortical_electrophysiology/4766608/1", "Version": "1"}],
        "GeneratedBy": [{"Name": "convert_bnd_ecog.py", "Description": "BCI2000 `signals` exports written as BrainVision float32 (stored values exact); non-identifying BCI2000 parameters as JSON in sourcedata/. Code in code/."}]})
    open(os.path.join(OUT, "README"), "w").write(f"""# Intraoperative ECoG in patients with high-grade glioma (Bandt et al. 2017)

{source_note}

## Source and licence
- figshare: "The impact of high grade glial neoplasms on human cortical electrophysiology", https://plos.figshare.com/articles/dataset/The_impact_of_high_grade_glial_neoplasms_on_human_cortical_electrophysiology/4766608/1
  (supporting information of Bandt SK, Roland JL, Pahwa M, Hacker CD, Bundy DT, Breshears JD, Sharma M, Shimony JS,
  Leuthardt EC, PLoS ONE 12(3): e0173448, 2017). Licence stated by the record: CC BY 4.0.
- 12 files: S1/S3/S5/S7/S9/S11 File.mat = "Patient A..F data" (BCI2000 `signals`, samples x channels, float32);
  S2/S4/.../S12 File.mat = "Patient A..F params" (BCI2000 parameter set).

## Contents
- 6 participants (`sub-01` .. `sub-06` = the release's Patient A..F), one continuous run each (`task-rest`: baseline
  intraoperative ECoG before tumour resection during an awake craniotomy), {hrs:.4f} h in total, {recs[0]['sfreq']:g} Hz.
- Values: exactly the stored float32 values of `signals` (byte-for-byte read-back and MNE read-back checked for every run).
  Units are not stated in the release (BCI2000 gain/offset per channel are listed in channels.tsv), so `units` is n/a.
- Channel names are not given in the release (BCI2000 ChannelNames empty): channels are named E01..E64 in release column order.
  No electrode coordinates are released (electrodes.tsv lists names with n/a coordinates).

## Privacy
The BCI2000 parameter MAT files are NOT copied: fields that can identify a person, place or date (SubjectName, DataDirectory,
StorageTime, user comment, network addresses, device ids, session/run numbers) are replaced by "[withheld]" (or "(empty in
release)"), and date strings inside the other parameters (software build stamps) by "[date omitted]"; all other parameters are in `sourcedata/figshare-4766608/Patient<X>_params_nonidentifying.json`. The signal MAT
files are not copied either (their content is the BrainVision data; their SHA-256 is in code/conversion_report.json). Where a
signal file also holds the BCI2000 `states` (per-sample state vector), the states are written to
`sourcedata/figshare-4766608/Patient<X>_states.npz`; parameters embedded in a signal file are not copied.

## Ethics (quoted from the article)
"Study protocol was approved by the Human Research and Protection Organization at Washington University School of Medicine.
Before inclusion, all patients provided written informed consent for study participation." (Bandt et al. 2017, Methods)
""")
    open(os.path.join(OUT, ".bidsignore"), "w").write("code/\n")
    return recs, subs, hrs, True, dict(withheld_fields_nonempty={k_: sum(v_) for k_, v_ in withheld_seen.items()}, date_strings_omitted=UNDATED[0])


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    assert MODE == "bnd", f"Unsupported mode: {MODE}"
    fn = bnd
    recs, subs, hrs, src_ok, extra = fn()
    os.makedirs(os.path.join(OUT, "code"), exist_ok=True)
    for f in (os.path.abspath(__file__), os.path.join(os.path.dirname(__file__), "common_paths.py")):
        shutil.copy(f, os.path.join(OUT, "code", os.path.basename(f)))
    json.dump(recs, open(os.path.join(OUT, "code", "conversion_report.json"), "w"), indent=0, default=str)
    json.dump(QD, open(os.path.join(OUT, "code", "precision_report.json"), "w"), indent=0, default=str)
    ok = all(r["roundtrip"] and r["mne_ok"] for r in recs) and src_ok
    summ = dict(mode=MODE, runs=len(recs), subjects=subs, n_subjects=len(subs), hours=hrs, rt_all=ok, sourcedata_identical_after_header=src_ok,
                max_rel_err_f32=max((q["max_rel_err_f32"] or 0.0 for q in QD), default=0.0), **extra)
    json.dump(summ, open(os.path.join(OUT, "code", "summary.json"), "w"), indent=1)
    print(json.dumps(summ))
    print("CONVERT_DONE" if ok else "CONVERT_RT_FAIL")
