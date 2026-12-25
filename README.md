# The impact of high grade glial neoplasms on human cortical electrophysiology

The original source files (sourcedata/) are not part of this NEMAR copy: they were removed on 2026-12-25. Statements below about sourcedata/ describe earlier versions.

Intraoperative ECoG in patients with high-grade glioma (Bandt et al., 2017). NEMAR BIDS release of PLOS Figshare article 4766608, version 1, supporting the Bandt et al. (2017) publication. The source record and this dataset are licensed CC-BY-4.0.

## Citation and source

S. Kathleen Bandt, Jarod L. Roland, Mrinal Pahwa, Carl D. Hacker, David T. Bundy, Jonathan D. Breshears, Mohit Sharma, Joshua S. Shimony, Eric C. Leuthardt. “The impact of high grade glial neoplasms on human cortical electrophysiology.” PLOS ONE 12(3): e0173448 (2017). Cite the article at doi:10.1371/journal.pone.0173448 and the versioned Figshare record at https://plos.figshare.com/articles/dataset/The_impact_of_high_grade_glial_neoplasms_on_human_cortical_electrophysiology/4766608/1.

## Contents

- Exactly 6 subjects: `sub-01` through `sub-06`.
- Exactly 0 sessions: this is a single-session layout with no `ses-*` directories.
- Exactly 6 BrainVision recordings, one `task-rest` recording per subject (`360.106667 s` for `sub-01`, `sub-02`, `sub-03`, `sub-06`; `305.55 s` for `sub-04`, `sub-05`), totaling `2051.526667 s` (`0.5699 h`).
- Sampling rate: `1200 Hz` for every recording.
- Channel counts: 64 channels for `sub-01`, `sub-02`, and `sub-05`; 48 channels for `sub-03`, `sub-04`, and `sub-06`.
- The recordings are continuous intraoperative ECoG. Values are the stored float32 signal values; channel units and electrode coordinates are not stated in the source, so the BIDS fields use `n/a` where appropriate.

## Conversion

The source BCI2000 `signals` arrays were written as BrainVision float32 files. `code/conversion_report.json` records the source-file hashes, dimensions, sampling rates, and read-back checks; all six recordings pass the byte/read-back and MNE checks. Non-identifying BCI2000 parameters are retained as JSON under `sourcedata/figshare-4766608/`; identifying fields and date strings are withheld or redacted.

## Directory layout

The repository files and dataset files present are:

```text
LICENSE
README.md
CHANGES
dataset_description.json
participants.tsv
participants.json
.bidsignore
.gitattributes
.nemar/metadata.json
.gitignore
.github/workflows/bids-validation.yml
.github/workflows/pr-merge.yml
.github/workflows/version-check.yml
code/
code/PATHS.md
code/README.md
code/common_paths.py
code/convert_bnd_ecog.py
code/conversion_report.json
code/precision_report.json
code/summary.json
derivatives/neuralreport/
derivatives/neuralreport/README.md
derivatives/neuralreport/dataset_description.json
derivatives/neuralreport/report.html
derivatives/neuralreport/summary.json
sourcedata/figshare-4766608/
sourcedata/figshare-4766608/PatientA_params_nonidentifying.json
sourcedata/figshare-4766608/PatientB_params_nonidentifying.json
sourcedata/figshare-4766608/PatientC_params_nonidentifying.json
sourcedata/figshare-4766608/PatientC_states.npz
sourcedata/figshare-4766608/PatientD_params_nonidentifying.json
sourcedata/figshare-4766608/PatientE_params_nonidentifying.json
sourcedata/figshare-4766608/PatientF_params_nonidentifying.json
sub-01/ieeg/
sub-02/ieeg/
sub-03/ieeg/
sub-04/ieeg/
sub-05/ieeg/
sub-06/ieeg/
```

The six `ieeg/` directories contain these real files:

```text
sub-01/ieeg/sub-01_task-rest_channels.tsv
sub-01/ieeg/sub-01_task-rest_ieeg.eeg
sub-01/ieeg/sub-01_task-rest_ieeg.json
sub-01/ieeg/sub-01_task-rest_ieeg.vhdr
sub-01/ieeg/sub-01_task-rest_ieeg.vmrk
sub-01/ieeg/sub-01_space-Other_coordsystem.json
sub-01/ieeg/sub-01_space-Other_electrodes.tsv
sub-02/ieeg/sub-02_task-rest_channels.tsv
sub-02/ieeg/sub-02_task-rest_ieeg.eeg
sub-02/ieeg/sub-02_task-rest_ieeg.json
sub-02/ieeg/sub-02_task-rest_ieeg.vhdr
sub-02/ieeg/sub-02_task-rest_ieeg.vmrk
sub-02/ieeg/sub-02_space-Other_coordsystem.json
sub-02/ieeg/sub-02_space-Other_electrodes.tsv
sub-03/ieeg/sub-03_task-rest_channels.tsv
sub-03/ieeg/sub-03_task-rest_ieeg.eeg
sub-03/ieeg/sub-03_task-rest_ieeg.json
sub-03/ieeg/sub-03_task-rest_ieeg.vhdr
sub-03/ieeg/sub-03_task-rest_ieeg.vmrk
sub-03/ieeg/sub-03_space-Other_coordsystem.json
sub-03/ieeg/sub-03_space-Other_electrodes.tsv
sub-04/ieeg/sub-04_task-rest_channels.tsv
sub-04/ieeg/sub-04_task-rest_ieeg.eeg
sub-04/ieeg/sub-04_task-rest_ieeg.json
sub-04/ieeg/sub-04_task-rest_ieeg.vhdr
sub-04/ieeg/sub-04_task-rest_ieeg.vmrk
sub-04/ieeg/sub-04_space-Other_coordsystem.json
sub-04/ieeg/sub-04_space-Other_electrodes.tsv
sub-05/ieeg/sub-05_task-rest_channels.tsv
sub-05/ieeg/sub-05_task-rest_ieeg.eeg
sub-05/ieeg/sub-05_task-rest_ieeg.json
sub-05/ieeg/sub-05_task-rest_ieeg.vhdr
sub-05/ieeg/sub-05_task-rest_ieeg.vmrk
sub-05/ieeg/sub-05_space-Other_coordsystem.json
sub-05/ieeg/sub-05_space-Other_electrodes.tsv
sub-06/ieeg/sub-06_task-rest_channels.tsv
sub-06/ieeg/sub-06_task-rest_ieeg.eeg
sub-06/ieeg/sub-06_task-rest_ieeg.json
sub-06/ieeg/sub-06_task-rest_ieeg.vhdr
sub-06/ieeg/sub-06_task-rest_ieeg.vmrk
sub-06/ieeg/sub-06_space-Other_coordsystem.json
sub-06/ieeg/sub-06_space-Other_electrodes.tsv
```


## Privacy and ethics

The source parameter files are represented by non-identifying JSON. Fields that may identify a person, place, device, session, run, or date are recorded as withheld or empty, and date strings in retained software metadata are replaced with `[date omitted]`. No personal paths, patient names, or acquisition dates are exposed in the sourcedata JSON values. The study protocol was approved by the Human Research and Protection Organization at Washington University School of Medicine, and participants provided written informed consent, as reported by Bandt et al. (2017).

## Quality note

Participant A contains substantial line noise in the released signal; users should apply an appropriate filter before analysis.

The local dataset screen found all 12 BrainVision files clean (`12 of 12`); the screen did not parse the retained Figshare state-vector source file. `sourcedata/figshare-4766608/PatientC_states.npz` was therefore inspected manually with NumPy (`allow_pickle=False`): all 9 keys (`Running`, `Recording`, `SourceTime`, `StimulusTime`, `StimulusCode`, `StimulusType`, `StimulusBegin`, `PhaseInSequence`, `SelectedStimulus`) are purely numeric `uint8`/`uint16` arrays of shape `(432128,)` and contain zero strings, objects, or PII. The retained `PatientA` through `PatientF` prefixes are literal Figshare source filenames; BIDS participant labels remain `sub-01` through `sub-06`.

The release license is verified as CC-BY-4.0 for Figshare record 4766608 version 1, with the full license text retained in `LICENSE`; no license caveat applies. The root metadata pins `SourceDatasets` version `1` to `https://plos.figshare.com/articles/dataset/The_impact_of_high_grade_glial_neoplasms_on_human_cortical_electrophysiology/4766608/1`.
