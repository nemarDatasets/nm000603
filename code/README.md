# Conversion code

The conversion script is `code/convert_bnd_ecog.py`; shared BrainVision/BIDS helpers are in `code/common_paths.py`.

The `bnd` mode converts the six Figshare 4766608 recordings to BrainVision iEEG files. Of the parameter files it reads only technical settings (sampling rate, channels, gains, filters). It records the source as CC-BY-4.0 and uses the dataset name from the root `dataset_description.json`.

Third-party Python packages imported (not shipped): `h5py`, `mne`, `numpy`, and `scipy`. Every other import resolves to the Python standard library or to a file in this `code/` folder.

Paths are portable: set `PATH_TO_DATA` for the source-data root and `WORK_DIR` for temporary conversion inputs. If unset, the script uses the literal placeholders `<PATH_TO_DATA>` and `<WORK_DIR>`; replace them at invocation time. See `PATHS.md`.
