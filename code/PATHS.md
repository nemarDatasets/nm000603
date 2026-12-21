# Portable conversion paths

No machine-specific paths are stored in `code/`.

| variable | default | purpose |
|---|---|---|
| `PATH_TO_DATA` | `<PATH_TO_DATA>` | Root containing the source release inputs expected by the selected conversion mode. |
| `WORK_DIR` | `<WORK_DIR>` | Temporary working directory for conversion inputs. |

The checked-in dataset itself uses relative paths. Set these environment variables to local paths before running `code/convert_bnd_ecog.py`; do not write local paths back into the repository.
