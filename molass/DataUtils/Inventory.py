"""
    DataUtils.Inventory.py

    A data-set inventory of a folder tree from the file listing only, without loading any data
    (molass-library#430): "what are the measurement folders under this root, and why is a
    candidate not one?". An agent (or a person) preparing a batch over a data collection had to
    write this itself first (molass-researcher ``experiments/68_fronting_interparticle/68a_inventory.py``
    is the reference implementation).
"""
import os

# Name parts that mark a folder as an analysis output or a copy, not a measurement
# (the exclusion rules of the legacy serial folder walker). Case-insensitive;
# 'analysis' also covers 'Auto_Analysis' and 'analysis-000'.
DEFAULT_EXCLUDE = ("autorg", "analysis", "averaged", "-stain", "_original",
                   "CirAve", "00_model", "_full", "-skip")

CANDIDATE_FRAMES = 11       # a folder with at least this many .dat files is listed (the walk_folders rule)
MIN_FRAMES = 90             # ... and excluded as too small below this (the legacy walker skipped smaller folders)


def dataset_id(folder, root):
    """A file-name-safe id of a data folder: the path below ``root`` with separators replaced by ``'__'``."""
    return os.path.relpath(folder, root).replace(os.sep, "__")


def inventory(root, depth=4, exclude=DEFAULT_EXCLUDE, min_frames=MIN_FRAMES):
    """The data-set inventory of the folder tree under ``root``, from the file listing only (molass-library#430).

    Every folder down to ``depth`` levels with at least 11 ``.dat`` files is listed as a row;
    ``excluded_reason`` says why a row is not taken as a measurement (an excluded name part,
    or too few frames) and is ``None`` for the data sets. Nothing is loaded: a row takes
    milliseconds, against seconds for a ``SecSaxsData(folder)`` load. For the q range or the
    mapping quality of a kept folder, load it (``SecSaxsData(row['folder'])``).

    Parameters
    ----------
    root : str
        The root folder of the data collection.
    depth : int, optional
        How many levels below ``root`` to search. Default 4.
    exclude : tuple of str, optional
        Name parts (case-insensitive, matched against every path part below ``root``) that mark
        a folder as an analysis output or a copy. Default ``DEFAULT_EXCLUDE``:
        ``('autorg', 'analysis', 'averaged', '-stain', '_original', 'CirAve', '00_model', '_full', '-skip')``.
    min_frames : int, optional
        Folders with fewer ``.dat`` files are excluded as too small (reason
        ``"only N .dat files (< min_frames)"``). Default 90.

    Returns
    -------
    list of dict
        One row per candidate folder, sorted by ``id``, with the keys

        - ``folder``: the absolute path;
        - ``id``: a file-name-safe id (the path below ``root``, separators replaced by ``'__'``);
        - ``n_frames``: the number of ``.dat`` files;
        - ``has_uv``: whether a UV file name is present (a ``.txt`` or ``.mtd`` file in the folder,
          or a ``spectra`` folder next to it); the loader decides in the end;
        - ``excluded_reason``: ``None`` for a measurement, otherwise why not.

    Examples
    --------
    ::

        from molass.DataUtils import inventory
        rows = inventory(r"D:\\Data")
        kept = [r for r in rows if r['excluded_reason'] is None]
        print(f"{len(kept)} data sets of {len(rows)} candidates")
    """
    root = os.path.abspath(root)
    rows = []
    for folder, dirs, files in os.walk(root):
        rel = os.path.relpath(folder, root)
        if rel != '.' and rel.count(os.sep) + 1 >= depth:
            dirs[:] = []    # do not descend below `depth` levels
        n_frames = sum(f.lower().endswith(".dat") for f in files)
        if n_frames < CANDIDATE_FRAMES:
            continue
        reason = _exclusion_reason(rel, exclude)
        if reason is None and n_frames < min_frames:
            reason = f"only {n_frames} .dat files (< {min_frames})"
        has_uv = (any(f.lower().endswith((".txt", ".mtd")) for f in files)
                  or os.path.isdir(os.path.join(os.path.dirname(folder), "spectra")))
        rows.append({"folder": folder, "id": dataset_id(folder, root),
                     "n_frames": n_frames, "has_uv": has_uv, "excluded_reason": reason})
    rows.sort(key=lambda r: r["id"])
    return rows


def _exclusion_reason(rel_path, exclude):
    """Why a folder below the root is not a measurement (an excluded name part), or ``None``."""
    if rel_path == '.':
        return None
    for part in rel_path.split(os.sep):
        for key in exclude:
            if key.lower() in part.lower():
                return f"name contains '{key}'"
    return None
