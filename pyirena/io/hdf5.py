"""
    this contains needed hdf5 support for matilda
    used by saving blank BL_QRS data.
"""
import logging
import os
import re

import h5py
import numpy as np

from pyirena.io.h5open import open_h5

# Q-unit conversion for text-file import: multiply the raw Q (and dQ) column
# by this factor to get 1/Å, pyIrena's native unit. Keys mirror the choices
# in the Data Selector's Configure → "Text File Options" → "Q unit in text
# files" setting.
Q_UNIT_TO_ANGSTROM = {
    '1/A':  1.0,      # native — no conversion
    '1/nm': 0.1,       # 1 nm = 10 Å
    '1/pm': 100.0,     # 1 pm = 0.01 Å
    '1/um': 1e-4,      # 1 µm = 1e4 Å
    '1/mm': 1e-7,      # 1 mm = 1e7 Å
}


# Length units a Q-like quantity (Q, dQ, slit length) may be stored in, as the
# length of one unit in Å. Q in "1/<unit>" is converted to 1/Å by dividing by
# this length. Used for the ``units`` attribute of NXcanSAS datasets.
_LENGTH_IN_ANGSTROM = {
    'a': 1.0, 'å': 1.0, 'ang': 1.0, 'angstrom': 1.0, 'angstroms': 1.0,
    'nm': 10.0, 'nanometer': 10.0, 'nanometers': 10.0, 'nanometre': 10.0,
    'nanometres': 10.0,
    'pm': 0.01,
    'um': 1e4, 'µm': 1e4, 'μm': 1e4, 'micron': 1e4, 'microns': 1e4,
    'mm': 1e7,
    'cm': 1e8,
    'm': 1e10, 'meter': 1e10, 'meters': 1e10, 'metre': 1e10, 'metres': 1e10,
}


def q_unit_to_angstrom(units, what='Q'):
    """Factor converting an inverse-length quantity stored in *units* to 1/Å.

    Reads the ``units`` attribute of an NXcanSAS Q, Q-resolution or slit
    length dataset: ``'1/angstrom'``, ``'1/nm'``, ``'nm^-1'``, ``'A-1'``,
    ``'1/m'`` and similar spellings. Absent or empty units return 1.0: files
    without unit metadata have always been read as 1/Å, and still are.

    Args:
        units: The attribute value (str, bytes, or None).
        what: Name of the quantity, for the error message.

    Returns:
        float: multiply the stored values by this to get 1/Å.

    Raises:
        ValueError: *units* is given but is not a recognised inverse length.
    """
    if units is None:
        return 1.0
    if isinstance(units, bytes):
        units = units.decode('utf-8', errors='replace')
    if hasattr(units, 'ndim') and getattr(units, 'ndim', 0) >= 1:
        flat = np.asarray(units).ravel().tolist()
        units = flat[0] if flat else ''
        if isinstance(units, bytes):
            units = units.decode('utf-8', errors='replace')
    text = ''.join(str(units).split()).lower()
    if not text:
        return 1.0
    base = None
    if text.startswith('1/'):
        base = text[2:]
    elif text.startswith('inverse'):
        base = text[len('inverse'):]
    else:
        for tail in ('^-1', '**-1', '⁻¹', '-1'):
            if text.endswith(tail):
                base = text[:-len(tail)]
                break
    length = _LENGTH_IN_ANGSTROM.get(base) if base else None
    if length is None:
        raise ValueError(
            f"{what} has units '{units}', which pyIrena does not recognise as an "
            "inverse length. Supported: 1/angstrom, 1/nm, 1/m, 1/um, 1/mm, 1/pm "
            "(also written as nm^-1, A-1, ...). Fix the units attribute in the file."
        )
    return 1.0 / length


def _read_text_lines(filepath):
    """Read a data file as text, tolerating whichever encoding it arrived in.

    Instrument software writes headers in whatever the authoring machine used.
    UTF-8 is overwhelmingly the common case and is tried first, with
    ``utf-8-sig`` so that a byte-order mark from a Windows editor is consumed
    rather than glued onto the first value.  A file that is not valid UTF-8 —
    typically an older cp1252/ISO-8859-1 header carrying a degree sign or an
    Angstrom — then falls back to latin-1, which cannot fail: every byte maps
    to a code point.  Only the header text can be affected either way; the
    numeric columns are ASCII in any of these encodings.

    Reading with the platform default instead (what ``open(path)`` does) makes
    the same file load on Linux and raise UnicodeDecodeError on Windows.

    Args:
        filepath: Path to the text data file.

    Returns:
        list[str]: The file's lines, newlines included.
    """
    try:
        with open(filepath, 'r', encoding='utf-8-sig') as f:
            return f.readlines()
    except UnicodeDecodeError:
        logging.info(
            f"{os.path.basename(filepath)} is not UTF-8; re-reading as latin-1"
        )
        with open(filepath, 'r', encoding='latin-1') as f:
            return f.readlines()


# Lines starting with one of these are comments wherever they appear.
_COMMENT_STARTS = ('#', '!', '%')

# Fortran double-precision exponent: 1.0D-03, 2.5d+1.
_FORTRAN_EXP = re.compile(r'(?<=[0-9.])[dD](?=[+-]?[0-9])')

# How the columns of a data line may be separated. Tried in this order; on a
# tie (same size of data block) the earlier one wins, so ordinary files read
# exactly as before. In the decimal-comma variants a token containing '.' is
# not a number, and they come last, so "1,5" stays a comma-separated pair
# unless the file can only be read with decimal commas.
_TEXT_LAYOUTS = (
    ('whitespace', None, False),
    ('comma', ',', False),
    ('semicolon', ';', False),
    ('whitespace, decimal comma', None, True),
    ('semicolon, decimal comma', ';', True),
)


def _parse_text_number(token, decimal_comma):
    """Float value of one column token, or None if it is not a number."""
    token = token.strip()
    if not token:
        return None
    if decimal_comma:
        if '.' in token:
            return None
        token = token.replace(',', '.')
    token = _FORTRAN_EXP.sub('e', token)
    try:
        return float(token)
    except ValueError:
        return None


def _parse_text_row(line, delimiter, decimal_comma):
    """Numbers on one line, or None when the line is not all numbers."""
    tokens = line.split(delimiter)
    if delimiter is not None:
        # One trailing delimiter ("0.01,10,1,") is common; drop empty tails.
        while tokens and not tokens[-1].strip():
            tokens.pop()
    if not tokens:
        return None
    values = []
    for tok in tokens:
        v = _parse_text_number(tok, decimal_comma)
        if v is None:
            return None
        values.append(v)
    return values


def _strip_text_line(line):
    """The line without inline '#' comments and surrounding space; '' when
    the line is blank or a comment line."""
    line = line.strip()
    if not line or line.startswith(_COMMENT_STARTS):
        return ''
    if '#' in line:
        line = line.split('#', 1)[0].strip()
    return line


def _numeric_in_any_layout(line):
    """True when *line* reads as numbers in any of the accepted layouts."""
    return any(_parse_text_row(line, d, dc) is not None for _, d, dc in _TEXT_LAYOUTS)


def _longest_numeric_block(content, delimiter, decimal_comma):
    """Longest run of consecutive lines that are all numbers with the same
    number of columns (at least two). Returns (length, start, n_columns)."""
    best = (0, -1, 0)
    run_len = run_start = run_cols = 0
    for idx, line in content:
        row = _parse_text_row(line, delimiter, decimal_comma)
        n = len(row) if row is not None else 0
        if n >= 2 and n == run_cols:
            run_len += 1
        elif n >= 2:
            run_len, run_start, run_cols = 1, idx, n
        else:
            run_len = run_cols = 0
        if run_len > best[0]:
            best = (run_len, run_start, run_cols)
    return best


def _parse_text_columns(lines):
    """Find the numeric data in a text SAS file and return it as an array.

    The column separator and the first data line are chosen from the data
    themselves: the layout that reads the longest block of lines with the
    same number of numeric columns wins. Lines before that block are header
    (a header line with a comma no longer makes a whitespace file
    comma-separated, and a numeric header line with a different column count
    is not taken as data). Text lines after the last data line are skipped
    as a trailer. Lines starting with '#', '!' or '%' and blank lines are
    ignored anywhere.

    Kept as errors, because guessing would change the data: a data line with
    a different number of columns (ragged file), or a text line between data
    lines.

    Args:
        lines: The file's lines (from :func:`_read_text_lines`).

    Returns:
        tuple: ``(data, info)`` — a 2-D float array, and a dict with
        ``layout`` (str), ``n_header_lines`` and ``n_trailer_lines``.

    Raises:
        ValueError: no numeric block of at least two columns, or a ragged or
            interrupted block.
    """
    content = [(i, s) for i, s in ((i, _strip_text_line(raw)) for i, raw in enumerate(lines))
               if s]
    if not content:
        raise ValueError("the file has no data lines")

    best = None
    for name, delimiter, decimal_comma in _TEXT_LAYOUTS:
        length, start, n_cols = _longest_numeric_block(content, delimiter, decimal_comma)
        if length == 0:
            continue
        if best is None or length > best[0]:
            best = (length, start, n_cols, name, delimiter, decimal_comma)
    if best is None:
        raise ValueError("no lines with at least two numeric columns were found")
    _, start, n_cols, name, delimiter, decimal_comma = best

    rows = []
    first_line = None
    n_header = 0
    trailer_from = None
    for i, s in content:
        row = _parse_text_row(s, delimiter, decimal_comma)
        if i < start:
            if row is not None and len(row) == n_cols:
                raise ValueError(
                    f"line {i + 1} looks like data but is separated from the data "
                    "below it by a text line; remove the text or mark it with '#'")
            n_header += 1
            continue
        if row is None:
            if _numeric_in_any_layout(s):
                raise ValueError(
                    f"line {i + 1} is written differently from the data lines "
                    f"({name}-separated)")
            if trailer_from is None:
                trailer_from = i
            continue
        if trailer_from is not None:
            raise ValueError(
                f"line {trailer_from + 1} is text between data lines; "
                "remove it or mark it as a comment with '#'")
        if len(row) != n_cols:
            raise ValueError(
                f"line {i + 1} has {len(row)} columns where the data have {n_cols}")
        if first_line is None:
            first_line = s
        rows.append(row)
    n_trailer = 0 if trailer_from is None else sum(1 for i, _ in content
                                                    if i >= trailer_from)
    data = np.array(rows, dtype=float)

    # A header that happens to be all numbers with the data's column count,
    # such as a date "2024 03 01", is not caught above. Drop the first row
    # only when it cannot be a data point: all its fields are integers while
    # the rest of the first column is not, and its first value lies more than
    # a factor 10 outside the rest of the first column.
    if data.shape[0] >= 3:
        tokens = [t for t in first_line.split(delimiter) if t.strip()]
        ints_only = all(re.fullmatch(r'[+-]?\d+', t.strip()) for t in tokens)
        rest_q = data[1:, 0]
        rest_has_fraction = bool(np.any(rest_q != np.round(rest_q)))
        pos = rest_q[np.isfinite(rest_q) & (rest_q > 0)]
        q0 = data[0, 0]
        outside = bool(pos.size and np.isfinite(q0)
                       and (q0 > 10 * pos.max() or q0 < pos.min() / 10))
        if ints_only and rest_has_fraction and outside:
            data = data[1:]
            n_header += 1

    return data, {'layout': name, 'n_header_lines': n_header,
                  'n_trailer_lines': n_trailer}


def readTextFile(path, filename, error_fraction=0.05, q_unit='1/A'):
    """
    Read text data files (.dat, .txt, .csv) with Q, Intensity, and optional
    Error columns.

    The layout is found from the data lines (see :func:`_parse_text_columns`):
    whitespace-, comma- or semicolon-separated, decimal commas when the file
    can only be read that way, Fortran exponents (``1.0D-03``), any number of
    header lines, and trailing text lines. A header line with a comma does
    not make a whitespace file comma-separated. A ragged data block, or text
    between data lines, is still an error.

    Rows are returned in increasing Q. Rows at the same Q are kept and
    counted (``n_duplicate_q``); the fits merge them with the shared point
    rule of :mod:`pyirena.core.fit_data`.

    Files with only 2 columns (Q and I) are accepted. In that case the uncertainty
    is generated as  Error = Intensity * error_fraction  so that downstream tools
    always receive valid uncertainty data.

    Args:
        path: Directory path
        filename: File name
        error_fraction: Fraction of intensity used to generate uncertainty when no
                        error column is present in the file (default 0.05 = 5%).
        q_unit: Unit of the Q (and dQ) column in the file. One of
                ``Q_UNIT_TO_ANGSTROM``'s keys. Q is converted to 1/Å
                (pyIrena's native unit) on read. Default '1/A' (no conversion).

    Returns:
        dict: Dictionary with 'Q', 'Intensity', 'Error', 'dQ' and
              'error_generated' keys, plus how the file was read: 'layout',
              'n_header_lines', 'n_trailer_lines', 'was_sorted',
              'n_duplicate_q'. Returns None if the file cannot be read
              (the reason is logged).

    Raises:
        ValueError: If q_unit is not a recognized unit key.
    """
    if q_unit not in Q_UNIT_TO_ANGSTROM:
        raise ValueError(
            f"Unknown q_unit '{q_unit}'; must be one of {sorted(Q_UNIT_TO_ANGSTROM)}"
        )

    filepath = os.path.join(path, filename)

    try:
        # Try to read the file, detecting and skipping header rows
        # First, read all lines to find where numeric data starts
        lines = _read_text_lines(filepath)

        data, layout = _parse_text_columns(lines)
        if layout['n_header_lines'] or layout['n_trailer_lines']:
            logging.info(
                f"{filename}: {layout['layout']}-separated; skipped "
                f"{layout['n_header_lines']} header and "
                f"{layout['n_trailer_lines']} trailing text line(s)"
            )

        if data.ndim == 1:
            # Single row, reshape
            data = data.reshape(1, -1)

        # Check number of columns
        if data.shape[1] < 2:
            logging.error(f"Text file {filename} must have at least 2 columns (Q, Intensity)")
            return None

        # Rows in increasing Q (stable, so equal-Q rows keep file order).
        # Several tools need an increasing grid; descending files are common.
        # Points at the same Q are kept and counted: every fit merges them
        # with the shared point rule (core.fit_data), so import does not
        # average measured points on its own.
        q_col = data[:, 0]
        q_fin = q_col[np.isfinite(q_col)]
        was_sorted = bool(np.any(np.diff(q_fin) < 0))
        if was_sorted:
            data = data[np.argsort(q_col, kind='stable')]
            logging.info(f"{filename}: rows sorted to increasing Q")
        q_fin = np.sort(q_fin)
        n_duplicate_q = int(np.sum(np.diff(q_fin) == 0))
        if n_duplicate_q:
            logging.info(f"{filename}: {n_duplicate_q} row(s) repeat a Q value")

        Q = data[:, 0]
        I = data[:, 1]

        # Convert Q (and dQ, which shares Q's units) to 1/Å if needed
        q_scale = Q_UNIT_TO_ANGSTROM[q_unit]
        if q_scale != 1.0:
            Q = Q * q_scale
            logging.info(
                f"{filename}: Q converted from {q_unit} to 1/Å (×{q_scale:g})"
            )

        # Check for error column; generate from intensity if absent
        error_generated = data.shape[1] < 3
        if not error_generated:
            error = data[:, 2]
        else:
            error = I * error_fraction
            logging.info(
                f"No uncertainty column in {filename}; "
                f"generated as I × {error_fraction:.4f} (fractional uncertainty)"
            )

        # Check for dQ column
        dQ = None
        if data.shape[1] >= 4:
            dQ = data[:, 3]
            if q_scale != 1.0:
                dQ = dQ * q_scale

        logging.info(f"Successfully read text file {filename} with {len(Q)} data points")
        return {
            'Q': Q,
            'Intensity': I,
            'Error': error,
            'dQ': dQ,
            # True when Error was made up as I × error_fraction (no column).
            'error_generated': error_generated,
            # How the file was read, for the conversion note.
            'layout': layout['layout'],
            'n_header_lines': layout['n_header_lines'],
            'n_trailer_lines': layout['n_trailer_lines'],
            'was_sorted': was_sorted,
            'n_duplicate_q': n_duplicate_q,
        }

    except Exception as e:
        logging.error(f"Error reading text file {filename}: {e}")
        return None


class NoScatteringDataError(ValueError):
    """Raised when a loaded SAS file has no usable Q/Intensity data.

    Covers both missing datasets and datasets that are present but empty or
    0-dimensional — the signature of a sample that did not scatter, an
    aborted measurement, or a corrupted file. A single exception type raised
    at the point of loading lets every caller (GUI panels, the batch API)
    show one clear message instead of each hitting a different downstream
    numpy error (``len() of unsized object``, ``too many indices for
    array``, mismatched broadcast shapes, ...).
    """


def _require_scattering_data(Q, Intensity, filename):
    """Raise :class:`NoScatteringDataError` if Q/Intensity are empty or scalar."""
    def _bad(arr):
        return arr is None or np.ndim(arr) == 0 or np.size(arr) == 0

    if _bad(Q) or _bad(Intensity):
        raise NoScatteringDataError(
            f"'{filename}' has no usable scattering data (Q/Intensity arrays "
            "are empty). The sample likely did not scatter, the measurement "
            "was aborted, or the file is corrupted. Skip this file."
        )


def readSimpleHDF5(path, filename):
    """
    Read simple HDF5 files with basic structure (e.g., /entry1/data1/Q and /entry1/data1/I).
    Fallback reader for files that don't follow full NXcanSAS standard.
    """
    Filepath = os.path.join(path, filename)
    try:
        with open_h5(Filepath, 'r') as f:
            # Try common simple structures
            possible_paths = [
                ('entry1/data1', 'Q', 'I'),
                ('entry/data', 'Q', 'I'),
                ('data', 'Q', 'I'),
                ('', 'Q', 'I'),  # Root level
                ('', 'Q', 'Intensity'),
            ]

            for base, q_name, i_name in possible_paths:
                q_path = f"{base}/{q_name}".strip('/') if base else q_name
                i_path = f"{base}/{i_name}".strip('/') if base else i_name

                if q_path in f and i_path in f:
                    Q = f[q_path][()]
                    I = f[i_path][()]
                    q_units = f[q_path].attrs.get('units')
                    q_factor = q_unit_to_angstrom(q_units, f"Q in {filename}")
                    if q_factor != 1.0:
                        Q = np.asarray(Q, dtype=float) * q_factor

                    # Try to find error data
                    error = None
                    dQ = None
                    for err_name in ['Idev', 'Error', 'error', 'I_error']:
                        err_path = f"{base}/{err_name}".strip('/') if base else err_name
                        if err_path in f:
                            error = f[err_path][()]
                            break

                    for dq_name in ['Qdev', 'dQ', 'Q_error']:
                        dq_path = f"{base}/{dq_name}".strip('/') if base else dq_name
                        if dq_path in f:
                            dQ = f[dq_path][()]
                            dq_units = f[dq_path].attrs.get('units', q_units)
                            dq_factor = q_unit_to_angstrom(dq_units,
                                                           f"Q resolution in {filename}")
                            if dq_factor != 1.0:
                                dQ = np.asarray(dQ, dtype=float) * dq_factor
                            break

                    _require_scattering_data(Q, I, filename)

                    logging.info(f"Successfully read simple HDF5 file {filename} using path {base}")
                    return {
                        'Intensity': I,
                        'Q': Q,
                        'Error': error,
                        'dQ': dQ,
                    }

            logging.warning(f"No recognizable data structure found in {filename}")
            return None
    except NoScatteringDataError:
        raise
    except Exception as e:
        logging.error(f"Error reading simple HDF5 file {filename}: {e}")
        return None


def _attr_first_str(value):
    """Normalise an HDF5 attribute value to a plain string.

    Handles scalars, bytes, and shape-(1,)/array attributes (NeXus often
    stores text attributes as 1-element arrays). For multi-element string
    attributes (e.g. ``I_axes = ['Q']`` or ``'Q,Q'``) the first token is
    returned, which is what 1D SAS data needs.
    """
    if value is None:
        return None
    # Unwrap numpy arrays / lists to their first element.
    if hasattr(value, 'ndim') and getattr(value, 'ndim', 0) >= 1:
        if value.size == 0:
            return None
        value = value.flat[0]
    elif isinstance(value, (list, tuple)):
        if not value:
            return None
        value = value[0]
    if isinstance(value, bytes):
        value = value.decode('utf-8', errors='replace')
    value = str(value)
    # Comma-separated axis lists -> first axis.
    if ',' in value:
        value = value.split(',')[0]
    return value.strip()


def _attr_all_str(value):
    """Normalise an HDF5 attribute to a list of tokens, splitting on commas.

    Unlike :func:`_attr_first_str` (which returns only the first token), this
    preserves every token — needed to detect the NXcanSAS slit-length
    declaration ``Q@resolutions = 'dQw,dQl'``, where ``dQl`` is the second
    token.
    """
    if value is None:
        return []
    if hasattr(value, 'ndim') and getattr(value, 'ndim', 0) >= 1:
        tokens = [t for t in np.asarray(value).ravel().tolist()]
    elif isinstance(value, (list, tuple)):
        tokens = list(value)
    else:
        tokens = [value]
    out = []
    for tok in tokens:
        if isinstance(tok, bytes):
            tok = tok.decode('utf-8', errors='replace')
        out.extend(part.strip() for part in str(tok).split(',') if part.strip())
    return out


def find_all_sasdata(hdf5_file):
    """Find every plottable SAS data group in an open HDF5 file.

    A SAS data group is any group with ``canSAS_class == 'SASdata'`` or any
    ``NXdata`` group carrying a ``signal`` attribute (the loose generic-NeXus
    convention used by some canSAS example files).

    Returns a list of dicts, one per dataset, in file order::

        {'path': '<hdf5 path to the NXdata group>',
         'entry': '<hdf5 path to the parent SASentry, or None>',
         'name': '<human-readable label>'}
    """
    found = []

    def visit(name, obj):
        if not isinstance(obj, h5py.Group):
            return
        cls = _attr_first_str(obj.attrs.get('canSAS_class'))
        nx = _attr_first_str(obj.attrs.get('NX_class'))
        is_sasdata = (cls == 'SASdata') or (nx == 'NXdata' and 'signal' in obj.attrs)
        if not is_sasdata:
            return
        # Prefer an explicit canSAS_name, else the group's own basename.
        label = _attr_first_str(obj.attrs.get('canSAS_name')) or name.rsplit('/', 1)[-1]
        # Parent path is everything up to the last '/'.
        parent = name.rsplit('/', 1)[0] if '/' in name else None
        found.append({'path': name, 'entry': parent, 'name': label,
                      'canSAS_class': cls})

    hdf5_file.visititems(visit)
    return found


def _selectable_sasdata(f):
    """The list of SAS I(Q) curves a user would choose between.

    Restricts to groups explicitly marked ``canSAS_class == 'SASdata'`` so that
    auxiliary NXdata (raw fly scans, transmission spectra) are not offered as
    analysable curves. Falls back to every discovered data group for loose
    files that omit ``canSAS_class`` entirely.
    """
    all_data = find_all_sasdata(f)
    strict = [d for d in all_data if d.get('canSAS_class') == 'SASdata']
    return strict if strict else all_data


def _resolve_default_path(f):
    """Follow the NeXus ``@default`` attribute chain from the file root down to
    the canonical SAS data group.

    NXcanSAS uses ``@default`` at each level (root → NXentry → NXsubentry →
    NXdata) to mark the intended default plottable data. This walks that chain
    until it lands on a SAS data group, returning its path (or ``None`` if the
    chain does not resolve to one).
    """
    loc = ''  # '' == root
    for _ in range(10):  # guard against malformed/cyclic @default chains
        obj = f[loc] if loc else f
        if loc:
            cls = _attr_first_str(obj.attrs.get('canSAS_class'))
            nx = _attr_first_str(obj.attrs.get('NX_class'))
            if cls == 'SASdata' or (nx == 'NXdata' and 'signal' in obj.attrs):
                return loc
        nxt = _attr_first_str(obj.attrs.get('default'))
        if not nxt:
            break
        child = f"{loc}/{nxt}".strip('/')
        if child not in f:
            break
        loc = child
    return None


def _is_smr(d):
    """True when a dataset dict belongs to a Matilda slit-smeared (SMR) entry.

    Matilda always writes slit-smeared data under a group whose name ends with
    ``_SMR`` (e.g. ``entry/SampleName_SMR/sasdata``). Checking the HDF5 path
    is sufficient — the convention is stable because the USAXS pipeline is
    controlled by the same codebase.
    """
    path = d.get('path', '') or ''
    entry = d.get('entry', '') or ''
    return '_SMR/' in path or entry.endswith('_SMR')


def _filter_smr(datasets):
    """Return *datasets* with slit-smeared (SMR) entries removed.

    If all entries are SMR (shouldn't happen with well-formed files) the
    original list is returned unchanged so the caller always has something to
    load.
    """
    non_smr = [d for d in datasets if not _is_smr(d)]
    return non_smr if non_smr else datasets


def _ordered_sasdata(f, include_smr=False):
    """Selectable SAS curves with the ``@default`` dataset first.

    So ``[0]`` is always the file's canonical dataset (the one NXcanSAS marks
    ``@default`` — desmeared for Matilda USAXS files), while the rest preserve
    file order for the dataset picker.

    By default, slit-smeared copies (``_SMR`` entries written by Matilda) are
    stripped so that USAXS files presenting two copies of the same data never
    trigger the picker or the multi-dataset CLI warning.  Pass
    ``include_smr=True`` (used by the GUI "Slit smeared data" option) to keep
    them so the user can select the smeared curve.
    """
    selectable = _selectable_sasdata(f)
    datasets = selectable if include_smr else _filter_smr(selectable)
    default_path = _resolve_default_path(f)
    if default_path:
        for i, d in enumerate(datasets):
            if d['path'] == default_path and i != 0:
                datasets.insert(0, datasets.pop(i))
                break
    return datasets


def _smr_sibling_path(f, default_path):
    """Path to the ``_SMR`` slit-smeared sibling of a desmeared SASdata group.

    Matilda writes the desmeared curve under ``entry/<name>/sasdata`` and its
    slit-smeared twin under ``entry/<name>_SMR/sasdata``.  Given the desmeared
    (``@default``) path, return the smeared sibling's path, or ``None`` when the
    file has no slit-smeared entry.
    """
    if not default_path:
        # No resolved default: fall back to any SMR dataset present.
        smr = [d for d in _selectable_sasdata(f) if _is_smr(d)]
        return smr[0]['path'] if smr else None
    parts = default_path.rsplit('/', 1)
    if len(parts) == 2:
        entry, leaf = parts
        candidate = f"{entry}_SMR/{leaf}"
        if candidate in f:
            return candidate
    smr = [d for d in _selectable_sasdata(f) if _is_smr(d)]
    return smr[0]['path'] if smr else None


def primary_sasdata_path(f, prefer_slit_smeared=False):
    """Path of the SAS curve pyIrena reads by default from an open file.

    This is the one rule every reader uses to pick a curve: the NXcanSAS
    ``@default`` dataset first, slit-smeared ``_SMR`` copies skipped unless
    they are all the file holds.  With ``prefer_slit_smeared`` the ``_SMR``
    sibling of that dataset is returned when the file has one.

    Args:
        f: Open ``h5py.File``.
        prefer_slit_smeared: Return the slit-smeared copy when one exists.

    Returns:
        The HDF5 path of the SASdata group, or ``None`` when the file has no
        recognisable NXcanSAS data group (callers may then try
        :func:`readSimpleHDF5`).
    """
    if prefer_slit_smeared:
        default_path = _resolve_default_path(f)
        if default_path is None:
            ordered = _ordered_sasdata(f)
            default_path = ordered[0]['path'] if ordered else None
        smr_path = _smr_sibling_path(f, default_path)
        if smr_path is not None:
            return smr_path
    datasets = _ordered_sasdata(f)
    return datasets[0]['path'] if datasets else None


def _read_one_sasdata(f, data_path):
    """Read a single SASdata (NXdata) group into the standard ``Data`` dict.

    Robust to the two NXcanSAS axis conventions: the strict ``I_axes``
    attribute and the loose generic-NeXus ``axes`` attribute, falling back to
    a direct ``Q`` lookup. Likewise tolerates a missing ``signal`` attribute
    (falls back to ``I``) and missing ``uncertainties`` / ``resolutions``
    pointers (falls back to ``Idev`` / ``Qdev``).
    """
    grp = f[data_path]
    attributes = grp.attrs

    # Initialise all output variables so the return dict is always complete.
    intensity = None
    Int_attributes = {}
    units = None
    Kfactor = None
    OmegaFactor = None
    blankname = None
    thickness = None
    label = ""
    Q = None
    Q_attributes = {}
    Error = None
    Error_attributes = {}
    dQ = None
    dQ_attributes = {}

    # --- Intensity (signal) --------------------------------------------------
    signal_name = _attr_first_str(attributes.get('signal')) or 'I'
    i_path = f"{data_path}/{signal_name}"
    if i_path not in f and f"{data_path}/I" in f:
        i_path = f"{data_path}/I"          # last-resort fallback
    if i_path in f:
        dataset = f[i_path]
        intensity = dataset[()]
        # Copy attributes before the file is closed.  Returning h5py's live
        # AttributeManager made downstream public-API records unusable after
        # readGenericNXcanSAS returned.
        Int_attributes = dict(dataset.attrs)
        units = Int_attributes.get('units')
        # Kfactor and other instrument-specific attributes are only present in
        # USAXS/calibrated data files; use .get() so plain NXcanSAS files read
        # without errors.
        Kfactor = Int_attributes.get("Kfactor")
        OmegaFactor = Int_attributes.get("OmegaFactor")
        blankname = Int_attributes.get("blankname")
        thickness = Int_attributes.get("thickness")
        label = Int_attributes.get("label", "")

    # --- Q axis: I_axes (strict NXcanSAS) | axes (generic NeXus) | 'Q' -------
    q_name = (_attr_first_str(attributes.get('I_axes'))
              or _attr_first_str(attributes.get('axes'))
              or 'Q')
    q_path = f"{data_path}/{q_name}"
    if q_path not in f and f"{data_path}/Q" in f:
        q_path = f"{data_path}/Q"          # last-resort fallback
    if q_path in f:
        dataset = f[q_path]
        Q = dataset[()]
        Q_attributes = dict(dataset.attrs)

    # --- Error (uncertainties pointer, else 'Idev') --------------------------
    uncertainties_key = _attr_first_str(Int_attributes.get('uncertainties')) or 'Idev'
    err_path = f"{data_path}/{uncertainties_key}"
    if err_path in f:
        dataset = f[err_path]
        Error = dataset[()]
        Error_attributes = dict(dataset.attrs)

    # --- Q resolution (resolutions pointer, else 'Qdev') ---------------------
    # Q@resolutions lists every resolution contribution, and 'dQl' (the scalar
    # slit length) is a legitimate entry -- for slit-smeared data with no
    # per-point width it can be the ONLY entry.  It is not a per-point
    # resolution, so it must never be picked up as dQ: doing so returns a 0-d
    # scalar that every downstream consumer then indexes as an array.  The
    # slit length is read separately into slit_length just below.
    _res_tokens = [
        t for t in _attr_all_str(Q_attributes.get('resolutions')) if t != 'dQl'
    ]
    resolutions_key = _res_tokens[0] if _res_tokens else 'Qdev'
    dq_path = f"{data_path}/{resolutions_key}"
    if dq_path in f:
        dataset = f[dq_path]
        dQ = dataset[()]
        dQ_attributes = dict(dataset.attrs)

    # Guard against files already written with a malformed per-point
    # resolution (a 0-d 'Qdev' holding a slit length, produced by older
    # pyirena versions before this was fixed).  Such a file reads back as a
    # scalar even with the token filter above, so validate the shape.
    if dQ is not None:
        _dq_arr = np.asarray(dQ)
        if _dq_arr.ndim != 1 or _dq_arr.size != np.asarray(Q).size:
            logging.warning(
                "Ignoring malformed per-point resolution '%s' in %s "
                "(shape %s, expected 1-D of length %d).",
                resolutions_key,
                os.path.basename(getattr(f, 'filename', '') or data_path),
                _dq_arr.shape,
                int(np.asarray(Q).size),
            )
            dQ = None
            dQ_attributes = {}

    # --- Slit-smearing metadata (NXcanSAS slit-length resolution) ------------
    # Slit-smeared data declare Q@resolutions="dQw,dQl": the per-point width
    # dQw becomes dQ (above), and the scalar dQl is the slit (half-)length that
    # drives model smearing.  Presence of dQl -> the loaded curve IS slit
    # smeared; absence -> pinhole (slit_length 0.0).  This transparent,
    # attribute-driven detection matches how SasView decides to smear, so files
    # from any NXcanSAS pipeline (not just Matilda's ``_SMR`` naming) work.
    slit_length = 0.0
    dql_units = None
    resolution_tokens = _attr_all_str(Q_attributes.get('resolutions'))
    has_dql = 'dQl' in resolution_tokens or f"{data_path}/dQl" in f
    if has_dql and f"{data_path}/dQl" in f:
        try:
            dql_ds = f[f"{data_path}/dQl"]
            slit_length = float(np.asarray(dql_ds[()]).ravel()[0])
            dql_units = dql_ds.attrs.get('units')
        except Exception:
            slit_length = 0.0
    is_slit_smeared = slit_length > 0

    fname = os.path.basename(getattr(f, 'filename', '') or data_path)
    _require_scattering_data(Q, intensity, fname)

    # --- Units: everything Q-like comes back in 1/Å ---------------------------
    # pyIrena computes in 1/Å. A file that labels Q in 1/nm (or another inverse
    # length) is converted here, at the one reader every tool uses, so no
    # analysis sees nm⁻¹ numbers as Å⁻¹. dQ and the slit length are converted
    # by their own units attribute, falling back to Q's when they have none.
    # Data without any units attribute are taken as 1/Å, as they always were.
    q_units_raw = Q_attributes.get('units')
    q_factor = q_unit_to_angstrom(q_units_raw, f"Q in {fname}")
    q_unit_original = None
    if q_factor != 1.0:
        Q = np.asarray(Q, dtype=float) * q_factor
        q_unit_original = _attr_first_str(q_units_raw)
        Q_attributes['units'] = '1/angstrom'
        Q_attributes['units_original'] = q_unit_original
        logging.info("%s: Q converted from %s to 1/angstrom (x%g)",
                     fname, q_unit_original, q_factor)
    if dQ is not None:
        dq_units = dQ_attributes.get('units', q_units_raw)
        dq_factor = q_unit_to_angstrom(dq_units, f"Q resolution in {fname}")
        if dq_factor != 1.0:
            dQ = np.asarray(dQ, dtype=float) * dq_factor
            dQ_attributes['units'] = '1/angstrom'
    if slit_length > 0:
        sl_units = dql_units if dql_units is not None else q_units_raw
        slit_length = slit_length * q_unit_to_angstrom(sl_units, f"slit length in {fname}")

    return {
        'Intensity': intensity,
        'Q': Q,
        'dQ': dQ,
        'Error': Error,
        'units': units,
        'Int_attributes': Int_attributes,
        'Q_attributes': Q_attributes,
        'Error_Attributes': Error_attributes,
        'dQ_Attributes': dQ_attributes,
        "Kfactor": Kfactor,
        "OmegaFactor": OmegaFactor,
        "blankname": blankname,
        "thickness": thickness,
        'label': label,
        # Canonical slit-smearing fields carried end-to-end (see slit-smearing
        # plan §3.2): slit_length in 1/Å (0.0 => pinhole), is_slit_smeared bool.
        'slit_length': slit_length,
        'is_slit_smeared': is_slit_smeared,
        # Where the curve was read from, and the unit Q had in the file when
        # it was not already 1/Å (None otherwise). Writers that replace a
        # curve in a copy of this file use data_path to find it again.
        'data_path': data_path,
        'q_unit_original': q_unit_original,
    }


def list_nxcansas_datasets(path, filename, include_smr=False):
    """List every SAS data group in an NXcanSAS file (without loading arrays).

    Convenience wrapper around :func:`find_all_sasdata` that opens the file.
    Used by the GUI to offer a dataset picker and by the CLI to report how
    many datasets a multi-dataset file contains.

    Parameters
    ----------
    include_smr : bool
        When True, keep slit-smeared (``_SMR``) entries in the list so the GUI
        can offer them for selection.  Default False (desmeared only).

    Returns a list of ``{'path', 'entry', 'name'}`` dicts (see
    :func:`find_all_sasdata`).
    """
    Filepath = os.path.join(path, filename)
    with open_h5(Filepath, 'r') as f:
        return _ordered_sasdata(f, include_smr=include_smr)


def file_has_smr_entry(path, filename):
    """True when the NXcanSAS file contains a slit-smeared (``_SMR``) dataset.

    Lets the GUI decide whether to show the "Slit smeared data" checkbox for a
    given file (only Matilda-style files carrying both a desmeared and a
    slit-smeared copy need it).
    """
    Filepath = os.path.join(path, filename)
    with open_h5(Filepath, 'r') as f:
        return any(_is_smr(d) for d in _selectable_sasdata(f))


def readGenericNXcanSAS(path, filename, data_path=None, prefer_slit_smeared=False):
    """Read NXcanSAS data from a NeXus file.

    Only the minimum required to plot/analyse is needed: a Q/I(/Idev) triplet
    inside a SASdata group. The reader tolerates both the strict NXcanSAS
    ``I_axes`` attribute and the loose generic-NeXus ``axes`` attribute, and
    accepts SASentry groups written as either ``NXentry`` (Igor/Irena) or
    ``NXsubentry`` (pyirena).

    Args:
        path:      Directory containing the file.
        filename:  File name.
        data_path: Optional explicit HDF5 path to a specific SASdata group
                   (as returned by :func:`list_nxcansas_datasets`). When given,
                   exactly that dataset is read. When ``None`` and the file
                   holds more than one dataset, the FIRST one is read and a
                   warning is logged listing all available datasets — callers
                   that want user selection should call
                   :func:`list_nxcansas_datasets` first.

    Returns:
        dict with keys ``Intensity``, ``Q``, ``dQ``, ``Error`` (+ attribute
        sub-dicts), or ``None`` if no SAS data could be located. Falls back to
        :func:`readSimpleHDF5` for files with no recognisable NXcanSAS group.
    """
    Filepath = os.path.join(path, filename)
    with open_h5(Filepath, 'r') as f:
        # If the caller already chose a dataset, just read it.
        if data_path is not None:
            if data_path in f:
                return _read_one_sasdata(f, data_path)
            logging.warning(f"Requested data path '{data_path}' not found in {filename}.")
            return None

        # Slit-smeared preference: load the _SMR sibling of the @default
        # dataset when one exists (used by the "Slit smeared data" option).
        if prefer_slit_smeared:
            smr_path = primary_sasdata_path(f, prefer_slit_smeared=True)
            if smr_path is not None and _is_smr({'path': smr_path}):
                return _read_one_sasdata(f, smr_path)
            logging.info(
                f"{filename}: prefer_slit_smeared=True but no slit-smeared "
                "(_SMR) entry found; loading the default (desmeared) dataset."
            )

        # The same rule as primary_sasdata_path(f): @default first, _SMR
        # copies skipped.  The list is kept for the multi-dataset warning.
        datasets = _ordered_sasdata(f)
        if not datasets:
            logging.warning(
                f"No NXcanSAS data groups found in the file {filename}. "
                "Trying simple HDF5 reader."
            )
            return readSimpleHDF5(path, filename)

        if len(datasets) > 1:
            names = ", ".join(d['name'] for d in datasets)
            logging.warning(
                f"{filename} contains {len(datasets)} data sets ({names}). "
                f"pyIrena loaded the first one ('{datasets[0]['name']}'). "
                "Use the GUI dataset picker or pass data_path= to choose another."
            )

        return _read_one_sasdata(f, datasets[0]['path'])

def saveNXcanSAS(Sample,path, filename):

    #read stuff from the data dictionary
    Intensity = Sample["CalibratedData"]["Intensity"]
    Q = Sample["CalibratedData"]["Q"]
    Error = Sample["CalibratedData"]["Error"]
    dQ = Sample["CalibratedData"]["dQ"]
    Kfactor = Sample["CalibratedData"]["Kfactor"] if "Kfactor" in Sample["CalibratedData"] else None
    OmegaFactor = Sample["CalibratedData"]["OmegaFactor"] if "OmegaFactor" in Sample["CalibratedData"] else None
    blankname = Sample["CalibratedData"]["blankname"] if "blankname" in Sample["CalibratedData"] else None
    thickness = Sample["CalibratedData"]["thickness"] if "thickness" in Sample["CalibratedData"] else None
    label = Sample["RawData"]["filename"]
    timeStamp = Sample["RawData"]["metadata"]["timeStamp"]
    samplename = Sample["RawData"]["sample"]["name"]
    if isinstance(samplename, bytes):
        samplename = samplename.decode('utf-8')


    if "SMR_Int" in Sample["CalibratedData"]:
        SMR_Int =Sample["CalibratedData"]["SMR_Int"]
        SMR_Error =Sample["CalibratedData"]["SMR_Error"]
        SMR_Qvec =Sample["CalibratedData"]["SMR_Qvec"]
        SMR_dQ =Sample["CalibratedData"]["SMR_dQ"]
        slitLength=Sample["CalibratedData"]["slitLength"]
    else:
        SMR_Int = None
        SMR_Error = None
        SMR_Qvec = None
        SMR_dQ = None
        slitLength = None

    R_Int = Sample["reducedData"]["Intensity"]
    R_Qvec = Sample["reducedData"]["Q"]
    R_Error=Sample["reducedData"]["Error"]

    if "BlankData" in Sample:
        BL_R_Int = Sample["BlankData"]["Intensity"]
        BL_Q_vec = Sample["BlankData"]["Q"]
        BL_Error = Sample["BlankData"]["Error"]
    else:
        BL_R_Int = None
        BL_Q_vec = None
        BL_Error = None

    #this is Desmeared USAXS data, SLitSmeared data and plot data, all at once.
    # create the HDF5 NeXus file with same structure as our raw data files have...
    Filepath = os.path.join(path, filename)
    logging.info(f"Saving NXcanSAS data to {Filepath}")
    with open_h5(Filepath, "a") as f:
        # point to the default data to be plotted
        f.attrs['default']          = 'entry'   #our files have one entry input.
        # these are hopefully optional and useful.
        f.attrs['file_name']        = filename
        f.attrs['file_time']        = timeStamp
        f.attrs['instrument']       = '12IDE USAXS'
        f.attrs['creator']          = 'Matilda NeXus writer'
        f.attrs['Matilda_version']  = '1.0.0' # version 2025-07-06
        f.attrs['NeXus_version']    = '4.3.0' #2025-5-9 4.3.0 is rc, it is current.
        f.attrs['HDF5_version']     = h5py.version.hdf5_version
        f.attrs['h5py_version']     = h5py.version.version

        # now create the NXentry group called entry if does not exist
        if 'entry' not in f:
            nxentry = f.create_group('entry')

        nxentry = f['entry']
        nxentry.attrs['NX_class'] = 'NXentry'
        nxentry.attrs['canSAS_class'] = 'SASentry'
        nxentry.attrs['default']  = samplename   #modify with the most reduced data.

        #add definition as NXsas - this is location of raw AND reduced data
        # Check if 'definition' dataset exists in the entry group and delete it if present
        if 'definition' in nxentry:
            del nxentry['definition']
        nxentry.create_dataset('definition', data='NXsas')
        # other groups should be here from RAW data, so ignore.

        if Intensity is not None:
            logging.info(f"Wrote Desmeared NXcanSAS group for file {filename}. ")
            # create the NXsubentry group for Desmeared reduced data.
            newDataPath = "entry/"+samplename
            if newDataPath in f:
                logging.warning(f"NXcanSAS group {newDataPath} already exists in file {filename}. Overwriting.")
                del f[newDataPath]

            nxDataEntry = f.create_group(newDataPath)
            nxDataEntry.attrs['NX_class'] = 'NXsubentry'
            nxDataEntry.attrs['canSAS_class'] = 'SASentry'
            nxDataEntry.attrs['default'] = 'sasdata'
            nxDataEntry.attrs['title'] = samplename
            #add definition as NXcanSas
            nxDataEntry.create_dataset('definition', data='NXcanSAS')
            #add title as NXcanSas
            nxDataEntry.create_dataset('title', data=samplename)
            #add run (compulsory)
            nxDataEntry.create_dataset('run', data="run_identifier")

            # create the NXdata group for I(Q) for the avergaed data
            nxdata = nxDataEntry.create_group('sasdata')
            nxdata.attrs['NX_class'] = 'NXdata'
            nxdata.attrs['canSAS_class'] = 'SASdata'
            nxdata.attrs['signal'] = 'I'      # Y axis of default plot
            nxdata.attrs['I_axes'] = 'Q'      # X axis of default plot
            # Q_indices: 0-based index of the dimension(s) of I that Q spans.
            # 1-D data, so [0].  NXcanSAS requires it on SASdata.
            nxdata.attrs['Q_indices'] = np.array([0], dtype='i4')

            # Y axis data
            ds = nxdata.create_dataset('I', data=Intensity)
            ds.attrs['units'] = '1/cm'
            ds.attrs['uncertainties'] = 'Idev'
            ds.attrs['long_name'] = 'cm2/cm3'    # suggested X axis plot label
            ds.attrs['blankname'] = blankname
            ds.attrs['thickness'] = thickness
            ds.attrs['label'] = label
            ds.attrs['long_name'] = 'Intensity'    # suggested X axis plot label
            if Kfactor is not None:
                ds.attrs['Kfactor'] = Kfactor
            if OmegaFactor is not None:
                ds.attrs['OmegaFactor'] = OmegaFactor

            # X axis data
            ds = nxdata.create_dataset('Q', data=Q)
            ds.attrs['units'] = '1/angstrom'
            ds.attrs['long_name'] = 'Q (A^-1)'    # suggested Y axis plot label
            ds.attrs['resolutions'] = 'Qdev'

            # d X axis data
            ds = nxdata.create_dataset('Qdev', data=dQ)
            ds.attrs['units'] = '1/angstrom'
            ds.attrs['long_name'] = 'Q (A^-1)'
            # dI axis data
            ds = nxdata.create_dataset('Idev', data=Error)
            ds.attrs['units'] = 'cm2/cm3'
            ds.attrs['long_name'] = 'Uncertainties'

        if SMR_Int is not None:
            logging.info(f"Wrote SMR NXcanSAS group for file {filename}. ")
            # add the SMR data
            # create the NXsubentry group for Desmeared reduced data.
            newDataPath = "entry/"+samplename+"_SMR"
            if newDataPath in f:
                logging.warning(f"NXcanSAS group {newDataPath} already exists in file {filename}. Overwriting.")
                del f[newDataPath]

            nxDataEntry = f.create_group(newDataPath)
            nxDataEntry.attrs['NX_class'] = 'NXsubentry'
            nxDataEntry.attrs['canSAS_class'] = 'SASentry'
            nxDataEntry.attrs['default'] = 'sasdata'
            nxDataEntry.attrs['title'] = samplename
            #add definition as NXcanSas
            nxDataEntry.create_dataset('definition', data='NXcanSAS')
            #add title as NXcanSas
            nxDataEntry.create_dataset('title', data=samplename)
            #add run (compulsory)
            nxDataEntry.create_dataset('run', data="run_identifier")

            # create the NXdata group for I(Q) for the avergaed data
            nxdata = nxDataEntry.create_group('sasdata')
            nxdata.attrs['NX_class'] = 'NXdata'
            nxdata.attrs['canSAS_class'] = 'SASdata'
            nxdata.attrs['signal'] = 'I'      # Y axis of default plot
            nxdata.attrs['I_axes'] = 'Q'      # X axis of default plot
            # Q_indices: 0-based index of the dimension(s) of I that Q spans.
            # 1-D data, so [0].  NXcanSAS requires it on SASdata.
            nxdata.attrs['Q_indices'] = np.array([0], dtype='i4')

            # Y axis data
            ds = nxdata.create_dataset('I', data=SMR_Int)
            ds.attrs['units'] = '1/cm'
            ds.attrs['uncertainties'] = 'Idev'
            ds.attrs['long_name'] = 'Intensity[cm2/cm3]'    # suggested X axis plot label
            ds.attrs['Kfactor'] = Kfactor
            ds.attrs['OmegaFactor'] = OmegaFactor
            ds.attrs['blankname'] = blankname
            ds.attrs['thickness'] = thickness
            ds.attrs['label'] = label

            # X axis data
            ds = nxdata.create_dataset('Q', data=SMR_Qvec)
            ds.attrs['units'] = '1/angstrom'
            ds.attrs['long_name'] = 'Q (A^-1)'    # suggested Y axis plot label
            ds.attrs['resolutions'] = 'dQw,dQl'

            # d X axis data
            ds = nxdata.create_dataset('dQw', data=SMR_dQ)
            ds.attrs['units'] = '1/angstrom'
            ds.attrs['long_name'] = 'dQw (A^-1)'
            # slitlength
            ds = nxdata.create_dataset('dQl', data=slitLength)
            ds.attrs['units'] = '1/angstrom'
            ds.attrs['long_name'] = 'dQl (A^-1)'
            # dI axis data
            ds = nxdata.create_dataset('Idev', data=SMR_Error)
            ds.attrs['units'] = 'cm2/cm3'
            ds.attrs['long_name'] = 'Uncertainties'

        if R_Int is not None:
            logging.info(f"Wrote QRS group for file {filename}. ")
            newDataPath = "entry/"+"QRS_data"
            if newDataPath in f:
                logging.warning(f"NXcanSAS group {newDataPath} already exists in file {filename}. Overwriting.")
                del f[newDataPath]

            nxDataEntry = f.create_group(newDataPath)
            # R_Int axis data
            ds = nxDataEntry.create_dataset('Intensity', data=R_Int)
            ds.attrs['units'] = 'arb'
            ds.attrs['long_name'] = 'Intensity'    # suggested X axis plot label
            # R_Qvec axis data
            ds = nxDataEntry.create_dataset('Q', data=R_Qvec)
            ds.attrs['units'] = '1/angstrom'
            ds.attrs['long_name'] = 'Q'    # suggested X axis plot label
            # R_Error axis data
            ds = nxDataEntry.create_dataset('Error', data=R_Error)
            ds.attrs['units'] = 'arb'
            ds.attrs['long_name'] = 'Error'    # suggested X axis plot label

        if BL_R_Int is not None:
            logging.info(f"Wrote Blank data group for file {filename}. ")
            newDataPath = "entry/"+"Blank_data"
            if newDataPath in f:
                logging.warning(f"NXcanSAS group {newDataPath} already exists in file {filename}. Overwriting.")
                del f[newDataPath]

            nxDataEntry = f.create_group(newDataPath)
            # R_Int axis data
            ds = nxDataEntry.create_dataset('Intensity', data=BL_R_Int)
            ds.attrs['units'] = 'arb'
            ds.attrs['long_name'] = 'Intensity'    # suggested X axis plot label
            ds.attrs['blankname']=blankname
            # R_Qvec axis data
            ds = nxDataEntry.create_dataset('Q', data=BL_Q_vec)
            ds.attrs['units'] = '1/angstrom'
            ds.attrs['long_name'] = 'Q'    # suggested X axis plot label
            # R_Error axis data
            ds = nxDataEntry.create_dataset('Error', data=BL_Error)
            ds.attrs['units'] = 'arb'
            ds.attrs['long_name'] = 'Error'    # suggested X axis plot label



    logging.info(f"Wrote NXcanSAS data to file: {filename}")

def readMyNXcanSAS(path, filename, isUSAXS = False):
    """
    Read My own data from NXcanSAS data in Nexus file.

    Parameters:
    path (str): The directory path where the file is located.
    filename (str): The name of the Nexus file to read.

    Returns:
    dict: A dictionary containing the read data.
    """
    Sample = dict()
    Filepath = os.path.join(path, filename)
    with open_h5(Filepath, 'r') as f:
        # Start at the root
        # Find the NXcanSAS entries
        required_attributes = {'canSAS_class': 'SASentry', 'NX_class': 'NXsubentry'}
        required_items = {'definition': 'NXcanSAS'}
        SASentries =  find_matching_groups(f, required_attributes, required_items)
        logging.debug(f"Found {SASentries} entries in the file:{filename}")

        location = 'entry/QRS_data/'
        if location in f:
            Sample['reducedData'] = dict()
            dataset = _get_h5_value(f, location + "Intensity")
            if dataset is not None:
                Sample['reducedData']['Intensity'] = dataset
            dataset = _get_h5_value(f, location + "Q")
            if dataset is not None:
                Sample['reducedData']['Q'] = dataset
            dataset = _get_h5_value(f, location + "Error")
            if dataset is not None:
                Sample['reducedData']['Error'] = dataset

        location = 'entry/Blank_data/'
        if location in f:
            Sample['BlankData'] = dict()
            dataset = _get_h5_value(f, location + "Intensity")
            if dataset is not None:
                Sample['BlankData']['Intensity'] = dataset
            dataset = _get_h5_value(f, location + "Q")
            if dataset is not None:
                Sample['BlankData']['Q'] = dataset
            dataset = _get_h5_value(f, location + "Error")
            if dataset is not None:
                Sample['BlankData']['Error'] = dataset
            # BL_R_Int = Sample["BlankData"]["Intensity"]
            # BL_Q_vec = Sample["BlankData"]["Q"]
            # BL_Error = Sample["BlankData"]["Error"]

        #location = 'entry/'+filename.split('.')[0]+'_SMR/'
        # location is the first of entries from SASentries which contains string _SMR
        location = next((entry + '/' for entry in SASentries if '_SMR' in entry), None)
        logging.debug(f"Found SMR entry at: {location}")
        if 'CalibratedData' not in Sample:
            Sample['CalibratedData'] = dict()

        if location is not None and location in f:
            isUSAXS = True      #have SMR data, assume USAXS setup

            dataset = _get_h5_value(f, location + "sasdata/I")
            if dataset is not None:
                Sample['CalibratedData']['SMR_Int'] = dataset
            dataset = _get_h5_value(f, location + "sasdata/Q")
            if dataset is not None:
                Sample['CalibratedData']['SMR_Qvec'] = dataset
            dataset = _get_h5_value(f, location + "sasdata/Idev")
            if dataset is not None:
                Sample['CalibratedData']['SMR_Error'] = dataset
            dataset = _get_h5_value(f, location + "sasdata/dQw")
            if dataset is not None:
                Sample['CalibratedData']['SMR_dQ'] = dataset
            dataset = _get_h5_value(f, location + "sasdata/dQl")
            if dataset is not None:
                Sample['CalibratedData']['slitLength'] = dataset
        else:
            Sample["CalibratedData"] ["SMR_Qvec"] = None,
            Sample["CalibratedData"] ["SMR_Int"] = None,
            Sample["CalibratedData"] ["SMR_Error"] = None,
            Sample["CalibratedData"] ["SMR_dQ"] = None,
            Sample["CalibratedData"] ["slitLength"] = None,


        location = next((entry + '/' for entry in SASentries if '_SMR' not in entry), None)
        logging.debug(f"Found NXcanSAS entry at: {location}")
        if 'RawData' not in Sample:
            Sample['RawData'] = dict()
            Sample["RawData"]["sample"]=dict()

        if location is not None and location in f:
            dataset = _get_h5_value(f, location + "sasdata/I")
            if dataset is not None:
                Sample['CalibratedData']['Intensity'] = dataset
            dataset = _get_h5_value(f, location + "sasdata/Q")
            if dataset is not None:
                Sample['CalibratedData']['Q'] = dataset
            dataset = _get_h5_value(f, location + "sasdata/Idev")
            if dataset is not None:
                Sample['CalibratedData']['Error'] = dataset
            dataset = _get_h5_value(f, location + "sasdata/Qdev")
            if dataset is not None:
                Sample['CalibratedData']['dQ'] = dataset
            dataset = _get_h5_value(f, location + "title")
            if dataset is not None:
                Sample["RawData"]["sample"]["name"] = dataset

            location = location+'/sasdata/'
            if "I" in f[location]:
                attributes = f[location + "I"].attrs
                Sample['CalibratedData']['units'] = attributes['units']
                Sample['CalibratedData']['blankname'] = attributes["blankname"]
                Sample['CalibratedData']['thickness'] = attributes["thickness"]
                Sample["RawData"]["filename"] = attributes["label"]
                Sample['CalibratedData']['Kfactor'] = attributes["Kfactor"] if "Kfactor" in attributes else None
                Sample['CalibratedData']['OmegaFactor'] = attributes["OmegaFactor"] if "OmegaFactor" in attributes else None
        else:
            Sample["RawData"]["filename"] = filename
            Sample['CalibratedData']['Intensity'] = None
            Sample['CalibratedData']['Q'] = None
            Sample['CalibratedData']['Error'] = None
            Sample['CalibratedData']['Kfactor'] = None
            Sample['CalibratedData']['OmegaFactor'] = None
            Sample['CalibratedData']['blankname'] = None
            Sample['CalibratedData']['thickness'] = None
            Sample['CalibratedData']['units'] = None
            Sample['CalibratedData']['Error'] = None

        #and now we need to read the other groups, which are raw data...
        if isUSAXS :
            #metadata
            keys_to_keep = ['AR_center', 'ARenc_0', 'DCM_energy', 'DCM_theta', 'I0Gain','detector_distance',
                            'timeStamp','I0AmpGain',
                            'trans_pin_counts','trans_pin_gain','trans_pin_time','trans_I0_counts','trans_I0_gain',
                            'UPDsize', 'trans_I0_counts', 'trans_I0_gain', 'upd_bkg0', 'upd_bkg1','upd_bkg2','upd_bkg3',
                            'upd_bkgErr0','upd_bkgErr1','upd_bkgErr2','upd_bkgErr3','upd_bkgErr4','upd_bkg_err0',
                            'upd_bkg4','DDPCA300_gain0','DDPCA300_gain1','DDPCA300_gain2','DDPCA300_gain3','DDPCA300_gain4',
                            'SAD_mm', 'SDD_mm', 'thickness', 'title', 'useSBUSAXS',
                            'intervals', 'VToFFactor',
                            'upd_amp_change_mask_time0','upd_amp_change_mask_time1','upd_amp_change_mask_time2','upd_amp_change_mask_time3','upd_amp_change_mask_time4',
                        ]
            # Prefer the "classic" location, but fall back to the Bluesky one.
            metadata_group = None
            for md_path in (
                    "/entry/metadata",
                    "/entry/instrument/bluesky/metadata",
            ):
                if md_path in f:
                    metadata_group = f[md_path]
                    break
            if metadata_group is None:
                raise KeyError(
                    f"Could not find metadata group in {filename}. "
                    "Tried: /entry/metadata and /entry/instrument/bluesky/metadata"
                )

            metadata_dict = read_group_to_dict(metadata_group)
            metadata_dict = filter_nested_dict(metadata_dict, keys_to_keep)
            # we need this key to be there also... Copy of the other one.
            # Ensure I0AmpGain exists; default to 1e6 if missing.
            metadata_dict["I0AmpGain"] = metadata_dict.get("I0AmpGain", 1e6)
            metadata_dict["I0Gain"] = metadata_dict["I0AmpGain"]
            #Instrument
            keys_to_keep = ['monochromator', 'energy', 'wavelength']
            instrument_group = f['/entry/instrument']
            instrument_dict = read_group_to_dict(instrument_group)
            instrument_dict = filter_nested_dict(instrument_dict, keys_to_keep)
            # sample
            sample_group = f['/entry/sample']
            sample_dict = read_group_to_dict(sample_group)

            Sample["RawData"]["metadata"] = metadata_dict
            Sample["RawData"]["instrument"] = instrument_dict
            Sample["RawData"]["sample"].update(sample_dict)
        else:       #this is SWAXS
            #metadata
            instrument_group = f['/entry/instrument']
            instrument_dict = read_group_to_dict(instrument_group)
            #occasionally this fails since 'data' does not exist.
            # now, why this shoudl tno exists is mystery for me...
            try:
                del instrument_dict['detector']['data']
            except KeyError:
                pass
            #metadata
            keys_to_keep = ['I000_cts', 'I00_cts', 'I00_gain', 'I0_cts', 'I0_cts_gated',
                            'TR_cts_gated','TR_cts','TR_gain','I0_Sample',
                            'I0_gain', 'I_scaling', 'Pin_TrI0', 'Pin_TrI0gain', 'Pin_TrPD','Pin_TrPDgain',
                            'PresetTime', 'monoE', 'pin_ccd_center_x_pixel','pin_ccd_center_y_pixel',
                            'pin_ccd_tilt_x', 'pin_ccd_tilt_y', 'wavelength', 'waxs_ccd_center_x', 'waxs_ccd_center_y',
                            'waxs_ccd_tilt_x', 'waxs_ccd_tilt_y', 'waxs_ccd_center_x_pixel', 'waxs_ccd_center_y_pixel',
                            'scaler_freq', 'StartTime',
                        ]
            metadata_group = f['/entry/Metadata']
            metadata_dict = read_group_to_dict(metadata_group)
            metadata_dict = filter_nested_dict(metadata_dict, keys_to_keep)
            sample_group = f['entry/sample']
            sample_dict = read_group_to_dict(sample_group)
            control_group = f['/entry/control']
            control_dict = read_group_to_dict(control_group)
            Sample["RawData"]["instrument"] = instrument_dict
            Sample["RawData"]["metadata"] = metadata_dict
            Sample["RawData"]["sample"].update(sample_dict)
            Sample["RawData"]["control"] = control_dict

        return Sample

def _get_h5_value(h5file, path):
    """Return dataset value at path or None if missing."""
    if path in h5file:
        return h5file[path][()]
    return None

def save_dict_to_hdf5(dic, location, h5file):
    """
    Save a dictionary to an HDF5 file.

    Parameters:
    dic (dict): The dictionary to save.
    filename (str): The name of the HDF5 file.
    """
    def recursively_save_dict_contents_to_group(h5file, path, dic):
        for key, item in dic.items():
            if isinstance(item, dict):
                # Create a new group for nested dictionaries
                logging.debug(f"Creating group: {path} + {key}")
                h5file.create_group(path + key)
                recursively_save_dict_contents_to_group(h5file, path + key + '/', item)
            else:
                # Save numpy arrays and other data types
                h5file[path + key] = item

    recursively_save_dict_contents_to_group(h5file, location, dic)

# # Example usage
# data_dict = {
#     'array': np.array([1, 2, 3]),
#     'value': 42,
#     'nested': {
#         'string': 'hello',
#         'array2': np.array([4, 5, 6])
#     }
# }

#save_dict_to_hdf5(data_dict, 'data.h5')

def load_dict_from_hdf5(hdf_file, location):
    """
    Load a dictionary from an HDF5 file.

    Parameters:
    filename (str): The name of the HDF5 file.

    Returns:
    dict: The loaded dictionary.

    location (str): The location in the HDF5 file to load from.
    'root:DisplayData/'
    """
    def recursively_load_dict_contents_from_group(h5file, path):
        ans = {}
        for key, item in h5file[path].items():
            if isinstance(item, h5py._hl.group.Group):
                ans[key] = recursively_load_dict_contents_from_group(h5file, path + key + '/')
            else:
                tempItem = item[()]
                if isinstance(tempItem, bytes):             # Convert bytes to string
                    tempItem = tempItem.decode('utf-8')
                ans[key] = tempItem
        return ans

    return recursively_load_dict_contents_from_group(hdf_file,location)

# Function to recursively read a group and store its datasets in a dictionary
def read_group_to_dict(group):
    data_dict = {}
    for key, item in group.items():
        if isinstance(item, h5py.Dataset):
            # Read the dataset
            data = item[()]
             # Check if the dataset is bytes
            if isinstance(data, bytes):
                # Decode bytes to string
                data = data.decode('utf-8')
            # Check if the dataset is an array with a single element
            elif hasattr(data, 'size') and data.size == 1:
                # Convert to a scalar (number or string)
                data = data.item()
                if isinstance(data, bytes):
                    # Decode bytes to string, the above does not seem to catch this?
                    data = data.decode('utf-8')
            data_dict[key] = data
        elif isinstance(item, h5py.Group):
            # If the item is a group, recursively read its contents
            data_dict[key] = read_group_to_dict(item)
    return data_dict


# this should not fail if keys on the list are not present
def filter_nested_dict(d, keys_to_keep):
    if isinstance(d, dict):
        return {k: filter_nested_dict(v, keys_to_keep) for k, v in d.items() if k in keys_to_keep and k in d}
    elif isinstance(d, list):
        return [filter_nested_dict(item, keys_to_keep) for item in d]
    else:
        return d


# def find_NXcanSAS_entries(group, path=''):
#     nxcanSAS_entries = []

#     for name, item in group.items():
#         current_path = f"{path}/{name}" if path else name

#         # Check if the item is a group
#         if isinstance(item, h5py.Group):
#             # Check if the group has the attribute "NXcanSAS"
#             if 'canSAS_class' in item.attrs:
#                 if(item.attrs['canSAS_class'] == 'SASentry'):
#                     if "definition" in item:
#                         definition_data = item["definition"][()]
#                         # Check if "NXcanSAS" is in the definition data
#                         if isinstance(definition_data, bytes):
#                             definition_data = definition_data.decode('utf-8')

#                         print(f"Definition data: {definition_data}")
#                         if definition_data == 'NXcanSAS':
#                             print(f"Found NXcanSAS entry at: {current_path}")
#                             nxcanSAS_entries.append(current_path)

#             # Recursively search within the group
#             nxcanSAS_entries.extend(find_NXcanSAS_entries(item, current_path))

#     return nxcanSAS_entries

# this code can find any group which contains listed attributes:values and items:values (strings and variables)
# this is general purpose code for HDF5 - Nexus evaluation
def find_matching_groups(hdf5_file, required_attributes, required_items):
    def check_group(name, obj):
        if isinstance(obj, h5py.Group):
            # Check attributes
            attributes_match = all(
                attr in obj.attrs and obj.attrs[attr] == value
                for attr, value in required_attributes.items()
            )

            # Check items
            items_match = True
            for item, expected_value in required_items.items():
                if item in obj:
                    actual_value = obj[item][()]
                    # Unwrap shape-(1,) arrays (Igor/Irena writes definition as 1-element array)
                    if hasattr(actual_value, 'ndim') and actual_value.ndim >= 1 and actual_value.size == 1:
                        actual_value = actual_value.flat[0]
                    if isinstance(actual_value, bytes):
                        actual_value = actual_value.decode('utf-8')
                    if actual_value != expected_value:
                        items_match = False
                        break
                else:
                    items_match = False
                    break

            if attributes_match and items_match:
                matching_group_paths.append(name)

    matching_group_paths = []

    hdf5_file.visititems(check_group)

    return matching_group_paths
