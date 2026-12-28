"""Read the CATHY output files (``output`` folder of a project, and ``fort.777``)."""

import numpy as np
import pandas as pd
from pathlib import Path
import xarray as xr
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import pandas as pd
import re
import io

from pyCATHY import cathy_utils
import logging

logger = logging.getLogger(__name__)

_FORTRAN_EXP_RE = re.compile(r'(?<=[0-9])([+-]\d{2,3})(?=[\s\n]|$)')


def _fix_fortran_exponents(text: str) -> str:
    """
    Some Fortran writers drop the 'E' in scientific notation when the
    exponent is 3 digits wide and the fixed-width number field can't
    fit "E+ddd"/"E-ddd" (a well-known Fortran output quirk) — e.g.
    writing "2.121996-314" instead of "2.121996E-314". These almost
    always come from underflowed/garbage double-precision values (near
    or below float64's denormal range, ~1e-308) rather than meaningful
    data, but numpy can't parse them as-is and raises "could not
    convert string '...' to float64". This reinserts the missing 'E' so
    the value parses to (approximately) what it actually represents —
    a number indistinguishable from zero at double precision.
    """
    return _FORTRAN_EXP_RE.sub(r'E\1', text)


# One Fortran-written real: mantissa + optional exponent, where the exponent is
# either "E+dd"/"D-dd"/... or the E-less 3-digit form ("-314").
_FORTRAN_NUM_RE = re.compile(
    r'[+-]?(?:\d+\.\d*|\.\d+|\d+)(?:[EeDd][+-]?\d+|[+-]\d{3})?'
)
_FORTRAN_NOE_RE = re.compile(r'([+-]?(?:\d+\.\d*|\.\d+|\d+))([+-]\d{3})')


def _fortran_float(tok: str) -> float:
    """float() that also accepts the D exponent and the E-less 3-digit exponent."""
    try:
        return float(tok)
    except ValueError:
        pass
    t = tok.replace("D", "E").replace("d", "e")
    m = _FORTRAN_NOE_RE.fullmatch(t)
    if m:
        t = m.group(1) + "E" + m.group(2)
    return float(t)


def _parse_fixed_width_row(line, ncols):
    """
    Parse one data line into ``ncols`` floats.

    Returns ``(values, repaired)``; ``values`` is None if the line cannot be
    parsed. ``repaired`` is True when plain whitespace splitting did not give
    ``ncols`` floats but a numeric re-tokenisation did. This happens with
    fixed-width Fortran fields that are exactly as wide as the number: e.g.
    CATHY writes mbeconv with ``1PE10.3`` for VIN / CUM. VIN, so a negative
    value fills the whole field and fuses with the previous column
    ("1.234E+00-5.678E-01"), and 3-digit exponents lose their 'E'
    ("2.12-314"). A truncated line still fails (too few numbers).
    """
    parts = line.split()
    if len(parts) == ncols:
        try:
            return [_fortran_float(x) for x in parts], False
        except ValueError:
            pass
    toks = _FORTRAN_NUM_RE.findall(line)
    # accept only if the numbers account for every character of the line
    if len(toks) == ncols and "".join(toks) == "".join(parts):
        try:
            return [_fortran_float(x) for x in toks], True
        except ValueError:
            pass
    return None, False


def _read_fixed_width_block(filename, skiprows, ncols, max_rows=None):
    """
    Read a whitespace-delimited numeric block, tolerant of a run that
    crashed mid-write.

    Several CATHY output readers (hgraph, hgsfdet, mbeconv) used to call
    ``np.loadtxt(..., skiprows=N, usecols=range(ncols))`` directly. That
    is fine for a healthy file, but a run that dies mid-timestep can
    leave a truncated final line (fewer than ``ncols`` fields), which
    makes ``np.loadtxt`` fail outright — turning one bad run into a
    crash for every reader/caller downstream instead of just missing
    the last (partial) row.

    This reads the block line by line, keeps any row with exactly
    ``ncols`` numeric fields, and skips/warns on anything else (a
    truncated last line, a stray blank line, etc.) rather than raising.

    Parameters
    ----------
    filename : str
        Path to the output file.
    skiprows : int
        Number of header lines to skip before the data block starts.
    ncols : int
        Expected number of whitespace-separated fields per data row.
    max_rows : int, optional
        Only read up to this many data lines after skiprows (mirrors
        ``np.loadtxt``'s ``max_rows``). If None, reads to EOF.

    Returns
    -------
    np.ndarray
        Shape (n_valid_rows, ncols). Shape (0, ncols) if no valid rows
        were found (an empty-but-well-formed array, never raises).
    """
    with open(filename, "r") as f:
        lines = f.readlines()

    data_lines = lines[skiprows:]
    if max_rows is not None:
        data_lines = data_lines[:max_rows]

    rows, bad_lines, n_repaired = [], [], 0
    for i, line in enumerate(data_lines):
        if not line.strip() or line.lstrip().startswith("#"):
            # blank trailing lines and '#' comment lines are not data (mbeconv has 3 '#' header lines, callers skip 2)
            continue
        values, repaired = _parse_fixed_width_row(line, ncols)
        if values is None:
            bad_lines.append(skiprows + i + 1)  # 1-based line number in the file
            continue
        n_repaired += repaired
        rows.append(values)

    if n_repaired:
        logger.info(f"{filename}: {n_repaired} row(s) had fused/E-less fixed-width "
                    f"fields and were re-parsed.")

    if bad_lines:
        shown = ", ".join(map(str, bad_lines[:5])) + (" ..." if len(bad_lines) > 5 else "")
        where = ("the last line of the file (truncated: run likely crashed mid-write)"
                 if bad_lines == [skiprows + len(data_lines)]
                 else f"line(s) {shown}")
        logger.warning(f"{filename}: {len(bad_lines)} malformed row(s) skipped "
                       f"-- {where}.")

    if not rows:
        logger.warning(f"{filename}: no valid data rows found "
                       f"(run likely produced no usable output for this file).")
        return np.empty((0, ncols))

    return np.array(rows)


def read_grid3d(grid3dfile, **kwargs):
    """Read the ``grid3d`` file (3D mesh).

    Parameters
    ----------
    grid3dfile : str
        Path of the file.

    Returns
    -------
    dict
        ``nnod``: number of surface nodes; ``nnod3``: number of nodes; ``nel``: number of
        tetrahedra; ``mesh3d_nodes``: coordinates of the nodes; ``mesh_tetra``: nodes of each
        tetrahedron.
    """
    with open(grid3dfile, "r") as f:
        raw = f.read()
    fixed = _fix_fortran_exponents(raw)
    buf = io.StringIO(fixed)

    header = np.loadtxt(buf, max_rows=1)
    nnod, nnod3, nel = header

    buf.seek(0)
    mesh_tetra = np.loadtxt(buf, skiprows=1, max_rows=int(nel))

    buf.seek(0)
    mesh3d_nodes = np.loadtxt(
        buf,
        skiprows=1 + int(nel),
        max_rows=1 + int(nel) + int(nnod3) - 1,
    )
    grid = {
        "nnod": nnod,  # number of surface nodes
        "nnod3": nnod3,  # number of volume nodes
        "nel": nel,
        "mesh3d_nodes": mesh3d_nodes,
        "mesh_tetra": mesh_tetra,
    }
    return grid


def _to_timedelta_safe(series, unit="s"):
    """
    pd.to_timedelta(series, unit=unit), but safe to call on a series that
    is already timedelta64-dtyped (e.g. a cached/re-processed dataframe,
    or an output block whose column already went through this
    conversion once). Passing an explicit `unit` to pd.to_timedelta when
    the input is already Timedelta makes pandas attempt Timedelta+float
    arithmetic internally and raise "unsupported operand type(s) for +:
    'Timedelta' and 'float'". If it's already timedelta64, return as-is;
    otherwise convert numerically as before.
    """
    if pd.api.types.is_timedelta64_dtype(series):
        return series
    return pd.to_timedelta(series.astype(float), unit=unit)


def load_spatial_file_fast(filename: str | Path, prop) -> pd.DataFrame:
    """
    Parameters
    ----------
    prop : str or list[str]
        Requested name(s) for the value column(s) that follow SURFACE
        NODE, X, Y on each data row. This does NOT dictate the block
        width -- the actual number of value columns is auto-detected
        per-file from (total tokens in a time-step block / nsurfnodes),
        since detout.f's row width now differs by CATHY build:
          - unpatched / v1.0.0 detout.f: 4 numbers/row
            (SURFACE NODE, X, Y, ACT. ETRA)
          - SCF-CAP patched detout.f: 6 numbers/row
            (SURFACE NODE, X, Y, ACT. TRAN, ACT. EVAP, ACT. ETRA)
        If the file has fewer value columns than len(prop), the tail of
        `prop` is used (ACT. ETRA is always last in both formats), so a
        caller can request the full patched name list and still get a
        sane single-column result against an unpatched/classic file.
        If the file has MORE value columns than len(prop), that's a
        genuine caller/format mismatch and raises.
    """
    props_requested = [prop] if isinstance(prop, str) else list(prop)

    def is_number(s):
        try: float(s); return True
        except Exception: return False

    lines = Path(filename).read_text().splitlines()

    # time_nstep, surf_nodes = [], []
    # for i, line in enumerate(lines):
    #     if "NSTEP" in line:
    #         time_nstep.append(next(float(x) for x in line.split() if is_number(x)))
    #     elif "SURFACE NODE" in line:
    #         surf_nodes.append(i)

    # spatial_out_file = open(filename, "r")
    # lines = spatial_out_file.readlines()

    nstep = []
    surf_nodes = []
    idx_nstep = []
    time_nstep = []

    # loop over lines of file and identified NSTEP and SURFACE NODE line nb
    # ------------------------------------------------------------------------
    for i, ll in enumerate(lines):
        if "NSTEP" in ll:
            nstep.append(i)
            splt = ll.split(" ")
            wes = [string for string in splt if string != ""]
            idx_nstep.append(wes[0])
            time_nstep.append(float(wes[1]))

        if "SURFACE NODE" in ll:
            # surf_nodes.append([i, wes[1]])
            surf_nodes.append(i)
    nsurfnodes = surf_nodes[1] - surf_nodes[0] - 2

    # Instead of np.loadtxt per block: parse directly from lines
    blocks = []
    props = None
    for t, start in zip(time_nstep, surf_nodes):
        block_str = "\n".join(lines[start+1:start+1+nsurfnodes])
        raw = np.fromstring(block_str, sep=" ")

        if props is None:
            # Detect row width once, from the actual file, rather than
            # trusting the caller's `prop` list to match this build of
            # detout.f.
            if nsurfnodes == 0 or raw.size % nsurfnodes != 0:
                raise ValueError(
                    f"{filename}: {raw.size} values in a time-step block "
                    f"don't divide evenly into {nsurfnodes} surface "
                    "nodes -- check nsurfnodes detection or file "
                    "corruption."
                )
            ncols = raw.size // nsurfnodes
            nvalcols = ncols - 3
            if nvalcols == len(props_requested):
                props = props_requested
            elif nvalcols < len(props_requested):
                # e.g. reading a classic/unpatched fort.777 (1 value
                # column) while the caller asked for the SCF-CAP
                # patched 3-column name list -- keep the tail, since
                # ACT. ETRA is always last in both formats.
                props = props_requested[-nvalcols:]
            else:
                raise ValueError(
                    f"{filename}: found {nvalcols} value column(s) per "
                    f"row but only {len(props_requested)} name(s) were "
                    f"given ({props_requested}); update the `prop` "
                    "argument passed to load_spatial_file_fast."
                )

        data = raw.reshape(-1, 3 + len(props))
        tt = np.full((data.shape[0], 1), t)
        blocks.append(np.hstack([tt, data]))

    arr = np.vstack(blocks)
    cols = ["time_sec","SURFACE NODE","X","Y"] + props
    df = pd.DataFrame(arr, columns=cols)
    df["time"] = _to_timedelta_safe(df["time_sec"])
    return df.drop_duplicates(subset=["time","X","Y"])



def read_spatial_format(filename,prop=None):
    
    spatial_out_file = open(filename, "r")
    lines = spatial_out_file.readlines()

    nstep = []
    surf_node = []
    idx_nstep = []
    time_nstep = []

    # loop over lines of file and identified NSTEP and SURFACE NODE line nb
    # ------------------------------------------------------------------------
    for i, ll in enumerate(lines):
        if "NSTEP" in ll:
            nstep.append(i)
            splt = ll.split(" ")
            wes = [string for string in splt if string != ""]
            idx_nstep.append(wes[0])
            time_nstep.append(float(wes[1]))

        if "SURFACE NODE" in ll:
            surf_node.append([i, wes[1]])

    nsurfnodes = abs(surf_node[0][0] - surf_node[1][0]) - 2

    # build a numpy array
    # ------------------------------------------------------------------------
    df_spatial = []
    for i, sn_line in enumerate(surf_node):
        tt = np.ones([nsurfnodes]) * time_nstep[i]
        df_spatial.append(
                            np.vstack(
                                        [
                                            tt.T,
                                            np.loadtxt(filename, skiprows=sn_line[0] + 1, 
                                                       max_rows=nsurfnodes).T,
                                        ]
                                    ).T
        )

    df_spatial_stack = np.vstack(np.reshape(df_spatial, 
                                            [np.shape(df_spatial)[0] * np.shape(df_spatial)[1], 5]
                                            )
                                 )
    # fort777_file collumns information
    # -------------------------------------------------------------------------
    colsnames = ["time_sec","SURFACE NODE","X","Y",prop]
    # transform a numpy array into panda df
    # ------------------------------------------------------------------------
    df_spatial = pd.DataFrame(df_spatial_stack, 
                              columns=colsnames
                              )
    df_spatial["time"] = _to_timedelta_safe(df_spatial["time_sec"])
    df_spatial_multiindex = df_spatial.set_index(['time', 'X', 'Y'])
    df_spatial_unique = df_spatial_multiindex[~df_spatial_multiindex.index.duplicated(keep='first')]
    df_spatial_unique = df_spatial_unique.reset_index()
    
        
    return df_spatial_unique
    
def read_recharge(filename, **kwargs):   
    """Read the ``recharge`` file, at the surface nodes and for each time.

    Parameters
    ----------
    filename : str
        Path of the file.

    Returns
    -------
    pd.DataFrame
    """
    df_recharge = read_spatial_format(filename,prop='recharge')
    return df_recharge

def read_fort777(filename, **kwargs):
    """
    0  0.00000000E+00     NSTEP   TIME
    SURFACE NODE              X              Y      ACT. TRAN      ACT. EVAP      ACT. ETRA

    SCF-CAP fix (detout.f): fort.777 now writes three flux columns per
    surface node -- ACT. TRAN (transpiration), ACT. EVAP (evaporation),
    and ACT. ETRA (their sum, the combined actual ET) -- instead of the
    old single ACT. ETRA column. Update this call (and the FORMAT/columns
    above) together if detout.f's WRITE(777,...) list ever changes again.

    Parameters
    ----------
    filename : str
        Path to the fort.777 file.
    Returns
    -------
    xyz_df : pd.DataFrame()
        Dataframe containing time_sec, SURFACE NODE, X, Y, ACT. TRAN,
        ACT. EVAP, ACT. ETRA.

    """

    df_fort777 = load_spatial_file_fast(
        filename, prop=['ACT. TRAN', 'ACT. EVAP', 'ACT. ETRA']
    )

    return df_fort777
    
    
def read_xyz(filename, **kwargs):
    """Read the ``xyz`` file (coordinates of the mesh nodes).

    Parameters
    ----------
    filename : str
        Path of the file.

    Returns
    -------
    pd.DataFrame
        Columns ``id``, ``x``, ``y`` and ``z`` (elevation).
    """

    xyz = np.loadtxt(filename,skiprows=1)
    xyz_df = pd.DataFrame(xyz, columns=['id','x','y','z'])

    return xyz_df


def read_wtdepth(filename, **kwargs):
    """Read the ``wtdepth`` file (level of the water table in time).

    Despite the name of the file, CATHY writes the **elevation** of the water table there. The depth
    is the elevation of the surface minus this value.

    Parameters
    ----------
    filename : str
        Path of the file.

    Returns
    -------
    pd.DataFrame
        Columns ``time (s)`` and ``water table elevation (m)``. When several surface nodes are
        requested (``NODVP`` in the ``parm`` file), there is one column per node, in the order of
        ``NODVP``: ``water table elevation (m) 1``, ``water table elevation (m) 2``...
    """

    # wtdepth_df = pd.read_csv(filename, skiprows=1, header=None, sep='\t')
    wtdepth = np.loadtxt(filename, ndmin=2)
    name = "water table elevation (m)"
    nodes = wtdepth.shape[1] - 1
    names = [name] if nodes == 1 else [f"{name} {i + 1}" for i in range(nodes)]
    wtdepth_df = pd.DataFrame(wtdepth, columns=["time (s)", *names])

    return wtdepth_df


def read_cumflowvol(filename, **kwargs):
    """
    Output of cumulative flow volumes VSFTOT, VNDTOT, VNNTOT, VNUDTOT, and VTOT

    Parameters
    ----------
    filename : TYPE
        DESCRIPTION.
    **kwargs : TYPE
        DESCRIPTION.

    Returns
    -------
    CUMFLOWVOL : TYPE
        DESCRIPTION.

    """

    cumflowvol_file = open(filename, "r")
    Lines = cumflowvol_file.readlines()
    count = len(Lines)
    cumflowvol_file.close()

    nstep = count - 3  # Number of timesteps

    cumflowvol_file = open(filename, "r")
    CUMFLOWVOL = np.loadtxt(cumflowvol_file, skiprows=8, max_rows=8 + nstep)
    cumflowvol_file.close()

    return CUMFLOWVOL


def read_vp(filename):
    """Read the ``vp`` file (vertical profiles at the nodes ``NODVP``).

    Parameters
    ----------
    filename : str
        Path of the file.

    Returns
    -------
    pd.DataFrame
    """

    vp_file = open(filename, "r")
    lines = vp_file.readlines()

    nstep = []
    surf_node = []
    idx_s_node = []
    idx_nstep = []
    time_nstep = []

    # loop over lines of file and identified NSTEP and SURFACE NODE line nb
    # ------------------------------------------------------------------------
    for i, ll in enumerate(lines):
        if "NSTEP" in ll:
            nstep.append(i)
            splt = ll.split(" ")
            wes = [string for string in splt if string != ""]
            idx_nstep.append(wes[0])
            time_nstep.append(wes[1])

        if "SURFACE NODE =" in ll:
            surf_node.append([i, wes[1]])

            # here we exctract only numeric value types
            idx_s_node.append([int(s) for s in ll.split() if s.isdigit()])

    # check if surf node is not empty
    # ------------------------------------------------------------------------
    # TO IMPLEMENT
    # try:
    #      surf_node
    # except ValueError:
    #      print("Oops!  That was no valid number.  Try again...")

    nstrat = abs(surf_node[0][0] - surf_node[1][0]) - 3

    # build a numpy array
    # ------------------------------------------------------------------------
    dvp = []
    for i, sn_line in enumerate(surf_node):
        tt = np.ones([nstrat]) * float(sn_line[1])
        nn = np.ones([nstrat]) * idx_s_node[i]
        str_nb = np.arange(1, nstrat + 1)
        dvp.append(
            np.vstack(
                [
                    tt.T,
                    nn.T,
                    str_nb,
                    np.loadtxt(filename, skiprows=sn_line[0] + 2, max_rows=nstrat).T,
                ]
            ).T
        )

    dvp_stack = np.vstack(np.reshape(dvp, [np.shape(dvp)[0] * np.shape(dvp)[1], 9]))

    # Vp collumns information
    # -------------------------------------------------------------------------
    cols_vp = ["time", "node", "str_nb", "z", "PH", "SW", "CKRW", "zeros", "QTRANIE"]
    # PH: pressure head
    # SW: Soil Water
    # CKRW: Relative hydraulic conductivity output at all nodes
    # QTRANIE Root‐zone water uptake at current time level always positive, changes sign in BCPIC
    # dict_vp = {'PH': 'pressure head'}

    # transform a numpy array into panda df
    # ------------------------------------------------------------------------
    df_vp = pd.DataFrame(dvp_stack, columns=cols_vp)
    df_vp["time"] = _to_timedelta_safe(df_vp["time"])

    return df_vp


def read_hgraph(filename):
    """Read the ``hgraph`` file (discharge at the outlet).

    Parameters
    ----------
    filename : str
        Path of the file.

    Returns
    -------
    pd.DataFrame
        Column ``time`` (s) and ``streamflow`` (m3/s). It is empty if the run stopped before
        its first time step.
    """

    # hgraph collumns information
    # -------------------------------------------------------------------------
    cols_hgraph = ["time", "streamflow", "Unnamed0", "Unnamed1", "Unnamed2"]

    hgraph = _read_fixed_width_block(filename, skiprows=2, ncols=len(cols_hgraph))

    # transform a numpy array into panda df
    # ------------------------------------------------------------------------
    df_hgraph = pd.DataFrame(hgraph, columns=cols_hgraph)

    return df_hgraph


def read_dtcoupling(filename):
    """
    CPU, time stepping, iteration and other diagnostics of the surface and subsurface modules at each time step

    Returns
    -------
    None.

    """

    dtcoupling_file = open(filename, "r")
    lines = dtcoupling_file.readlines()
    dtcoupling_file.close()

    nstep = len(lines) - 31

    dtcoupling_file = open(filename, "r")
    dtcoupling = np.loadtxt(dtcoupling_file, skiprows=2, max_rows=2 + nstep)
    dtcoupling_file.close()

    df_dtcoupling = pd.DataFrame(dtcoupling)

    df_dtcoupling.columns = [
        "Step",
        "Deltat",
        "Time",
        "Back",
        " NL-l",
        "NL-a",
        "Sdt-l",
        "Sdt-a",
        "Atmpot-vf",
        "Atmpot-v",
        "Atmpot-r",
        "Atmpot-d",
        "Atmact-vf",
        "Atmact-v",
        "Atmact-r",
        "Atmact-d",
        "Horton",
        "Dunne",
        "Ponded",
        "Satur",
        "CPU-sub",
        "CPU-surf",
    ]

    return df_dtcoupling


def read_sw(filename, **kwargs):
    """Read the ``sw`` file (saturation at the mesh nodes).

    Parameters
    ----------
    filename : str
        Path of the file.

    Returns
    -------
    pd.DataFrame
        One row per output time (s), one column per node.
    times
        The output times (s).

    Examples
    --------
    >>> df_sw, times = read_sw("my_project/weill/output/sw")
    """
    # Step 1: Read the entire file
    with open(filename, "r") as sw_file:
        lines = sw_file.readlines()

    # Step 2: Find the indices and extract step and time information
    step_i, time_i, idx = [], [], []
    for i, line in enumerate(lines):
        if "TIME" in line:
            parts = line.split()
            step_i.append(parts[0])
            time_i.append(float(parts[1]))  # Directly store as float
            idx.append(i)

    # Step 3: Collect all numerical data between identified indices
    num_data = []
    
    if (idx[-1]-idx[-2])==len(lines):
        idx.append(len(lines))  # Add final boundary for last segment
    # else:
    #     print('Incomplete dataset! check simulation results')
        
    num_data = []
    
    for j in range(len(idx) - 1):
        # extract lines for the block
        block_lines = lines[idx[j]+1 : idx[j+1]]
        
        # split all lines and flatten
        block_values = np.fromiter(
            (float(value) for line in block_lines for value in line.split()),
            dtype=float
        )
        num_data.append(block_values)
    
    # concatenate all blocks into a single array
    num_data = np.concatenate(num_data)

    # Step 4: Convert list to numpy array and reshape
    num_array = np.array(num_data, dtype=float)
    num_rows = len(idx) - 1
    num_cols = num_array.size // num_rows
    d_sw_t = num_array.reshape(num_rows, num_cols)

    # Step 5: Create DataFrame
    df_sw_t = pd.DataFrame(d_sw_t, index=time_i[:len(idx)-1])
    df_sw_t.index.name = 'Time'

    # Step 6: Remove duplicate indices, if any
    df_sw_t = df_sw_t[~df_sw_t.index.duplicated(keep='first')]
    
    return df_sw_t, df_sw_t.index


def read_psi(filename):
    """Read the ``psi`` file (pressure head at the mesh nodes).

    Parameters
    ----------
    filename : str
        Path of the file.

    Returns
    -------
    pd.DataFrame
        Pressure head (m), one row per output time (s) and one column per node.

    Examples
    --------
    >>> df_psi = read_psi("my_project/weill/output/psi")
    """
    
    # Step 1: Read the entire file
    with open(filename, "r") as psi_file:
        lines = psi_file.readlines()
    
    # Step 2: Find the indices and extract step and time information
    step_i, time_i, idx = [], [], []
    for i, line in enumerate(lines):
        if "TIME" in line:
            parts = line.split()
            step_i.append(parts[0])
            time_i.append(float(parts[1]))  # Directly store as float
            idx.append(i)
    
    len(step_i)
    # Step 3: Collect all numerical data between identified indices
    num_data = []
    
    if (idx[-1]-idx[-2])==len(lines):
        idx.append(len(lines))  # Add final boundary for last segment
    # else:
    #     print('Incomplete dataset! check simulation results')
    
    # for j in range(len(idx) - 1):
    #     block_data = [line.split() for line in lines[idx[j] + 1:idx[j + 1]]]
    #     num_data.extend(float(value) for line in block_data for value in line)

    num_data = []
    
    for j in range(len(idx) - 1):
        # extract lines for the block
        block_lines = lines[idx[j]+1 : idx[j+1]]
        
        # split all lines and flatten
        block_values = np.fromiter(
            (float(value) for line in block_lines for value in line.split()),
            dtype=float
        )
        num_data.append(block_values)
    
    # concatenate all blocks into a single array
    num_data = np.concatenate(num_data)

    # Step 4: Convert list to numpy array and reshape
    num_array = np.array(num_data, dtype=float)
    num_rows = len(idx) - 1
    num_cols = num_array.size // num_rows
    d_psi_t = num_array.reshape(num_rows, num_cols)
    
    # Step 5: Create DataFrame
    df_psi_t = pd.DataFrame(d_psi_t, index=time_i[:len(idx)-1])
    df_psi_t.index.name = 'Time'
    
    # Step 6: Remove duplicate indices, if any
    df_psi_t = df_psi_t[~df_psi_t.index.duplicated(keep='first')]
    

    return df_psi_t


def read_hgsfdet(filename):
    """Read the ``hgsfdet`` file (flow at the seepage face).

    Parameters
    ----------
    filename : str
        Path of the file. A file cut by a crash is read up to its last complete row.

    Returns
    -------
    pd.DataFrame
        Columns ``NSTEP``, ``DELTAT``, ``time``, ``NET SEEPFACE VOL`` and ``NET SEEPFACE FLX``.
    """

    # hgraph collumns information
    # -------------------------------------------------------------------------
    cols_hgsfdet = ["NSTEP", "DELTAT", "time", "NET SEEPFACE VOL", "NET SEEPFACE FLX"]

    hgsfdet = _read_fixed_width_block(filename, skiprows=5, ncols=len(cols_hgsfdet))

    # transform a numpy array into panda df
    # ------------------------------------------------------------------------
    df_hgsfdet = pd.DataFrame(hgsfdet, columns=cols_hgsfdet)

    return df_hgsfdet


def read_hgatmsf(filename):
    """
    Read the ``hgatmsf`` output file (surface fluxes, one row per time step).

    Parameters
    ----------
    filename : str
        Path to the hgatmsf file.

    Returns
    -------
    pd.DataFrame
        One column per flux. The meaning of ``RET. FLUX`` depends on the version of the
        CATHY Fortran sources, although the header of the file is the same:

        - up to February 2022: the return flow (from the subsurface to the surface),
          positive;
        - from September 2025: the infiltration at the saturated or ponded surface nodes
          minus the return flow. Return flow is therefore negative.

        ``OVL. FLUX`` is the difference between ``POT. FLUX`` and ``ACT. FLUX``.
    """

    hgatmsf_file = open(filename, "r")
    hgatmsf = np.loadtxt(hgatmsf_file)
    hgatmsf_file.close()

    df_hgatmsf = pd.DataFrame(hgatmsf)

    df_hgatmsf.columns = [
     '#NSTP',      
     'DELTAT',     
     'TIME',   
     'POT. FLUX',
     'ACT. FLUX',
     'OVL. FLUX', # The superficial flow, that is the difference between POT.FLUX and ACT.FLUX;
     'RET. FLUX', # return flux; its sign depends on the CATHY version (see the docstring)
     'SEEP FLUX',   
     'REC. FLUX',   
     'REC.VOL.',
    ]
    return df_hgatmsf

def read_mbeconv(filename):
    """
    Mass balance and convergence behaviour at each time step
    (REL. MBE (%) should be as small as possible)

    Returns
    -------
    None.

    """
    # hgraph collumns information
    # -------------------------------------------------------------------------
    cols_mbeconv = [
        "NSTEP",
        "DELTAT",
        "TIME",
        "NLIN",
        "AVG.LIN",
        "STORE1",
        "STORE2",
        "DSTORE",
        "CUM.DSTORE",
        "VIN",
        "CUM. VIN",
        "VOUT",
        "CUM.VOUT",
        "VIN+VOUT",
        "CUM. VIN",
        "M.BAL.ERR",
        "REL. MBE",
        "CUM. MBE",
        "CUM.",
    ]

    mbeconv = _read_fixed_width_block(filename, skiprows=2, ncols=len(cols_mbeconv))
    if mbeconv.shape[0] == 0:
        # kept from the previous behaviour: a run that stopped before writing
        # its first time step is an error for this reader (not an empty frame)
        raise ValueError(
            f"{filename} has no time step: the run stopped before writing its first one"
        )

    # transform a numpy array into panda df
    # ------------------------------------------------------------------------
    df_mbeconv = pd.DataFrame(mbeconv, columns=cols_mbeconv)

    # plt.plot(df_mbeconv['TIME'],df_mbeconv['CUM. MBE'])
    # plt.xlabel('Time (hours)')
    # plt.ylabel('Relative mass balance error (%)')

    return df_mbeconv


def read_netris(filename, **kwargs):
    """Read the ``net.ris`` file (drainage network).

    Parameters
    ----------
    filename : str
        Path of the file.

    Returns
    -------
    np.ndarray
        One row per cell of the network.
    """

    net_ris_file = open(filename, "r")
    lines = net_ris_file.readlines()
    net_ris_file.close()
    
    netris = []
    for i, ll in enumerate(lines[6:]):
        
        if "INDCELL_WITH_LAKES" in ll:
            break
        lmat = []
        splt = ll.split()
        lmat.append([float(k) for k in splt])
        netris.append(lmat)
    
    netris = np.vstack(netris)
    return netris


def read_cq(filename, **kwargs):
    """
    Reads cell discharge data from a file.

    Parameters
    ----------
    filename : str
        The name of the file to read the data from.

    Returns
    -------
    np.ndarray
        A 2D NumPy array containing the cell discharge data.
    """

    # Open the file
    with open(filename, "r") as cq_file:
        lines = cq_file.readlines()
    
    # Initialize lists to store indices, step numbers, and times
    idx = []
    step_i = []
    time_i = []

    # Loop over lines of the file to identify steps
    for i, line in enumerate(lines):
        if "TIME" in line:
            idx.append(i)
            splt = line.split()
            step_i.append(splt[0])
            time_i.append(float(splt[1]))

    # Initialize a NumPy array to store data
    cq_sub = np.ones([len(idx), 5]) * -99

    # Create a list to store data lines
    lmat = []

    # Loop over lines of the file to extract data
    for line in lines:
        splt = line.split()
        try:
            # Convert data to float and round to 4 decimal places
            # lmat.append([np.round(float(k), 4) for k in splt])
            lmat.append([float(k) for k in splt])
        except ValueError:
            # Skip lines that cannot be converted to float
            pass
    
    # Convert the list of lists to a NumPy array
    lmat = np.vstack(lmat)

    # Reshape the data array
    d_cq_t = np.reshape(lmat, [len(idx), np.diff(idx)[0] - 2, 5])

    # Extract cell discharge data
    cell_discharge = d_cq_t[:, :, 4]
    cell_discharge = cell_discharge.T
    cell_discharge = cell_discharge[:, :-1]
    
    return cell_discharge


def create_ensemble_ET_xr(pathexe_list, output_path="ensemble_et.nc",
                          reference_datetime=None):
    """
    Read an ensemble of simulation ET results from fort.777 files and save to netCDF.

    Parameters
    ----------
    pathexe_list : list of str or Path
        List of paths to simulation execution directories, each containing a fort.777 file.
    output_path : str or Path, optional
        Path for the output netCDF file. Default is 'ensemble_et.nc'.
    reference_datetime : str, pd.Timestamp, np.datetime64, or xr.DataArray
        Reference date to anchor t=0 (e.g. '2023-06-01').
        Required when time coordinate is timedelta64.

    Returns
    -------
    ds_ensemble : xr.Dataset
        Combined xarray Dataset with an 'ensemble' dimension.
    """

    # ── 0. Validate & normalise reference_datetime ────────────────────────────
    def _parse_ref(ref):
        """Accept str, Timestamp, datetime64, or xr.DataArray scalar."""
        if ref is None:
            return None
        if isinstance(ref, xr.DataArray):
            ref = ref.values
        if isinstance(ref, np.ndarray):
            ref = ref.item()                    # numpy scalar → python scalar
        return pd.Timestamp(ref)

    ref = _parse_ref(reference_datetime)

    # ── 1. Read & stack ensemble ──────────────────────────────────────────────
    ds_list = []
    for i, ppl in enumerate(pathexe_list):
        fort777_path = Path(ppl) / "fort.777"
        df_fort777   = read_fort777(fort777_path)
        ds           = df_fort777.set_index(["time", "Y", "X"]).to_xarray()

        # check that not all pixels are NaN (sum can legitimately be 0)
        n_nan = int(ds['ACT. ETRA'].isnull().sum())
        n_total = int(ds['ACT. ETRA'].size)
        if n_nan == n_total:
            raise ValueError(
                f"ACT. ETRA is all-NaN in ensemble {i} ('{ppl}')\n"
                f"  n_nan    : {n_nan} / {n_total} pixels\n"
                f"  fort.777 : {fort777_path}"
            )
        logger.debug(f"  ensemble {i}: ACT. ETRA sum={float(ds['ACT. ETRA'].sum()):.4f}  "
              f"NaNs={n_nan}/{n_total} ({100*n_nan/n_total:.1f}%)")

        # drop band dim/coord if present
        if "band" in ds.dims:
            ds = ds.squeeze("band", drop=True)
        if "band" in ds.coords:
            ds = ds.drop_vars("band")
        ds = ds.expand_dims({"ensemble": [i]})
        ds_list.append(ds)

    # ds_ensemble = xr.concat(ds_list, dim="ensemble")
    ds_ensemble = xr.concat(ds_list, dim="ensemble", join="outer")  # was "inner" by default
    # ds_ensemble['ACT. ETRA'].isel(time=0,ensemble=0).plot.imshow()
    # ds_ensemble['ACT. ETRA'].isel(time=0,ensemble=1).plot.imshow()
    
    # store source paths as coordinate
    # ds_ensemble["ensemble_path"] = xr.DataArray(
    #     [str(p) for p in pathexe_list], dims=["ensemble"]
    # )

    # ── 2. Fix timedelta64 → datetime64 ──────────────────────────────────────
    if "time" in ds_ensemble.coords:
        time_vals = ds_ensemble["time"].values

        if np.issubdtype(time_vals.dtype, np.timedelta64):
            if ref is None:
                raise ValueError(
                    "reference_datetime is required when time is timedelta64.\n"
                    "Provide the simulation start date, e.g.:\n"
                    "  create_ensemble_ET_xr(..., reference_datetime='2023-06-01')"
                )
            dt_values = ref + pd.to_timedelta(time_vals)
            ds_ensemble = ds_ensemble.assign_coords(time=dt_values)
            logger.debug(f"  ✓ time converted: timedelta64 → datetime64  (ref: {ref.date()})")
            logger.debug(f"    range: {dt_values[0]} → {dt_values[-1]}")

        elif np.issubdtype(time_vals.dtype, np.datetime64):
            logger.debug(f"  ✓ time is already datetime64")

        else:
            logger.warning(f"  ⚠ unexpected time dtype: {time_vals.dtype} — skipping conversion")

    # ── 3. Clear encoding/attrs on all vars & coords ──────────────────────────
    ENCODING_KEYS = {
        'dtype', 'units', 'calendar', '_FillValue', 'missing_value',
        'scale_factor', 'add_offset', 'source', 'original_shape',
        'coordinates', 'chunksizes', 'contiguous',
    }
    for name in list(ds_ensemble.data_vars) + list(ds_ensemble.coords):
        for key in list(ds_ensemble[name].attrs.keys()):
            if key in ENCODING_KEYS:
                ds_ensemble[name].attrs.pop(key)
        ds_ensemble[name].encoding.clear()

    # ── 4. Save with explicit safe time encoding ──────────────────────────────
        time_vals = ds_ensemble["time"].values
        if np.issubdtype(time_vals.dtype, np.datetime64):
            ref_str = str(pd.Timestamp(time_vals[0]).date())  # use actual first time as ref
        else:
            ref_str = str(ref.date()) if ref else "2000-01-01"
    
        # ds_ensemble.to_netcdf(
        #     output_path,
        #     encoding={"time": {
        #         "dtype"   : "float64",
        #         "units"   : f"hours since {ref_str}",
        #         "calendar": "standard",
        #     }}
        # )
        # add this just before to_netcdf in create_ensemble_ET_xr
        logger.debug("About to save:")
        logger.debug(f"  time length: {ds_ensemble.dims['time']}")
        logger.debug(f"  time values: {ds_ensemble['time'].values}")
        logger.debug(ds_ensemble)

        ds_ensemble.to_netcdf(
                output_path,
                encoding={"time": {
                    "dtype"   : "float64",
                    "units"   : f"hours since {ref_str}",
                    "calendar": "standard",
                    "_FillValue": None,  # ← prevent NaN fill on time coordinate
                }}
            )

    logger.info(f"\n  ✓ saved → {output_path}")
    logger.debug(ds_ensemble)
    return ds_ensemble


def print_stats_ensemble_ET(ds, var="ACT. ETRA", time_unit="hours", origin=None):
    """
    Print summary statistics of the ensemble ET dataset.

    Parameters
    ----------
    ds : xr.Dataset
    var : str
        Variable to summarise. Default is 'ACT. ETRA'.
    time_unit : str
        Time unit for display: 'seconds', 'minutes', 'hours', 'days'. Default 'hours'.
    origin : str or datetime-like, optional
        If provided (e.g. '2023-06-01 06:00'), time steps are shown as
        absolute datetimes. Overrides time_unit display.
    """
    unit_divisor = cathy_utils.get_UNIT_divisor()  # was an undefined global (NameError)
    if time_unit not in unit_divisor:
        raise ValueError(f"time_unit must be one of {list(unit_divisor.keys())}")

    da = ds[var]
    time_vals = da.time.values  # timedelta64[ns]
    origin_ts = pd.Timestamp(origin) if origin is not None else None

    logger.debug("=" * 60)
    logger.debug(f"Variable: '{var}'")
    logger.debug(f"Dimensions: {dict(da.sizes)}")
    logger.debug("-" * 60)
    logger.debug(f"  Global mean:   {float(da.mean()):.4f}")
    logger.debug(f"  Global std:    {float(da.std()):.4f}")
    logger.debug(f"  Global min:    {float(da.min()):.4f}")
    logger.debug(f"  Global max:    {float(da.max()):.4f}")
    logger.debug("-" * 60)
    logger.debug("  Mean per time step:")
    for t in time_vals:
        val = float(da.sel(time=t).mean())
        logger.debug(f"    {cathy_utils._fmt_time(t, time_unit, origin_ts):>25s} -> {val:.4f}")
    logger.debug("-" * 60)
    logger.debug("  Ensemble spread (std) per time step:")
    for t in time_vals:
        spread = float(da.sel(time=t).std("ensemble").mean())
        logger.debug(f"    {cathy_utils._fmt_time(t, time_unit, origin_ts):>25s} -> {spread:.4f}")
    logger.debug("=" * 60)

# --- Usage examples ---
# Relative time in hours (default):
#   print_stats_ensemble_ET(ds, var="ACT. ETRA", time_unit="hours")
#
# Relative time in days:
#   print_stats_ensemble_ET(ds, var="ACT. ETRA", time_unit="days")
#
# Absolute datetime (origin = simulation start):
#   print_stats_ensemble_ET(ds, var="ACT. ETRA", origin="2023-06-01 06:00")


