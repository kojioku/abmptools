# -*- coding: utf-8 -*-
"""
top_exporter.py
---------------
Writes a :class:`TopModel` to a COGNAC UDF file using UDFManager.

Writing is split into five steps, in the order the UDF sections must
appear:

- ``_write_set_of_molecules``     -- Set_of_Molecules (topology)
- ``_write_molecular_attributes`` -- Molecular_Attributes (bonded terms)
- ``_write_interactions``         -- Interactions (nonbonded, pair styles)
- ``_append_structure``           -- one GRO frame → one dynamic record
- ``_set_default_condition``      -- Simulation_Conditions defaults
"""
from __future__ import annotations

import math
import logging
import os
import shutil
from contextlib import contextmanager
from pathlib import Path
from typing import Iterable, List, Optional, Sequence

from .top_model import KB_AMU_A2_PS2_K, GROFrameData, TopModel
from .angle_table import RESTRICTED_BENDING, write_angle_table
from .top_parser import TopParser
from .guard import check_top, phase_is_writable, raise_if_unsupported
from .top_adapter import TopAdapter

from .make_whole import make_frames_whole, unwrap_steps
from .molecule_select import select_molecules, subset_frames

logger = logging.getLogger(__name__)


class UDFExportError(RuntimeError):
    """Raised when writing a UDF field via UDFManager fails.

    The message carries the *section* of the export pipeline that was running
    (e.g. ``"Set_of_Molecules"``), the *template* / *output* paths, and the
    underlying UDFManager error so users can tell which schema field is
    incompatible with their UDFManager version (e.g. OCTA84 vs OCTA85).
    """


def _rewrite_cognac_include(udf_path: str, cognac_version: str) -> None:
    """Rewrite the ``\\include{"cognac<N>.udf"}`` directive in *udf_path*.

    Used so OCTA84 / OCTA viewer 9.1 users (which only ship cognac110.udf or
    earlier) can still consume the bundled default_template.udf -- which
    requests cognac112.udf -- by passing ``--cognac-version 110``.

    The substitution targets the first occurrence of a ``\\include{"cognac
    <digits>.udf"}`` token; non-cognac includes are left untouched.
    """
    import re
    path = Path(udf_path)
    text = path.read_text()
    pattern = re.compile(r'\\include\{\s*"cognac\d+\.udf"\s*\}')
    if pattern.search(text) is None:
        # No cognac include to rewrite -- silently leave the template alone
        # so non-cognac templates aren't disturbed.
        return
    new_directive = '\\include{"cognac' + str(cognac_version) + '.udf"}'
    # Pass replacement via lambda to bypass `re.sub`'s backslash interpretation.
    new_text = pattern.sub(lambda _m: new_directive, text, count=1)
    path.write_text(new_text)


def _is_multiplicity_continuation(name: str) -> bool:
    """``...:1`` / ``...:2`` のような多重度の 2 つめ以降か。"""
    head, sep, tail = str(name).rpartition(":")
    return bool(sep) and tail.isdigit() and tail != "0"


def _fudge_str(value) -> str:
    """0.5 -> '0.5'、 0.8333333 -> '0.8333333'。 末尾の 0 を残さない。"""
    return ("%.7f" % float(value)).rstrip("0").rstrip(".") or "0"


def _warn_if_template_box_differs(uobj, template_path, frame) -> None:
    """フレームの箱で :func:`udf_writer.warn_if_template_box_differs` を呼ぶ。"""
    from .udf_writer import warn_if_template_box_differs
    warn_if_template_box_differs(uobj, template_path,
                                 frame.cell[0], frame.cell[1], frame.cell[2])


def _static_structure_mol_count(uobj) -> int:
    """How many molecules already carry positions in the *static* Structure.

    A COGNAC UDF has a static (common) section and a series of dynamic records.
    ``gro2udf`` writes coordinates and the cell **only into dynamic records**;
    the static ``Structure`` and ``Initial_Structure`` blocks are whatever the
    template carried, and nothing here ever rewrites them. The bundled
    templates leave them empty, so they claim nothing. A template that is
    itself a real UDF -- the natural choice when round-tripping an OCTA or
    COGNAC system -- carries that system's coordinates, and those survive the
    conversion untouched while the records hold the new ones. Both halves are
    well formed, so nothing downstream objects.

    Asked through UDFManager rather than by reading the file, so binary UDFs
    answer too. Returns 0 when the block is empty, absent, or unreadable; this
    check must never be the reason a conversion fails.
    """
    try:
        uobj.jump(-1)
        n = uobj.size("Structure.Position.mol[]")
    except Exception:
        return 0
    try:
        return int(n)
    except (TypeError, ValueError):
        return 0


_OPENFF_TYPE_RE = __import__("re").compile(r"^MOL\d+_(\d+)$")


def _thin(frames, max_frames=None, frame_step=None):
    """Keep every ``frame_step``-th frame, or at most ``max_frames`` in total."""
    if not frames:
        return frames
    # `frame_step or 1` にすると **0 が黙って 1 になる**。明示的に 0 を
    # 渡されたらエラーにしたいので、None と 0 を区別する。
    if frame_step is not None and frame_step < 1:
        raise ValueError("frame_step must be >= 1, got %r" % (frame_step,))
    step = 1 if frame_step is None else frame_step
    if max_frames is not None:
        if max_frames < 1:
            raise ValueError("max_frames must be >= 1, got %r" % (max_frames,))
        step = max(1, -(-len(frames) // max_frames))
    return frames[::step] if step > 1 else frames


def _load_trajectory_frames(trajectory_path: str, gro_path: str,
                            max_frames=None, frame_step=None):
    """Load multi-frame coordinates from a .gro (multi-frame) or .xtc.

    The single-frame .gro at *gro_path* is only used to provide the atom
    count expected by the topology (for sanity-checking the trajectory).

    ``max_frames`` keeps at most that many frames **in total** (the stride is
    worked out here); ``frame_step`` keeps every Nth. Thinning happens while
    reading, so a long trajectory never has to fit in memory whole. Neither
    needs gmx.
    """
    ext = os.path.splitext(trajectory_path)[1].lower()
    if ext == ".gro":
        from .trajectory_io import frames_from_multi_gro
        frames = frames_from_multi_gro(trajectory_path)
        return _thin(frames, max_frames, frame_step)
    if ext == ".xtc":
        # Reuse the existing MDAnalysis-backed loader from abmptools.amorphous.
        from ..amorphous.trajectory_ingest import frames_from_xtc
        # frames_from_xtc requires the topology + xtc + the GROMACS .top.
        # The .top path is reachable via the caller's TopExporter.export
        # invocation; here we pass gro_path (= topology .gro) only.
        try:
            return frames_from_xtc(topology_path=gro_path,
                                   xtc_path=trajectory_path,
                                   top_path=None,
                                   step=1 if frame_step is None else frame_step,
                                   max_frames=max_frames)
        except ImportError as exc:
            # MDAnalysis は abmptools の依存ではなく、MD 環境付属の Python にも
            # 入っていない (docs/INSTALL.md)。**何を入れれば動くか**まで言う。
            raise RuntimeError(
                "reading a .xtc needs MDAnalysis, which is not installed "
                "(%s).\n"
                "  Install it:            pip install MDAnalysis\n"
                "  Or avoid it entirely:  pass a multi-frame .gro instead of "
                "the .xtc\n"
                "      gmx trjconv -f md.xtc -s md.tpr -pbc nojump -o traj.gro"
                % (exc,)
            ) from exc
    raise ValueError(
        f"Unsupported --trajectory extension {ext!r}; expected .gro or .xtc"
    )


def _load_energy_series(xvg_path: str):
    """Read a .xvg energy file into ``(times, {legend: values})``."""
    from .trajectory_io import read_xvg
    return read_xvg(xvg_path)


# Mapping from xvg legend names (gmx energy output) to UDF Statistics_Data
# class paths. Each entry maps an xvg legend to a (class_path, leaf_name,
# unit) triple. ``class_path`` is everything under ``Statistics_Data.`` up
# to and including the class (Energy / Temperature / Pressure / ...); the
# Instantaneous / Batch_Average / Total_Average leaves under that class are
# appended at write time. ``leaf_name`` is the trailing field inside the
# ``Energy.<Avg>`` triple (Bond, Angle, ...) -- for top-level classes like
# Temperature where ``Instantaneous`` is itself a double, leaf_name is "".
_XVG_TO_UDF_STATS = {
    # Energy components -- Statistics_Data.Energy.{Instantaneous,
    # Batch_Average, Total_Average}.<leaf> (native [epsilon] = kJ/mol)
    "Bond":          ("Energy", "Bond",          "[kJ/mol]"),
    "Angle":         ("Energy", "Angle",         "[kJ/mol]"),
    "Proper Dih.":   ("Energy", "Torsion",       "[kJ/mol]"),
    "Improper Dih.": ("Energy", "Torsion",       "[kJ/mol]"),
    "LJ-14":         ("Energy", "Nonbonding",    "[kJ/mol]"),
    "LJ (SR)":       ("Energy", "Nonbonding",    "[kJ/mol]"),
    "Disper. corr.": ("Energy", "Nonbonding",    "[kJ/mol]"),
    "Coulomb-14":    ("Energy", "Electrostatic", "[kJ/mol]"),
    "Coulomb (SR)":  ("Energy", "Electrostatic", "[kJ/mol]"),
    "Coul. recip.":  ("Energy", "Electrostatic", "[kJ/mol]"),
    "Potential":     ("Energy", "Potential",     "[kJ/mol]"),
    "Kinetic En.":   ("Energy", "Kinetic",       "[kJ/mol]"),
    "Total Energy":  ("Energy", "Total",         "[kJ/mol]"),
    # Bulk thermodynamic observables -- Statistics_Data.<Class>.{Instantaneous,
    # Batch_Average, Total_Average} (each leaf is a scalar, no further field).
    "Temperature":   ("Temperature", "",         "[K]"),
    # GROMACS' `Pressure` already includes the dispersion correction: with
    # DispCorr = EnerPres it is the virial pressure plus `Pres. DC`, which the
    # .edr also lists on its own for information. `Pres. DC` is therefore not
    # mapped (adding it would count it twice). Measured: the same coordinates and
    # velocities at step 0 (SPC water, GROMACS 2021.3 and 2026.3) give Pressure
    # 84180.04 bar with DispCorr = no and 83912.38 bar with EnerPres, a difference
    # of -267.66 bar against Pres. DC = -267.67 bar. In an NPT run (C-rescale,
    # ref-p 1 bar) the mean Pressure sits near 1 bar and Pressure + Pres. DC
    # does not (67 +- 26 bar against -152 bar).
    "Pressure":      ("Pressure",    "",         "[bar]"),
    "Density":       ("Density",     "",         "[kg/m^3]"),
    "Volume":        ("Volume",      "",         "[nm^3]"),
}


def _aggregate_statistics_per_frame(frames, energy_times, energy_series):
    """For each frame, build a per-frame statistics dict ready to be written
    into ``Statistics_Data.{Energy, Temperature, Pressure, Density, Volume}``
    of all three averaging modes (Instantaneous / Batch_Average / Total_Average).

    Returns
    -------
    list of dict, one per frame. Each dict maps
    ``(class_name, leaf_name, unit) -> (instantaneous, batch_avg, total_avg)``.

    - ``instantaneous`` is the xvg row matched to the frame time (nearest
      neighbour).
    - ``batch_avg`` is the mean of the xvg rows since the previous frame's
      matched row (single-frame batch when frames are aligned 1:1 with
      xvg rows; spans multiple xvg rows when xvg is denser than the
      trajectory).
    - ``total_avg`` is the running mean from xvg row 0 through the current
      frame's matched row.

    Multiple xvg legends folding to the same (class, leaf) (e.g. Proper +
    Improper Dih. -> Torsion) are summed within each averaging mode.

    Returns ``None`` when no energy data is available.
    """
    if not energy_times or not energy_series:
        return None

    # Pre-compute the xvg row index for each frame time (nearest neighbour).
    row_for_frame = []
    n_xvg = len(energy_times)
    for frame in frames:
        if frame is None:
            row_for_frame.append(None)
            continue
        target = frame.time
        best = 0
        best_diff = abs(energy_times[0] - target)
        for i in range(1, n_xvg):
            diff = abs(energy_times[i] - target)
            if diff < best_diff:
                best = i
                best_diff = diff
        row_for_frame.append(best)

    per_frame = []
    prev_row = -1  # exclusive lower bound for current batch
    for row_idx in row_for_frame:
        if row_idx is None:
            per_frame.append({})
            continue
        agg: dict = {}  # (class, leaf, unit) -> [inst, batch, total]
        batch_lo = prev_row + 1
        batch_hi = row_idx + 1   # exclusive
        total_lo = 0
        total_hi = row_idx + 1   # exclusive

        for legend_name, (cls, leaf, unit) in _XVG_TO_UDF_STATS.items():
            values = energy_series.get(legend_name)
            if not values or row_idx >= len(values):
                continue
            inst = values[row_idx]
            # batch_avg: mean over xvg rows in (prev_row, row_idx]
            batch_slice = values[batch_lo:batch_hi]
            batch_avg = sum(batch_slice) / len(batch_slice) if batch_slice else inst
            # total_avg: running mean from row 0 to row_idx
            total_slice = values[total_lo:total_hi]
            total_avg = sum(total_slice) / len(total_slice) if total_slice else inst

            key = (cls, leaf, unit)
            if key not in agg:
                agg[key] = [0.0, 0.0, 0.0]
            agg[key][0] += inst
            agg[key][1] += batch_avg
            agg[key][2] += total_avg
        per_frame.append(agg)
        prev_row = row_idx
    return per_frame


def build_display_type_map(model: TopModel) -> dict:
    """Map every atom type in the topology to a unique display name.

    :func:`_display_type_name` rewrites an interchange per-atom type to
    ``<element><N>``, where ``N`` is the atom's index **within its
    molecule**. That index restarts at zero for every moleculetype, so in
    a multi-component system two different types collide as soon as they
    share an element and a position: aripiprazole's ``APZ_2`` and lactic
    acid's ``LAC_2`` are both oxygens at index 2 and both wanted ``O2``.

    The UDF then carried two ``Atom_Type`` entries under one name with
    different Lennard-Jones parameters, and everything downstream that
    resolves a type by name -- ``interaction_Site``, ``Pair_Interaction``,
    every converter reading the file back -- picked the first. **The
    second component silently inherited the first's parameters.** Measured
    on APZ + lactic acid: 69 atom types, 68 unique names, and LJ-14 off by
    0.9 % after a round trip.

    So names are assigned once, for the whole topology, here:

    1. Every type takes its preferred ``<element><N>`` if that name is
       still free. First appearance in ``mol_specs`` order wins, which
       leaves a single-component system byte-identical to before.
    2. A type whose preferred name is taken gets the next index above the
       highest already used for its element.

    Conventional force-field types (GAFF ``c3``, OPLS ``opls_267``) pass
    through unchanged and are reserved first, so a generated name can
    never land on one.

    Returns ``{raw type name: display name}``; callers must use the same
    map everywhere or the UDF's cross-references stop resolving.

    The result is cached on the model. Three sections need it and the
    collision warning should be read once, not once per section.
    """
    cached = getattr(model, "_display_type_map", None)
    if cached is not None:
        return cached

    mol_names = {s.name for s in model.mol_specs}

    # First appearance order, and the element each type carries.
    order: List[str] = []
    element_of: dict = {}
    for spec in model.mol_specs:
        for atom in spec.atoms:
            if atom.type_name not in element_of:
                element_of[atom.type_name] = atom.element
                order.append(atom.type_name)

    preferred = {
        raw: _display_type_name(raw, element_of[raw], mol_names)
        for raw in order
    }

    display: dict = {}
    taken: set = set()

    # Pass 1: pass-through names first -- they are the force field's own
    # and must not be displaced -- then preferred names, first come first
    # served. Reserving before resolving stops an early collision from
    # stealing a name a later type would have taken cleanly.
    for raw in order:
        if preferred[raw] == raw:
            display[raw] = raw
            taken.add(raw)
    for raw in order:
        if raw in display:
            continue
        want = preferred[raw]
        if want not in taken:
            display[raw] = want
            taken.add(want)

    # Pass 2: whatever is left collided. Continue numbering above the
    # highest index already in use for that element.
    for raw in order:
        if raw in display:
            continue
        element = element_of[raw]
        # Start above the highest index already used for this element
        # rather than filling the first gap. The index no longer means the
        # interchange one either way, but a number outside the first
        # component's range reads as "this was renamed", where a low gap
        # filler looks exactly like a legitimate atom index.
        n = 0
        for name_taken in taken:
            if name_taken.startswith(element):
                tail = name_taken[len(element):]
                if tail.isdigit():
                    n = max(n, int(tail) + 1)
        while f"{element}{n}" in taken:
            n += 1
        name = f"{element}{n}"
        display[raw] = name
        taken.add(name)
        logger.warning(
            "atom type %r wanted the display name %r, which is already "
            "taken by another moleculetype; using %r instead. The index in "
            "an interchange type name is per molecule, so it repeats across "
            "components.", raw, preferred[raw], name)

    try:
        model._display_type_map = display
    except AttributeError:          # a slotted or frozen model still works
        pass
    return display


def _display_type_name(
    type_name: str,
    element: str,
    mol_names: Iterable[str] = (),
) -> str:
    """Convert an OpenFF interchange per-atom type name to ``<element><N>``.

    OpenFF SMIRNOFF / interchange assigns each atom a unique type named
    ``<moleculetype>_<index>``. OCTA viewer reads the **leading character**
    of a type name as the element symbol, so those names must be rewritten
    or the viewer assigns a different random colour per atom type and
    element-based CPK rendering breaks. ``methane_4`` -> ``C4`` keeps the
    per-atom uniqueness that LJ ``Pair_Interaction`` needs while restoring
    correct rendering.

    Conventional force-field type names (GAFF ``c3``, OPLS ``opls_267``)
    pass through unchanged.

    *mol_names* is the set of moleculetype names in the same topology, and
    is what separates the two cases: an interchange type name is exactly
    ``<one of those names>_<digits>``. Matching on the prefix rather than a
    fixed literal matters because **interchange names the type after the
    molecule**: it emitted ``MOL0_4`` when the molecule had no name, and
    emits ``methane_4`` once one is set (openff-interchange 0.4.2 with
    ``Molecule.name``). Hard-coding ``MOL\\d+`` silently stopped converting
    the moment callers started naming their molecules.

    With *mol_names* empty the old ``MOL<n>_<i>`` literal is still honoured,
    so callers that cannot supply the topology keep working.
    """
    prefix, sep, suffix = type_name.rpartition("_")
    if sep and suffix.isdigit() and prefix in set(mol_names):
        return f"{element}{suffix}"
    m = _OPENFF_TYPE_RE.match(type_name)
    if m:
        return f"{element}{m.group(1)}"
    return type_name


#: COGNAC takes "the medium outside the cutoff is a conductor" as a large
#: number; GROMACS writes the same thing as ``epsilon_rf = 0``.
_RF_INFINITY = 1.0e9


def _scale_charges_for_epsilon_r(uobj, model) -> int:
    """Fold ``epsilon_r`` into the charges, and say so. Returns how many.

    GROMACS divides every Coulomb term by ``epsilon_r`` (coarse-grained
    fields set it to 15). COGNAC's reaction field has no such field -- its
    one dielectric is the medium outside the cutoff -- so the only way to
    carry it is in the charges: U goes as q_i q_j / eps, which is the same
    as (q_i/sqrt(eps))(q_j/sqrt(eps)) with eps = 1.

    The energies and forces come out exactly right. **The charges in the
    file are then not the ones the topology lists**, which is why this is
    logged and recorded, not done quietly.
    """
    eps_r = float(getattr(model, "epsilon_r", 1.0) or 1.0)
    if abs(eps_r - 1.0) < 1e-12:
        return 0
    scale = 1.0 / math.sqrt(eps_r)
    loc = "Set_of_Molecules.molecule[].electrostatic_Site[].ES_Element"
    n = 0
    for m in range(uobj.size("Set_of_Molecules.molecule[]")):
        for k in range(uobj.size("Set_of_Molecules.molecule[].electrostatic_Site[]", [m])):
            q = uobj.get(loc, [m, k])
            if q:
                uobj.put(q * scale, loc, [m, k])
                n += 1
    if n:
        logger.warning(
            "epsilon_r = %g has been folded into %d charges (each multiplied "
            "by 1/sqrt(epsilon_r) = %.6f). The energies and forces match the "
            "original, but THE CHARGES IN THIS FILE ARE NOT THE TOPOLOGY'S: "
            "COGNAC's reaction field has no permittivity inside the cutoff. "
            "Anything that reads charges back from this file must undo it.",
            eps_r, n, scale)
    return n


def _warn_if_triclinic(frames, notes) -> None:
    """A triclinic box is written as a rectangle, so say how far off it is.

    ``Cell_Size`` holds six values (a, b, c and the three angles), but the
    frames come in carrying only the three lengths, so the angles go out as
    90 degrees. A viewer then draws a rectangular box around a
    non-rectangular configuration: a rhombic dodecahedron comes out 41%
    too large and the atoms fill one part of it, which is what a reader
    sees as "solvent on one side, vacuum on the other".

    Nothing here is wrong about the structure, or about the volume the data
    came from -- it is the drawn box that is wrong -- but it is the first
    thing anybody notices, so it does not get to be silent.
    """
    tri = [f for f in (frames or []) if getattr(f, "triclinic", False)]
    if not tri:
        return
    msg = ("{} of {} frame(s) have a non-rectangular (triclinic) box. Only "
           "its three lengths are written, with the angles at 90 degrees, "
           "so a viewer draws a rectangular box around it: the drawn box is "
           "larger than the real cell and the atoms fill only part of it (a "
           "rhombic dodecahedron is 41% too large). The coordinates and the "
           "cell lengths are unchanged".format(len(tri), len(frames or [])))
    logger.warning(msg)
    if isinstance(notes, list):
        notes.append(msg)


def _write_viewing_notes(out_path, notes) -> "Optional[Path]":
    """Put the notes in a file beside the UDF, so it cannot be separated.

    The UDF's own ``Unit_Parameter.Comment`` carries the force-field id that
    the downstream reads, so it must not be used for prose.
    """
    if not notes:
        return None
    path = Path(str(out_path) + ".notes.txt")
    path.write_text(
        "This file was written TO BE LOOKED AT, not to be run.\n"
        "Opening it and playing the trajectory is what it is for. Running it\n"
        "would stop, or would use a force field that is not the original,\n"
        "because of:\n\n"
        + "".join("  - {}\n".format(n) for n in notes)
        + "\nThe structure, the molecules, the bonds and the trajectory are\n"
          "complete. What is listed above is missing from the force field.\n",
        encoding="utf-8", newline="\n")
    logger.warning("what this file does not reproduce is written in %s",
                   path.name)
    return path


def _write_angle_tables(model, out_path) -> dict:
    """Write one table file per angle type that needs one; return the names.

    The files sit beside the UDF and are named after the angle type, so a
    second conversion into the same folder overwrites its own files and
    nobody else's.
    """
    out = {}
    specs = [at for at in getattr(model, "angle_type_specs", [])
             if getattr(at, "funct", 1) == RESTRICTED_BENDING]
    if not specs:
        return out
    folder = Path(out_path).resolve().parent
    for at in specs:
        safe = "".join(c if c.isalnum() or c in "-_" else "_" for c in at.name)
        name = "angle_{}_table.udf".format(safe)
        write_angle_table(folder / name, safe, at.k, at.theta0)
        out[at.name] = name
    logger.warning(
        "%d angle type(s) use restricted bending, which has no closed form "
        "here; each is written as a numerical table (%s). The function is "
        "reproduced, not approximated, but the files must travel with the UDF.",
        len(specs), ", ".join(sorted(out.values())))
    return out


def _put_with_unit_fallback(uobj, value, path, indices=None, unit=None):
    """Wrap ``uobj.put`` so callers can request a unit alias (e.g. ``"[nm]"``)
    that may not exist in older cognac schemas.

    cognac11.2 (OCTA85) declares unit aliases ``[nm]`` / ``[ps]``;
    cognac10.1 (OCTA8.4 / OCTA8.4) does not. Passing ``[nm]`` to
    UDFManager on cognac10.1 raises ``RuntimeError: ArgumentError: put data.``.
    We therefore attempt the put with the requested unit first, and if it
    fails fall back to a unit-less put so the value lands as-is in the
    schema's native unit (typically ``[sigma]`` for cognac), keeping older
    OCTA versions working without a separate code path.
    """
    if unit is not None:
        try:
            if indices is None:
                uobj.put(value, path, unit)
            else:
                uobj.put(value, path, indices, unit)
            return
        except Exception:
            pass  # fall through to the no-unit retry
    if indices is None:
        uobj.put(value, path)
    else:
        uobj.put(value, path, indices)


@contextmanager
def _section(name: str, template_path: str, out_path: str):
    """Wrap an export section so UDFManager errors carry diagnostic context.

    UDFManager raises bare ``RuntimeError`` / ``IndexError`` with no hint about
    which field path was being written. That makes "OCTA84 schema is missing
    field X" failures very hard to diagnose. This context manager re-raises
    the original exception as :class:`UDFExportError` with the section name,
    template path, and output path attached.
    """
    try:
        yield
    except UDFExportError:
        raise
    except Exception as exc:
        hint = (
            "this often means the template UDF schema is incompatible with your\n"
            "    OCTA's UDFManager. The bundled template requests cognac11.2 (OCTA85).\n"
            "    OCTA8.4 / OCTA8.4 only ships cognac10.1, and both the\n"
            "    `\\include` directive AND the data-section structure differ.\n"
            "    Recommended fix:\n"
            "      Open any minimal COGNAC UDF in your OCTA's GOURMET, hit\n"
            "      `File -> Save As` to dump it with your OCTA's native schema,\n"
            "      then pass that file via `--template <path>`. The data section\n"
            "      saved by GOURMET will match the cognac<N> schema available in\n"
            "      your install. See docs/gro2udf.md for full instructions."
        )
        raise UDFExportError(
            f"gro2udf: failed while writing section {name!r}.\n"
            f"  template UDF: {template_path}\n"
            f"  output  UDF: {out_path}\n"
            f"  underlying  : {type(exc).__name__}: {exc}\n"
            f"  hint        : {hint}"
        ) from exc


class TopExporter:
    """
    Orchestrate conversion from GROMACS TOP+GRO to COGNAC UDF.

    Usage::

        exporter = TopExporter()
        exporter.export("system.top", "output.gro",
                        template_path="template.udf",
                        out_path="result.udf")
    """

    def export(
        self,
        top_path: str,
        gro_path: str,
        template_path: str,
        out_path: str,
        mdp_path: Optional[str] = None,
        cognac_version: Optional[str] = None,
        topology_only: bool = False,
        initial_gro_path: Optional[str] = None,
        trajectory_path: Optional[str] = None,
        energy_path: Optional[str] = None,
        allow_unsupported: bool = False,
        for_viewing: bool = False,
        force_field: Optional[str] = "auto",
        nh_dof: str = "3N-3",
        max_frames: Optional[int] = None,
        frame_step: Optional[int] = None,
        constraints_as_bonds: Optional[float] = None,
        keep_molecules: Optional[List[str]] = None,
        make_whole: bool = False,
    ) -> None:
        """
        Parse *top_path* + *gro_path*, build :class:`TopModel`, write to *out_path*.

        Parameters
        ----------
        top_path      : path to GROMACS .top file (may include .itp via #include)
        gro_path      : path to GROMACS .gro file
        template_path : path to an existing COGNAC UDF file used as schema template
        out_path      : destination UDF path (created / overwritten)
        mdp_path      : optional path to GROMACS .mdp file; when provided,
                        Nose-Hoover Q and Ewald cutoff are computed from its values.
        cognac_version : optional override for the cognac<N>.udf include
                        directive in the template (e.g. ``"110"`` to fall back
                        from the bundled cognac112 default to the cognac110 schema
                        shipped with OCTA84 / OCTA viewer 9.1).
        for_viewing   : write a file meant to be **looked at**, not run.
                        Terms the engine cannot hold are left out instead of
                        failing the conversion, and every one of them is
                        written into the file's Comment, logged, and returned
                        in ``viewing_notes`` so the caller can show it. The
                        structure, the molecules and the trajectory are
                        complete; the force field is not.
        allow_unsupported : convert even when the .top contains terms that
                        gro2udf writes incorrectly (see :mod:`.guard`).
                        Off by default: such a conversion reports success and
                        produces a UDF that is quietly wrong.
        constraints_as_bonds : force constant (kJ/mol/nm^2) with which to
                        read ``[ constraints ]`` as harmonic bonds of the
                        constrained length. ``None`` (default) leaves them
                        unread, which the guard reports as fatal.
        keep_molecules : molecule type names to keep (e.g. the solute);
                        every other instance is left out of the UDF. The
                        .top / .gro / trajectory are the full originals: the
                        [ molecules ] order picks the atoms of each frame.
                        ``None`` (default) keeps everything.
        make_whole    : put every molecule back together in every frame by
                        walking its [ bonds ] and [ constraints ] (see
                        :mod:`.make_whole`). Needs neither gmx nor a .tpr.
        topology_only : when True, the resulting UDF contains the topology
                        (Set_of_Molecules / Molecular_Attributes / Interactions)
                        but **no** Structure record. Useful when the user
                        loads coordinates from a separate .gro/.xtc and energy
                        from a .xvg directly in OCTA viewer (GOURMET).
        """
        raw = TopParser(constraints_as_bonds=constraints_as_bonds,
                        virtual_sites_as_bonds=for_viewing).parse(top_path)
        if raw.n_constraints_as_bonds:
            logger.warning(
                "%d [ constraints ] read as harmonic bonds (k = %g kJ/mol/nm^2). "
                "Connectivity and lengths are exact; the force constant is a "
                "stand-in, since a constraint has none",
                raw.n_constraints_as_bonds, constraints_as_bonds)
        notes = []
        if for_viewing:
            fatal, warnings = check_top(raw, raw.sections,
                                        dihedral_functs=raw.dihedral_functs)
            notes = list(fatal) + list(warnings)
            if notes:
                logger.warning(
                    "FOR VIEWING ONLY: this file is written so the system can "
                    "be opened and looked at. Running it would stop or use a "
                    "different force field, because of:\n  - %s",
                    "\n  - ".join(notes))
        else:
            raise_if_unsupported(raw, raw.sections,
                                 allow_unsupported=allow_unsupported,
                                 dihedral_functs=raw.dihedral_functs)
        self.viewing_notes = notes
        keep_idx = None
        n_atoms_full = sum(len(raw.atomlist[raw.mol_types.index(m)])
                           for m in raw.mol_instance_list)
        # The walk runs over the full system, before any molecule is dropped:
        # frames come in with every atom.
        whole_steps = unwrap_steps(raw) if make_whole else None
        if keep_molecules:
            n_mols_full = len(raw.mol_instance_list)
            raw, keep_idx = select_molecules(raw, keep_molecules)
            logger.warning(
                "--keep-molecules %s: %d of %d molecules, %d of %d atoms kept",
                " ".join(keep_molecules), len(raw.mol_instance_list),
                n_mols_full, len(keep_idx), n_atoms_full)
        model = TopAdapter().build(raw, gro_path, mdp_path=mdp_path)
        model.for_viewing = for_viewing
        model.viewing_notes = notes
        if for_viewing and raw.n_virtual_sites_as_bonds:
            notes.append(
                "{} virtual site(s) written as particles tied to their first "
                "host with a bond of no force constant (the engine refuses a "
                "molecule whose atoms are not all connected)".format(
                    raw.n_virtual_sites_as_bonds))

        def _prepare(frames):
            """Make whole (full system), then cut to the kept molecules."""
            if frames is None:
                return None
            if whole_steps is not None:
                for f in frames:
                    if len(f.coord_list) != n_atoms_full:
                        raise ValueError(
                            "--make-whole: a frame has {} atoms but the .top "
                            "describes {}".format(len(f.coord_list), n_atoms_full))
                frames = make_frames_whole(frames, whole_steps)
            if keep_idx is not None:
                frames = subset_frames(frames, keep_idx, n_atoms_full)
            return frames

        model.frames = _prepare(model.frames)
        _warn_if_triclinic(model.frames, notes)

        # Resolve frames:
        #   --trajectory                          : multi-frame trajectory
        #                                           from .gro/.xtc
        #   --topology-only --initial-gro <path>  : single initial frame
        #                                           from <path>
        #   --topology-only (no --initial-gro)    : zero Structure records
        #                                           (skeleton, OCTA viewer loads
        #                                           trajectory separately)
        #   default                               : 1 frame from gro_path
        #                                           (already in model.frames)
        if trajectory_path is not None:
            frames: Optional[List[GROFrameData]] = _load_trajectory_frames(
                trajectory_path, gro_path,
                max_frames=max_frames, frame_step=frame_step)
            frames = _prepare(frames)
            energy_times, energy_series = (
                _load_energy_series(energy_path) if energy_path else (None, None)
            )
        elif topology_only:
            if initial_gro_path is not None:
                # Read a single frame from the override gro and embed it.
                initial_model = TopAdapter().build(
                    raw, initial_gro_path, mdp_path=mdp_path)
                frames = list(initial_model.frames[:1])
                frames = _prepare(frames)
            else:
                # No initial frame requested -> skeleton UDF with no Structure
                # record. OCTA viewer will attach trajectories itself.
                frames = []
            energy_series = None
            energy_times = None
        else:
            frames = None
            energy_series = None
            energy_times = None

        from .ff_detect import include_names
        decision = self.export_model(model, template_path, out_path,
                                     frames=frames,
                                     cognac_version=cognac_version,
                                     force_field=force_field,
                                     nh_dof=nh_dof,
                                     energy_times=energy_times,
                                     energy_series=energy_series,
                                     ff_includes=include_names(top_path))
        # 注記は **書き終わってから**。どの項を外したかは、書く段で
        # 決まるものもある (位相の書けない torsion はここで数える)
        if for_viewing:
            _write_viewing_notes(out_path, notes)
        return decision

    def export_model(
        self,
        model: TopModel,
        template_path: str,
        out_path: str,
        frames: Optional[List[GROFrameData]] = None,
        cognac_version: Optional[str] = None,
        energy_times: Optional[List[float]] = None,
        energy_series: Optional[dict] = None,
        force_field: Optional[str] = "auto",
        nh_dof: str = "3N-3",
        ff_includes: Sequence[str] = (),
    ):
        """
        Write *model* into a new UDF at *out_path* using *template_path* as schema.

        *force_field* is written as ``FF=n`` in ``Unit_Parameter.Comment``: a
        gro2udf name (``gaff2``, ``amber`` ...), a number, ``""`` to leave it
        unset, or ``"auto"`` (default) to name it from the topology
        (:mod:`.ff_detect`; *ff_includes* are the ``#include`` names, which
        :meth:`export` collects). Returns the :class:`~.ff_detect.FFDecision`,
        also kept as ``self.force_field_decision``.

        Steps (UDF sections must be written in this order):
        1. copy template → out_path
        2. erase existing dynamic records
        3. write Set_of_Molecules (common record)
        4. append one Structure record per frame in *frames* (or ``model.frames``)
        5. set_default_condition  (electrostatic flag)
        6. write Molecular_Attributes (atom types, potentials)
        7. write Interactions (LJ pair potentials)

        Parameters
        ----------
        model : TopModel
            Topology + FF type definitions. ``model.frames`` is used when
            ``frames`` is not provided.
        template_path, out_path : str
            Template COGNAC UDF (schema source) and destination path.
        frames : list of GROFrameData, optional
            Override the structure records. Intended for callers that want
            the topology from a static build but coordinates from a longer
            trajectory (e.g. fcewsmb's ``setupgetcontact_gromacs`` injects
            xtc-sourced frames here via
            :func:`abmptools.amorphous.trajectory_ingest.frames_from_xtc`).
        """
        try:
            from UDFManager import UDFManager
        except ImportError as exc:
            raise UDFExportError(
                "UDFManager module is required but could not be imported. "
                "Install OCTA and set PYTHONPATH to its python3/ directory.\n"
                f"  underlying: {type(exc).__name__}: {exc}"
            ) from exc

        if not os.path.exists(template_path):
            raise UDFExportError(
                f"Template UDF not found: {template_path}.\n"
                f"  hint: use the bundled template at "
                f"`abmptools/gro2udf/default_template.udf`, or supply your own."
            )

        with _section("template-copy", template_path, out_path):
            shutil.copy(template_path, out_path)
            if cognac_version is not None:
                _rewrite_cognac_include(out_path, cognac_version)

        with _section("UDFManager-open", template_path, out_path):
            uobj = UDFManager(out_path)

        # The static Structure is copied through from the template and never
        # rewritten here; say so when it is not empty, because the result then
        # carries two structures -- the template's in the static section and
        # the converted one in the records -- and both are well formed.
        n_static = _static_structure_mol_count(uobj)
        if n_static:
            logger.warning(
                "template %s already holds positions for %d molecule(s) in its "
                "static Structure block. gro2udf writes coordinates and the cell "
                "into dynamic records only, so that block is carried over "
                "unchanged and keeps the template's structure and box. Readers "
                "that take the static section rather than a record will see the "
                "template's coordinates, not the converted ones. Use an empty "
                "template (the bundled default_template.udf) if that is not "
                "what you want.",
                template_path, n_static,
            )

        with _section("erase-existing-records", template_path, out_path):
            ntotal = uobj.totalRecord()
            if ntotal > 0:
                uobj.eraseRecord(0, ntotal)

        # Angles with no closed form get a table file of their own, next to
        # the UDF, before the UDF that points at them is written.
        model._angle_tables = _write_angle_tables(model, out_path)

        with _section("Set_of_Molecules", template_path, out_path):
            self._write_set_of_molecules(uobj, model)
            # epsilon_r has no home in COGNAC's reaction field, so it rides
            # on the charges. Done here, right after they are written.
            _scale_charges_for_epsilon_r(uobj, model)

        frames_to_write = frames if frames is not None else model.frames
        # Pre-aggregate per-frame statistics (energy + temperature + pressure
        # + density + volume) when an .xvg series was given.
        per_frame_stats = _aggregate_statistics_per_frame(
            frames_to_write, energy_times, energy_series,
        )
        for i, frame in enumerate(frames_to_write):
            with _section(f"Structure[record={i}]", template_path, out_path):
                self._append_structure(
                    uobj, model, frame,
                    energy_values=per_frame_stats[i] if per_frame_stats else None,
                )

        if frames_to_write:
            with _section("static-cell", template_path, out_path):
                # 読んでから書く。 _write_static_cell が上書きしてしまうため
                _warn_if_template_box_differs(uobj, template_path,
                                              frames_to_write[0])
                self._write_static_cell(uobj, frames_to_write[0])

        with _section("force-field-id", template_path, out_path):
            from .udf_writer import set_force_field_comment
            decision = self._decide_force_field(model, force_field, ff_includes)
            if decision.name:
                set_force_field_comment(uobj, decision.name)

        with _section("default_condition", template_path, out_path):
            self._set_default_condition(uobj, model, nh_dof=nh_dof)
        with _section("Molecular_Attributes", template_path, out_path):
            self._write_molecular_attributes(uobj, model)
        with _section("Interactions", template_path, out_path):
            self._write_interactions(uobj, model)
        return self.force_field_decision

    # -------------------------------------------------------------------------
    # Force-field id
    # -------------------------------------------------------------------------

    def _decide_force_field(self, model, force_field, includes):
        """Resolve ``"auto"``; log one line a caller (or a GUI) can show:

        ``force field: gaff2 (FF=3), from the topology: ...`` or
        ``force field: not written (...). Name it with --ff <name>``.
        """
        from .ff_detect import FFDecision, detect
        from .udf_writer import ff_comment
        if force_field is not None and str(force_field).strip().lower() == "auto":
            decision = detect(model, includes)
            if decision.name:
                logger.info("force field: %s (%s), from the topology: %s",
                            decision.name, ff_comment(decision.name), decision.summary())
            else:
                logger.warning(
                    "force field: not written (%s). Name it with --ff <name> "
                    "(gaff, gaff2, amber, amber20, oplsaa, ... or a number). "
                    "Evidence: %s", "; ".join(decision.reasons), decision.summary())
        else:
            name = None if force_field is None or not str(force_field).strip() else str(force_field)
            decision = FFDecision(name, {"given": ["--ff %s" % force_field]} if name else {},
                                  [] if name else ["--ff '' (left unset)"])
            if name:
                ff_comment(name)        # an unknown name stops here, as before
                logger.info("force field: %s (%s), as given", name, ff_comment(name))
        self.force_field_decision = decision
        return decision

    # -------------------------------------------------------------------------
    # Writing helpers - one per UDF section
    # -------------------------------------------------------------------------

    @staticmethod
    def _write_set_of_molecules(uobj, model: TopModel) -> None:
        """Set_of_Molecules -- atoms, bonds and molecule counts."""
        display_map = build_display_type_map(model)
        uobj.jump(-1)

        e2Q = 18.224159264
        chargetype = "POINT_CHARGE"
        mol_type_names = model.mol_type_names
        mol_specs = model.mol_specs

        # --- atom / electrostatic / interaction site per molecule instance ---
        ncount = 0
        for imol, mol_name in enumerate(model.mol_instance_list):
            mol_idx = mol_type_names.index(mol_name)
            spec = mol_specs[mol_idx]

            uobj.put(mol_name, "Set_of_Molecules.molecule[].Mol_Name", [imol])

            for iatom, atom in enumerate(spec.atoms):
                # Atom_ID runs across the whole system, not per molecule.
                #
                # This was per-molecule local until 2.16, on the impression
                # that a global counter made the OCTA viewer's atom table
                # "look off". A UDF written by the tool that consumes
                # these files settles it: in one generated for 354-atom
                # molecules, molecule 0 starts at 0, molecule 1 at 354 and
                # molecule 2 at 708 -- a single running number. Per-molecule numbering repeats every ID in every
                # molecule, which is not what a reader of this file expects.
                #
                # Nothing references Atom_ID, so this is a label change only:
                # the cognac schema has bonds, angles, torsions and the two
                # site arrays all carry "Index of array" ints, which stay
                # local to the molecule (see `iatom` below).
                uobj.put(ncount,
                         "Set_of_Molecules.molecule[].atom[].Atom_ID",
                         [imol, iatom])
                # Atom_Name と Atom_Type_Name の役割分担 (2026-05-27 最終):
                # - Atom_Name      = element symbol (`C`, `O`, `H`)
                #   ABINIT-MP の read_pdb / obabel の xyz→pdb 変換で
                #   元素として解釈される。OCTA viewer の元素ベース描画
                #   (CPK 色, vdW 半径) もここから取得される。
                #   GROMACS 由来の force-field 型名 (例: "c30", "hc1") は
                #   obabel が atom type を `*` に変換し ABINIT-MP が
                #   "Atom type * is not supported" で失敗するため、
                #   Atom_Name には element symbol のみを使う。
                # - Atom_Type_Name = GROMACS top の atomtype 列の値
                #   = 現在使っている力場の型名:
                #     - OpenFF SMIRNOFF (interchange) → "MOL0_0", "MOL0_1", ...
                #       (per-atom unique な仮想 type)
                #     - GAFF / GAFF2 (antechamber / acpype 経由) → "c3", "oh",
                #       "hc", "h1", "os" 等
                #     - OPLS-AA → "opls_267" 等
                #   いずれも各 atom が unique な情報を持つので OCTA viewer
                #   の atom テーブルで type 別フィルタ等が可能。
                # - これにより `Atom_Type_Name` / `interaction_Site[].Type_Name`
                #   / `Molecular_Attributes.Atom_Type[].Name` が完全に同一値
                #   となり、UDF 内の atom type 参照整合性が自然に取れる。
                display_type = display_map[atom.type_name]
                uobj.put(atom.element,
                         "Set_of_Molecules.molecule[].atom[].Atom_Name",
                         [imol, iatom])
                uobj.put(display_type,
                         "Set_of_Molecules.molecule[].atom[].Atom_Type_Name",
                         [imol, iatom])
                uobj.put(0,
                         "Set_of_Molecules.molecule[].atom[].Chirality",
                         [imol, iatom])
                uobj.put(1,
                         "Set_of_Molecules.molecule[].atom[].Main_Chain",
                         [imol, iatom])

                uobj.put(chargetype,
                         "Set_of_Molecules.molecule[].electrostatic_Site[].Type_Name",
                         [imol, iatom])
                uobj.put(atom.charge * e2Q,
                         "Set_of_Molecules.molecule[].electrostatic_Site[].ES_Element",
                         [imol, iatom])
                uobj.put(iatom,
                         "Set_of_Molecules.molecule[].electrostatic_Site[].atom[]",
                         [imol, iatom, 0])

                uobj.put(display_type,
                         "Set_of_Molecules.molecule[].interaction_Site[].Type_Name",
                         [imol, iatom])
                uobj.put(iatom,
                         "Set_of_Molecules.molecule[].interaction_Site[].atom[]",
                         [imol, iatom, 0])
                ncount += 1

        # --- bonds / angles / torsions per molecule instance ---
        for imol, mol_name in enumerate(model.mol_instance_list):
            mol_idx = mol_type_names.index(mol_name)
            spec = mol_specs[mol_idx]

            for idat, bond in enumerate(spec.bonds):
                uobj.put(bond.potential_name,
                         "Set_of_Molecules.molecule[].bond[].Potential_Name",
                         [imol, idat])
                uobj.put(bond.atom1 - 1,
                         "Set_of_Molecules.molecule[].bond[].atom1",
                         [imol, idat])
                uobj.put(bond.atom2 - 1,
                         "Set_of_Molecules.molecule[].bond[].atom2",
                         [imol, idat])
                uobj.put(1.0,
                         "Set_of_Molecules.molecule[].bond[].Order",
                         [imol, idat])

            for idat, angle in enumerate(spec.angles):
                uobj.put(angle.potential_name,
                         "Set_of_Molecules.molecule[].angle[].Potential_Name",
                         [imol, idat])
                uobj.put(angle.atom1 - 1,
                         "Set_of_Molecules.molecule[].angle[].atom1",
                         [imol, idat])
                uobj.put(angle.atom2 - 1,
                         "Set_of_Molecules.molecule[].angle[].atom2",
                         [imol, idat])
                uobj.put(angle.atom3 - 1,
                         "Set_of_Molecules.molecule[].angle[].atom3",
                         [imol, idat])

            for idat, tors in enumerate(spec.torsions):
                uobj.put(tors.potential_name,
                         "Set_of_Molecules.molecule[].torsion[].Potential_Name",
                         [imol, idat])
                uobj.put(tors.atom1 - 1,
                         "Set_of_Molecules.molecule[].torsion[].atom1",
                         [imol, idat])
                uobj.put(tors.atom2 - 1,
                         "Set_of_Molecules.molecule[].torsion[].atom2",
                         [imol, idat])
                uobj.put(tors.atom3 - 1,
                         "Set_of_Molecules.molecule[].torsion[].atom3",
                         [imol, idat])
                uobj.put(tors.atom4 - 1,
                         "Set_of_Molecules.molecule[].torsion[].atom4",
                         [imol, idat])

        uobj.write()

    @staticmethod
    def _write_static_cell(uobj, frame: GROFrameData) -> None:
        """最初のフレームの箱を静的セルと Initial_Unit_Cell に書く。

        書かないとテンプレートの既定値 (同梱テンプレートなら 20 A 立方と
        100 A 立方) が残り、 座標と箱が別の系の UDF が黙って出る。
        実装は :func:`udf_writer.write_static_cell_abc`。
        """
        from .udf_writer import write_static_cell_abc
        write_static_cell_abc(uobj, frame.cell[0], frame.cell[1], frame.cell[2])

    @staticmethod
    def _append_structure(uobj, model: TopModel, frame: GROFrameData,
                          energy_values: Optional[dict] = None) -> None:
        """One GRO frame → one UDF dynamic record.

        When *energy_values* is given (mapping UDF field name -> float, e.g.
        ``{"Bond": 1596.5, "Angle": 2220.1, ...}``), those values land in
        ``Statistics_Data.Energy.Instantaneous.<field>`` of this record.
        """
        uobj.newRecord()

        mol_type_names = model.mol_type_names
        mol_specs = model.mol_specs
        ncount = 0

        for imol, mol_name in enumerate(model.mol_instance_list):
            mol_idx = mol_type_names.index(mol_name)
            spec = mol_specs[mol_idx]
            for iatom in range(len(spec.atoms)):
                posx, posy, posz = frame.coord_list[ncount]
                _put_with_unit_fallback(
                    uobj, posx, "Structure.Position.mol[].atom[].x",
                    [imol, iatom], "[nm]")
                _put_with_unit_fallback(
                    uobj, posy, "Structure.Position.mol[].atom[].y",
                    [imol, iatom], "[nm]")
                _put_with_unit_fallback(
                    uobj, posz, "Structure.Position.mol[].atom[].z",
                    [imol, iatom], "[nm]")
                ncount += 1

        cell = frame.cell
        # Defensive cast to Python float: UDFManager.put silently writes 0
        # when given numpy float32 / float64 (typical MDAnalysis dtype) --
        # this once made trajectory.udf carry Cell_Size = [0, 0, 0, ...]
        # and made fcews-manybody's moveintocell infinite-loop. Cast first,
        # then go through _put_with_unit_fallback for OCTA8.4 compatibility.
        _put_with_unit_fallback(uobj, float(cell[0]),
                                "Structure.Unit_Cell.Cell_Size.a", None, "[nm]")
        _put_with_unit_fallback(uobj, float(cell[1]),
                                "Structure.Unit_Cell.Cell_Size.b", None, "[nm]")
        _put_with_unit_fallback(uobj, float(cell[2]),
                                "Structure.Unit_Cell.Cell_Size.c", None, "[nm]")
        uobj.put(90.0, "Structure.Unit_Cell.Cell_Size.alpha")
        uobj.put(90.0, "Structure.Unit_Cell.Cell_Size.beta")
        uobj.put(90.0, "Structure.Unit_Cell.Cell_Size.gamma")
        uobj.put(frame.step, "Steps")
        _put_with_unit_fallback(uobj, frame.time, "Time", None, "[ps]")

        # Statistics_Data.* (Energy / Temperature / Pressure / Density /
        # Volume). For each (class, leaf), write the Instantaneous,
        # Batch_Average and Total_Average leaves so all three columns are
        # populated (matches the OCTA viewer reference layout).
        # Hamiltonian defaults to 0.0 (gmx energy doesn't expose it).
        for avg in ("Instantaneous", "Batch_Average", "Total_Average"):
            try:
                uobj.put(0.0,
                         f"Statistics_Data.Energy.{avg}.Hamiltonian")
            except Exception:
                pass
        if energy_values:
            for (cls, leaf, unit), (inst, batch, total) in energy_values.items():
                for avg_name, avg_value in (("Instantaneous", inst),
                                            ("Batch_Average", batch),
                                            ("Total_Average", total)):
                    path = f"Statistics_Data.{cls}.{avg_name}"
                    if leaf:
                        path = f"{path}.{leaf}"
                    try:
                        _put_with_unit_fallback(
                            uobj, avg_value, path, None, unit,
                        )
                    except Exception:
                        # Schema may lack this field on older cognac releases;
                        # skip silently to keep the rest of the record intact.
                        pass
        uobj.write()

    @staticmethod
    def _set_default_condition(uobj, model: TopModel,
                               nh_dof: str = "3N-3") -> None:
        """UDF の Simulation_Conditions と Interactions に既定値を書く。

        書く先ごとに分けてある。

        - :meth:`_write_potential_flags`  -- どの相互作用を計算するか
        - :meth:`_normalize_deformation_method` -- セル変形なし
        - :meth:`_write_coupling_masses` -- 熱浴の ``Q`` と圧力浴の ``Cell_Mass``
        - :meth:`_write_ewald_defaults`  -- 静電の既定
        - :meth:`_write_time_conditions` -- ``.mdp`` 由来の時間刻みとステップ数

        Parameters
        ----------
        nh_dof : "3N" か "3N-3"。 熱浴に結合する自由度の数え方。
        """
        uobj.jump(-1)
        TopExporter._write_potential_flags(uobj, model)
        TopExporter._normalize_deformation_method(uobj)
        TopExporter._write_coupling_masses(uobj, model, nh_dof)
        TopExporter._write_ewald_defaults(uobj, model)
        TopExporter._write_time_conditions(uobj, model)
        uobj.write()

    @staticmethod
    def _write_potential_flags(uobj, model: TopModel) -> None:
        """どの相互作用を計算するか。**topology が言うとおりに**書く。"""
        # --- potential flags ---
        # The COGNAC template ships with Angle / Torsion / Non_Bonding_1_4 set
        # to 0.  Leaving them there produces a UDF whose bonded terms are
        # written out in full but switched off, and whose 1-4 pairs are dropped
        # even though Scale_1_4_Pair is set below.  Declare the full AMBER/GAFF
        # convention explicitly: bonded terms on, 1-3 excluded, 1-4 scaled.
        flags = "Simulation_Conditions.Calc_Potential_Flags."
        uobj.put(1, flags + "Bond")
        uobj.put(1, flags + "Angle")
        uobj.put(1, flags + "Torsion")
        uobj.put(1, flags + "Non_Bonding_Interchain")
        uobj.put(1, flags + "Non_Bonding_Intrachain")
        # 1-3 / 1-4 come from nrexcl, not from a convention:
        #   nrexcl 1 -> only the bonded neighbour is excluded (1-3 and 1-4 count)
        #   nrexcl 2 -> 1-3 excluded as well
        #   nrexcl 3 -> 1-4 too (the all-atom default)
        # Fixing these at the all-atom values drops interactions a
        # coarse-grained field expects, which shows up as a non-bonded
        # energy that is too low and is otherwise invisible.
        values = sorted(set((getattr(model, "nrexcl", {}) or {}).values()))
        nrexcl = values[-1] if values else 3
        if len(values) > 1:
            logger.warning(
                "the molecules do not share one nrexcl (%s); COGNAC has only "
                "system-wide 1-3/1-4 flags, so the largest (%d) is used and "
                "the molecules with a smaller one lose some non-bonded pairs",
                ", ".join(str(v) for v in values), nrexcl)
        # [ pairs ] puts the 1-4 interaction back, scaled by fudgeLJ/fudgeQQ
        # (the all-atom convention: exclude up to 1-4, then re-add it at 5/6).
        # COGNAC spells that as 1_4 on with Scale_1_4_Pair, so the section's
        # presence decides, not nrexcl alone.
        has_pairs = bool((getattr(model, "sections", {}) or {}).get("pairs"))
        uobj.put(1 if nrexcl < 2 else 0, flags + "Non_Bonding_1_3")
        uobj.put(1 if (nrexcl < 3 or has_pairs) else 0, flags + "Non_Bonding_1_4")
        uobj.put(1, flags + "Electrostatic")
        # Tail correction follows the .mdp's DispCorr. With it on, COGNAC
        # does not shift the LJ to zero at the cutoff, so every pair inside
        # carries an offset; GROMACS shifts by default (vdw-modifier =
        # Potential-shift) and corrects only when DispCorr says so.
        # Without a .mdp the template's value is left alone, so conversions
        # that never passed one keep behaving as before.
        disp = getattr(model, "dispcorr", None)
        if disp is not None:
            uobj.put(0 if disp in ("", "no", "none") else 1,
                     flags + "Tail_Correction")

    @staticmethod
    def _write_coupling_masses(uobj, model: TopModel, nh_dof: str) -> None:
        """熱浴の ``Q`` と圧力浴の ``Cell_Mass``、 重心運動の除去。

        ``Q [amu A^2] = g * k_B * T * tau^2``  (k_B = 0.83144626 amu A^2/ps^2/K)

        ``g`` の数え方は ``nh_dof`` で選ぶ。 ``Cell_Mass`` は系の全質量。
        Berendsen 系だけは質量ではなく ``tau_T`` を直に持つ。
        """
        # --- Nose-Hoover Q ---
        n = model.n_atoms_total
        if n > 0:
            # 熱浴に結合している自由度。 既定は **3N**。 UDF を書き出す側の
            # 慣行が重心運動を除かない `comm-mode = None` なので、 それに
            # 合わせてある (実測: 原子数 23〜3050 の 4 系で、 既存 UDF の Q が
            # Q = 3N*kB*T*(0.1 ps)^2 にぴったり乗る。 GROMACS も
            # "degrees of freedom ... is 9150" = 3N と報告した)。
            # `comm-mode = Linear` (GROMACS の既定) で流すなら 3 を引く方が
            # 正しいので、 --nh-dof 3N-3 で選べるようにしてある。
            # 差は 3050 原子で 0.03%、 80 原子で 0.6% 程度。
            g = max(1, 3 * n - 3) if nh_dof == "3N-3" else max(1, 3 * n)

            # 数え方に合わせて重心運動の除去も設定する。 これを書かないと
            # 下流の変換器が `comm-mode = None` の mdp を出すので、
            # --nh-dof 3N-3 で Q を 3N-3 で作っても GROMACS は 3N で積分し、
            # **オプションが説明どおりに動かない** (2026-09-12 に実機で確認)。
            # UDF から mdp への対応:
            #   Calc_Moment=0                        -> comm-mode = None
            #   Calc_Moment=1, Stop_Translation=1    -> comm-mode = Linear
            #   さらに Stop_Rotation=1               -> comm-mode = Angular
            _moment = "Simulation_Conditions.Dynamics_Conditions.Moment."
            _linear = 1 if nh_dof == "3N-3" else 0
            uobj.put(_linear, _moment + "Calc_Moment")
            uobj.put(_linear, _moment + "Stop_Translation")
            uobj.put(0, _moment + "Stop_Rotation")
            if _linear:
                # nstcomm。 GROMACS の既定 (100) に合わせる
                uobj.put(100, _moment + "Interval_of_Calc_Moment")
            Q = g * KB_AMU_A2_PS2_K * model.ref_t * (model.tau_t ** 2)
            # ★ NVT だけでなく NPT 系にも同じ Q を入れる。
            # Q は **アルゴリズムごとに別のフィールド**に置かれる。 NVT の分
            # しか書かないと、 NPT に切り替えた瞬間に Q=0 が読まれて
            # **tau_t = 0** になり、 Nose-Hoover が 0 除算して箱が nan に飛ぶ
            # (2026-09-12 実機)。 NVT では露見しないのはこのため。
            for _alg in ("NVT_Nose_Hoover",
                         "NPT_Parrinello_Rahman_Nose_Hoover",
                         "NPT_Andersen_Nose_Hoover"):
                uobj.put(Q, "Simulation_Conditions.Solver.Dynamics.%s.Q" % _alg)

            # 書いた Q が GROMACS の tau_t に直るといくつになるかを出す。
            # Q は熱浴質量なので、 UDF を見ただけでは応答の速さが分からない。
            # GROMACS 側は tau_t = 2*pi*sqrt(Q_d/(g*k_B*T)) (リファレンス
            # マニュアル 式 51 を tau_T について解いたもの)。
            # 実用域 (0.5-2 ps) を外れていたら警告する。
            _ml2 = 1.0 * 0.1 ** 2          # amu, nm を仮定した Unit_Parameter
            _tau_t = 2.0 * math.pi * math.sqrt(
                Q * _ml2 / (g * 0.0083144626 * model.ref_t))
            _msg = ("Nose-Hoover Q = %.1f corresponds to tau_t = %.3f ps "
                    "(g = %d). Check the tau_t in whatever .mdp you run; "
                    "see docs/udf2gro.md. Override with `udf2gro --tau-t`.")
            if not 0.1 <= _tau_t <= 5.0:
                logger.warning(_msg, Q, _tau_t, g)
            else:
                logger.info(_msg, Q, _tau_t, g)

            # Cell_Mass は系の全質量。 UDF を書き出す側の慣行に合わせている
            # (`CognacSystemUtil.setCellMass`。 実測 4 系で一致)。
            # 未記入 (0) だと tau_p の式が 0 になり、 下限 2.0 に丸められる。
            total_mass = sum(
                model.mass_dict.get(a.type_name, 0.0)
                for mol_name in model.mol_instance_list
                for a in model.mol_specs[
                    model.mol_type_names.index(mol_name)].atoms)
            for _alg in ("NPH_Andersen", "NPH_Parrinello_Rahman",
                         "NPT_Andersen_Nose_Hoover",
                         "NPT_Parrinello_Rahman_Nose_Hoover"):
                try:
                    uobj.put(float(total_mass),
                             "Simulation_Conditions.Solver.Dynamics.%s.Cell_Mass"
                             % _alg)
                except Exception:                        # noqa: BLE001
                    pass
            # Berendsen 系は Q ではなく tau_T [ps] を直に読む
            for _alg in ("NVT_Berendsen", "NPT_Berendsen"):
                try:
                    _put_with_unit_fallback(
                        uobj, float(model.tau_t),
                        "Simulation_Conditions.Solver.Dynamics.%s.tau_T" % _alg,
                        None, "[ps]")
                except Exception:                        # noqa: BLE001
                    pass

    @staticmethod
    def _write_ewald_defaults(uobj, model: TopModel) -> None:
        """静電。``Scale_1_4_Pair`` は 5/6 (AMBER 規約)。

        **``.mdp`` が reaction-field と言っているなら、そのとおりに書く。**
        COGNAC の Reaction_Field は、外側の誘電率を無限とした式

            U = q_i q_j / (eps r) [1 + r^3 / (2 rc^3)] - 3 q_i q_j / (2 eps rc)

        (COGNAC manual eq. 2.89) で、これは GROMACS の
        ``coulombtype = reaction-field`` + ``epsilon_rf = 0`` と同じ形。
        ``epsilon_r`` も ``rcoulomb`` もそのまま渡せる。Ewald のまま書くと、
        誘電率 (粗視化では 15) が落ちて静電が何倍にもなる。
        """
        loc = "Interactions.Electrostatic_Interaction[0]"
        uobj.put("POINT_CHARGE",      loc + ".Name")
        uobj.put(0.83333333333333,    loc + ".Scale_1_4_Pair")
        ctype = (getattr(model, "coulombtype", "") or "").lower()
        rc = getattr(model, "coulomb_cutoff", None)
        if ctype.startswith("reaction") and rc:
            uobj.put("Reaction_Field", loc + ".Algorithm")
            # COGNAC's Dielectric_Constant here is the medium *outside* the
            # cutoff (eq. 2.89 of its manual), the counterpart of GROMACS'
            # epsilon_rf; 0 in a .mdp means infinity, and COGNAC takes a
            # large number for that. The permittivity *inside* the cutoff
            # (GROMACS epsilon_r) has no field at all -- see
            # _scale_charges_for_epsilon_r for how it is carried.
            eps_rf = float(getattr(model, "epsilon_rf", 0.0) or 0.0)
            uobj.put(_RF_INFINITY if eps_rf <= 0.0 else eps_rf,
                     loc + ".Reaction_Field.Dielectric_Constant")
            _put_with_unit_fallback(uobj, rc,
                                    loc + ".Reaction_Field.cutoff", None, "[nm]")
            return
        uobj.put("Ewald",             loc + ".Algorithm")
        uobj.put(0.0,                 loc + ".Ewald.Dielectric_Constant")
        uobj.put(model.ewald_r_cutoff, loc + ".Ewald.R_cutoff")
        uobj.put("Auto",              loc + ".Ewald.Ewald_Parameters")

    @staticmethod
    def _write_time_conditions(uobj, model: TopModel) -> None:
        """``.mdp`` 由来の時間刻み・総ステップ・出力間隔。"""
        # --- Dynamics_Conditions.Time (from MDP) ---
        # delta_T native unit is [tau]; we pass [ps] and let UDFManager
        # convert via Unit_Parameter.
        time_loc = "Simulation_Conditions.Dynamics_Conditions.Time"
        if model.dt_ps > 0.0:
            _put_with_unit_fallback(uobj, model.dt_ps,
                                    time_loc + ".delta_T", None, "[ps]")
        if model.nsteps > 0:
            uobj.put(model.nsteps, time_loc + ".Total_Steps")
        # Prefer the trajectory output interval (nstxout-compressed),
        # falling back to nstenergy so frame-aligned energy plots line up.
        out_interval = (model.nstxout_compressed
                        if model.nstxout_compressed > 0
                        else model.nstenergy)
        if out_interval > 0:
            uobj.put(out_interval, time_loc + ".Output_Interval_Steps")


    #: Location of the cell-deformation selector.
    _DEFORM_METHOD = ("Simulation_Conditions.Dynamics_Conditions"
                      ".Deformation.Method")

    @classmethod
    def _normalize_deformation_method(cls, uobj):
        """Write "no deformation" as "" rather than the string "None".

        The COGNAC schema offers "None" for this select and COGNAC itself
        writes it, but the GROMACS exporters downstream test the field with
        ``len(method) > 0`` and then match it against the deformations they
        support, so "None" reads as an unrecognised deformation and aborts::

            GROMACS_ConvertError:
                Error!! deformation type 'None' is not supported.

        (seen in a downstream GROMACS converter;
        ``abmptools.udf2gro`` carried the same guard until 2.13.4.)  That converter
        writes "" in its own UDFs, so "" is what both COGNAC and those
        converters accept.

        Only "None" is rewritten -- a template that deliberately asks for
        ``Cell_Deformation`` or ``Lees_Edwards`` keeps its setting.
        """
        if uobj.get(cls._DEFORM_METHOD) == "None":
            uobj.put("", cls._DEFORM_METHOD)

    @staticmethod
    def _write_molecular_attributes(uobj, model: TopModel) -> None:
        """Molecular_Attributes -- bonded terms per molecule type."""
        display_map = build_display_type_map(model)
        uobj.jump(-1)

        # --- Atom_Type (unique types in order of first appearance) ---
        # Each entry maps a display name (e.g. "C4", "H19") to the mass of the
        # original OpenFF interchange type (MOL0_X). The display name matches
        # what we wrote in Set_of_Molecules.atom[].Atom_Type_Name and
        # interaction_Site[].Type_Name, preserving UDF cross-references.
        seen_types: List[tuple] = []  # list of (display_name, raw_type_name)
        seen_keys: set = set()
        for spec in model.mol_specs:
            for atom in spec.atoms:
                if atom.type_name not in seen_keys:
                    seen_keys.add(atom.type_name)
                    display = display_map[atom.type_name]
                    seen_types.append((display, atom.type_name))

        for ndata, (display, raw_type) in enumerate(seen_types):
            uobj.put(display,
                     "Molecular_Attributes.Atom_Type[].Name",
                     [ndata])
            mass = model.mass_dict.get(raw_type, 0.0)
            uobj.put(mass,
                     "Molecular_Attributes.Atom_Type[].Mass",
                     [ndata])

        # --- Bond_Potential (Harmonic) ---
        for j, bt in enumerate(model.bond_type_specs):
            uobj.put(bt.name,
                     "Molecular_Attributes.Bond_Potential[].Name", [j])
            uobj.put("Harmonic",
                     "Molecular_Attributes.Bond_Potential[].Potential_Type", [j])
            _put_with_unit_fallback(uobj, bt.r0,
                     "Molecular_Attributes.Bond_Potential[].R0", [j], "[nm]")
            _put_with_unit_fallback(uobj, bt.kb,
                     "Molecular_Attributes.Bond_Potential[].Harmonic.K",
                     [j], "[kJ/mol/nm^2]")

        # --- Angle_Potential ---
        # funct 1 (harmonic in theta)  -> COGNAC "Theta"  : U = k/2 (t - t0)^2
        # funct 2 (GROMOS-96 cosine)   -> COGNAC "Cosine" : U = k/2 (cos t - cos t0)^2
        #
        # The two forms are not interchangeable and their k do not even share
        # a unit (kJ/mol/rad^2 against kJ/mol), so writing a funct 2 angle as
        # "Theta" puts the right number in the wrong potential. Coarse-grained
        # fields use funct 2 throughout; it also appears in GROMOS and in
        # hand-written .itp files for any resolution.
        #
        # theta0 is written as its supplement either way, because COGNAC
        # measures the angle from the other side. Cosine is unaffected by
        # that: cos(180 - t) = -cos(t) flips both terms of the difference,
        # and the difference is squared.
        tables = getattr(model, "_angle_tables", {}) or {}
        for j, at in enumerate(model.angle_type_specs):
            q0 = 180.0 - at.theta0   # COGNAC convention: supplement of GROMACS theta0
            uobj.put(at.name,
                     "Molecular_Attributes.Angle_Potential[].Name", [j])
            if getattr(at, "funct", 1) == RESTRICTED_BENDING:
                # No closed form for restricted bending, but a table of the
                # function itself is not an approximation of its shape -- only
                # of how finely it is sampled, which is measured.
                uobj.put("Table_Angle",
                         "Molecular_Attributes.Angle_Potential[].Potential_Type", [j])
                uobj.put(q0,
                         "Molecular_Attributes.Angle_Potential[].theta0", [j])
                uobj.put(tables.get(at.name, at.name + "_table.udf"),
                         "Molecular_Attributes.Angle_Potential[].Table_Angle.UDF_Name", [j])
                uobj.put("NO",
                         "Molecular_Attributes.Angle_Potential[].Table_Angle.Use_Fast", [j])
                uobj.put(4,
                         "Molecular_Attributes.Angle_Potential[].Table_Angle.NO.Order", [j])
            elif getattr(at, "funct", 1) == 2:
                uobj.put("Cosine",
                         "Molecular_Attributes.Angle_Potential[].Potential_Type", [j])
                uobj.put(q0,
                         "Molecular_Attributes.Angle_Potential[].theta0", [j])
                _put_with_unit_fallback(uobj, at.k,
                         "Molecular_Attributes.Angle_Potential[].Cosine.K",
                         [j], "[kJ/mol]")
            else:
                uobj.put("Theta",
                         "Molecular_Attributes.Angle_Potential[].Potential_Type", [j])
                uobj.put(q0,
                         "Molecular_Attributes.Angle_Potential[].theta0", [j])
                _put_with_unit_fallback(uobj, at.k,
                         "Molecular_Attributes.Angle_Potential[].Theta.K",
                         [j], "[kJ/mol/rad^2]")

        # --- Torsion_Potential ---
        # Each TorsionTypeSpec is already one term (params = [PHASE, PK, PN] for Amber).
        skipped_phase = []
        for j, tt in enumerate(model.torsion_type_specs):
            funct = tt.funct
            params = tt.params

            # A phase that is neither 0 nor 180 cannot be written at all:
            # every torsion the engine has is a polynomial in cos(phi), and
            # such a term is odd in phi. In a file meant to be looked at,
            # leave it out and say so, rather than write a different one.
            if (getattr(model, "for_viewing", False) and funct in (1, 9, 4)
                    and params and not phase_is_writable(params[0])):
                skipped_phase.append((tt.name, float(params[0])))
                continue

            if funct in (1, 9, 4):
                # Amber: params = [PHASE, PK, PN]
                PHASE = params[0]
                PK = params[1]
                PN = params[2]
                uobj.put(tt.name,
                         "Molecular_Attributes.Torsion_Potential[].Name", [j])
                uobj.put("Amber",
                         "Molecular_Attributes.Torsion_Potential[].Potential_Type", [j])
                _put_with_unit_fallback(uobj, PK,
                         "Molecular_Attributes.Torsion_Potential[].Amber.PK",
                         [j], "[kJ/mol]")
                uobj.put(1,
                         "Molecular_Attributes.Torsion_Potential[].Amber.IDIVF", [j])
                uobj.put(PN,
                         "Molecular_Attributes.Torsion_Potential[].Amber.PN", [j])
                uobj.put(PHASE,
                         "Molecular_Attributes.Torsion_Potential[].Amber.PHASE", [j])
                uobj.put(1,
                         "Molecular_Attributes.Torsion_Potential[].Amber.trans_is_0",
                         [j])
                # ★ 1-4 のスケーリングを User_Torsion に添える。 これが無いと
                # 下流は 1-4 の扱いを決められず、 NPT が流せない (2026-09-12
                # に実機で確認。 下流で力場を取得しなおすと SCNB/SCEE
                # が入り、 それで通るようになった)。 名前は AMBER の慣用だが、
                # 値は GROMACS の fudge をそのまま入れる (実測で一致)。
                # 多重度の 2 つめ以降には付けない ---- 取り直し後のファイルも
                # 先頭の項にだけ持っていた。
                if not _is_multiplicity_continuation(tt.name):
                    for kk, (nm, val) in enumerate(
                            (("SCNB", model.fudge_lj), ("SCEE", model.fudge_qq))):
                        uobj.put(nm,
                                 "Molecular_Attributes.Torsion_Potential[]"
                                 ".User_Torsion.Parameters[].Name", [j, kk])
                        uobj.put(_fudge_str(val),
                                 "Molecular_Attributes.Torsion_Potential[]"
                                 ".User_Torsion.Parameters[].Value", [j, kk])

            elif funct == 3:
                # Ryckaert-Bellemans / Cosine_Polynomial
                nparams = len(params)
                while nparams > 0 and params[nparams - 1] == 0.0:
                    nparams -= 1
                uobj.put(tt.name,
                         "Molecular_Attributes.Torsion_Potential[].Name", [j])
                uobj.put("Cosine_Polynomial",
                         "Molecular_Attributes.Torsion_Potential[].Potential_Type", [j])
                uobj.put(nparams,
                         "Molecular_Attributes.Torsion_Potential[].Cosine_Polynomial.N",
                         [j])
                _put_with_unit_fallback(uobj, 1.0,
                         "Molecular_Attributes.Torsion_Potential[].Cosine_Polynomial.K",
                         [j], "[kJ/mol]")
                for k in range(nparams):
                    uobj.put(params[k],
                             "Molecular_Attributes.Torsion_Potential[].Cosine_Polynomial.p[]",
                             [j, k])
            else:
                logger.warning("torsion funct=%s is not supported (%s)",
                               funct, tt.name)

        uobj.write()

        if skipped_phase:
            logger.warning(
                "%d torsion type(s) left out: their phase is neither 0 nor "
                "180 degrees, which no torsion here can hold (e.g. %s at "
                "%.1f deg). The structure and the molecules are complete; "
                "these terms are not in the file",
                len(skipped_phase), skipped_phase[0][0], skipped_phase[0][1])
            getattr(model, "viewing_notes", []).append(
                "{} torsion type(s) left out (phase neither 0 nor 180 deg; "
                "e.g. {} at {:.1f})".format(len(skipped_phase),
                                            skipped_phase[0][0],
                                            skipped_phase[0][1]))

    @staticmethod
    def _write_interactions(uobj, model: TopModel) -> None:
        """Interactions -- nonbonded pair styles and mixing."""
        uobj.jump(-1)

        # Collect atom types actually referenced in Set_of_Molecules
        # and build raw_type -> display_name lookup (e.g. MOL0_4 -> C4).
        used_types: set = set()
        display_map = build_display_type_map(model)
        for spec in model.mol_specs:
            for atom in spec.atoms:
                used_types.add(atom.type_name)

        # Molecular_Attributes.Interaction_Site_Type
        #
        # Range comes from sigma, and a field that keeps its LJ in
        # [ nonbond_params ] has sigma = 0 in [ atomtypes ]; the self pair is
        # then the only place the size of the site is written down.
        explicit = getattr(model, "nonbond_params", {}) or {}
        ncount = 0
        for at in model.atom_type_specs:
            if at.name not in used_types:
                continue
            sigma_self = at.sigma
            own = explicit.get((at.name, at.name))
            if own and own[0] > 0.0:
                sigma_self = own[0]
            rval = sigma_self * 1.5
            # COGNAC needs Range(i) + Range(j) >= Cutoff for every pair it has
            # to find, and refuses the input otherwise. With the old per-pair
            # cutoff of 2.5 sigma the 1.5 sigma range always covered it
            # (3 sigma > 2.5 sigma); a cutoff read from the .mdp does not
            # scale with sigma, so the smallest site sets the floor.
            cut = getattr(model, "vdw_cutoff", None)
            if cut:
                rval = max(rval, cut * 0.55)
            uobj.put(display_map.get(at.name, at.name),
                     "Molecular_Attributes.Interaction_Site_Type[].Name",
                     [ncount])
            uobj.put(1,
                     "Molecular_Attributes.Interaction_Site_Type[].Num_of_Atoms",
                     [ncount])
            _put_with_unit_fallback(uobj, rval,
                     "Molecular_Attributes.Interaction_Site_Type[].Range",
                     [ncount], "[nm]")
            uobj.put(0,
                     "Molecular_Attributes.Interaction_Site_Type[].Rigid",
                     [ncount])
            ncount += 1

        # Interactions.Pair_Interaction (Lennard-Jones)
        s2c = 2.5
        combrule = model.comb_rule
        scale = model.fudge_lj
        location = "Interactions.Pair_Interaction[]"
        types_used = [at for at in model.atom_type_specs if at.name in used_types]
        ntypes = len(types_used)
        ncount = 0

        for j1 in range(ntypes):
            for j2 in range(j1, ntypes):
                at1 = types_used[j1]
                at2 = types_used[j2]
                s1, s2 = at1.sigma, at2.sigma
                e1, e2 = at1.epsilon, at2.epsilon

                # An explicit [ nonbond_params ] pair wins over the
                # combination rule: that is what the section is for, and a
                # coarse-grained field puts *every* pair there.
                pair = explicit.get(tuple(sorted((at1.name, at2.name))))
                if pair is not None:
                    sigma, epsilon = pair
                else:
                    if combrule == 2:       # Lorentz-Berthelot
                        sigma = (s1 + s2) * 0.5
                    elif combrule in (1, 3):
                        # 3: OPLS geometric. 1: GROMACS takes the geometric
                        # mean of c6 and of c12, which is exactly the
                        # geometric mean of sigma and of epsilon.
                        sigma = (s1 * s2) ** 0.5
                    else:
                        sigma = (s1 + s2) * 0.5
                    epsilon = (e1 * e2) ** 0.5

                if sigma < 1.0e-10:
                    continue

                # The LJ energy depends on where it is cut, so use the cutoff
                # the original run used when the .mdp said so.
                cutoff = model.vdw_cutoff if getattr(model, "vdw_cutoff", None) \
                    else sigma * s2c
                d1 = display_map.get(at1.name, at1.name)
                d2 = display_map.get(at2.name, at2.name)
                name = "{}-{}".format(d1, d2)

                uobj.put(name,            location + ".Name",           [ncount])
                uobj.put("Lennard_Jones", location + ".Potential_Type", [ncount])
                uobj.put(d1,              location + ".Site1_Name",     [ncount])
                uobj.put(d2,              location + ".Site2_Name",     [ncount])
                _put_with_unit_fallback(uobj, cutoff,        location + ".Cutoff",         [ncount], "[nm]")
                uobj.put(scale,         location + ".Scale_1_4_Pair", [ncount])
                _put_with_unit_fallback(uobj, sigma,         location + ".Lennard_Jones.sigma",
                         [ncount], "[nm]")
                _put_with_unit_fallback(uobj, epsilon,       location + ".Lennard_Jones.epsilon",
                         [ncount], "[kJ/mol]")
                ncount += 1

        uobj.write()
