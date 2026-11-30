import re
from collections import defaultdict
from pathlib import Path

import numpy as np

from chimerax.atomic import AtomicStructure, next_chain_id
from chimerax.core.errors import CancelOperation, UserError
from chimerax.md_crds.util import determine_element_from_mass


_PARM_FIELDS = {
    "POINTERS", "ATOM_NAME", "ATOMIC_NUMBER", "MASS", "RESIDUE_LABEL",
    "RESIDUE_POINTER", "RESIDUE_CHAINID", "RESIDUE_NUMBER",
    "BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN",
}


def read_parm7(stream):
    fields = defaultdict(list)
    field = None
    for line in stream:
        if line.startswith("%FLAG "):
            flag = line.split()[1]
            field = flag if flag in _PARM_FIELDS else None
            width = None
        elif field and line.startswith("%FORMAT"):
            match = re.fullmatch(r"%FORMAT\(\s*\d+\s*[AIDEF](\d+)(?:\.\d+)?\s*\)",
                                 line.strip(), re.IGNORECASE)
            if not match or int(match[1]) <= 0:
                raise ValueError(f"Unsupported field format for {field}")
            width = int(match[1])
        elif field and not line.startswith("%"):
            if width is None:
                raise ValueError(f"Missing format for {field}")
            line = line.rstrip("\r\n")
            fields[field].extend(line[i:i + width].strip() for i in range(0, len(line), width))

    pointers = [int(value) for value in fields["POINTERS"]]
    natoms, nres = pointers[0], pointers[11]
    starts = [int(value) - 1 for value in fields["RESIDUE_POINTER"][:nres]]
    if (len(starts) != nres or not starts or starts[0] != 0
            or starts != sorted(set(starts)) or starts[-1] >= natoms):
        raise ValueError("Invalid PARM7 residue pointers")
    labels = fields["RESIDUE_LABEL"][:nres]
    chains = fields.get("RESIDUE_CHAINID", [""] * nres)[:nres]
    numbers = fields.get("RESIDUE_NUMBER", range(1, nres + 1))
    residues = [(label, chain, int(number), "")
                for label, chain, number in zip(labels, chains, numbers, strict=True)]
    names = fields["ATOM_NAME"][:natoms]
    masses = fields["MASS"][:natoms]
    elements = fields.get("ATOMIC_NUMBER", ["0"] * natoms)[:natoms]
    if len(names) != natoms or len(masses) != natoms or len(elements) != natoms:
        raise ValueError("Atom fields do not match the PARM7 atom count")
    atoms = [(name, int(element), mass) for name, element, mass
             in zip(names, elements, masses, strict=True)]
    bonds = []
    for flag in ("BONDS_INC_HYDROGEN", "BONDS_WITHOUT_HYDROGEN"):
        values = [int(value) for value in fields[flag] if value]
        for first, second, _ in zip(values[::3], values[1::3], values[2::3], strict=True):
            if min(first, second) < 0 or first % 3 or second % 3:
                raise ValueError(f"Invalid atom index in {flag}")
            bonds.append((first // 3, second // 3))
    return residues, starts, atoms, bonds, bool(pointers[27])


def psf_section(stream, section):
    for line in stream:
        fields = line.split()
        if len(fields) > 1 and fields[1].split(":")[0] == section:
            return int(fields[0])
    raise ValueError(f"Missing PSF {section} section")


def read_psf(stream):
    if not stream.readline().lstrip().startswith("PSF"):
        raise ValueError("Missing PSF signature")
    count = psf_section(stream, "!NATOM")
    residues, starts, atoms, indices = [], [], [], {}
    previous = None
    for index in range(count):
        atom_id, segment, resid, residue, atom, _, _, mass, *_ = next(stream).split()
        match = re.fullmatch(r"(-?\d+)([A-Za-z]?)", resid)
        if not match:
            raise ValueError(f"Invalid PSF residue ID {resid!r}")
        key = (segment, resid, residue)
        if key != previous:
            residues.append((residue, segment, int(match[1]), match[2]))
            starts.append(index)
            previous = key
        if atom_id in indices:
            raise ValueError(f"Duplicate PSF atom ID {atom_id}")
        indices[atom_id] = index
        atoms.append((atom, 0, mass))
    bond_count = psf_section(stream, "!NBOND")
    values = []
    while len(values) < 2 * bond_count:
        line = next(stream)
        values.extend(line.split())
    if len(values) != 2 * bond_count:
        raise ValueError("PSF bond count does not match the bond section")
    bonds = [(indices[first], indices[second])
             for first, second in zip(values[::2], values[1::2], strict=True)]
    return residues, starts, atoms, bonds, None


def read_ascii_frames(path, natoms, has_box, start, step, end):
    selected = []
    with open(path, encoding="ascii") as stream:
        next(stream, None)  # trajectory title
        for frame, first_line in enumerate(stream, 1):
            values = []
            line = first_line
            while True:
                line = line.rstrip("\r\n")
                if not line or len(line) % 8:
                    raise ValueError(f"Invalid fixed-width coordinates in frame {frame}")
                values.extend(float(line[i:i + 8]) for i in range(0, len(line), 8))
                if len(values) >= 3 * natoms:
                    break
                line = next(stream)
            if len(values) != 3 * natoms:
                raise ValueError(f"Wrong number of coordinates in frame {frame}")
            if has_box:
                box = next(stream).rstrip("\r\n")
                if len(box) != 24:
                    raise ValueError(f"Expected three box lengths in frame {frame}")
                tuple(float(box[i:i + 8]) for i in range(0, 24, 8))
            if frame >= start and (frame - start) % step == 0:
                selected.append(values)
            if frame == end:
                break
    return np.asarray(selected, dtype=np.float64).reshape(-1, natoms, 3)


def load_coordinates(session, model, path, has_box, start, step, end):
    with open(path, "rb") as stream:
        signature = stream.read(8)
    if signature.startswith((b"CDF", b"\x89HDF\r\n\x1a\n")):
        from netCDF4 import Dataset

        with Dataset(path) as dataset:
            coordinates = dataset.variables.get("coordinates")
            if coordinates is None or coordinates.ndim not in (2, 3):
                raise ValueError("Expected AMBER NetCDF coordinates")
            if coordinates.shape[-2:] != (model.num_atoms, 3):
                raise ValueError(f"Topology has {model.num_atoms} atoms, "
                                 f"coordinate file has shape {coordinates.shape}")
            if coordinates.ndim == 2:
                frames = coordinates[:][None, ...][start - 1:end:step]
            else:
                frames = coordinates[start - 1:end:step]
    elif Path(path).suffix.lower() in {".dcd", ".xtc", ".trr"}:
        from chimerax.md_crds.read_coords import read_coords

        count = read_coords(session, path, model, Path(path).suffix.lower()[1:],
                            start=start, step=step, end=end)
        if not count:
            raise ValueError("No frames in the requested range")
        return count
    else:
        if has_box is None:
            raise ValueError("For PSF with an ASCII trajectory, specify hasBox true or false")
        frames = read_ascii_frames(path, model.num_atoms, has_box, start, step, end)
    if not len(frames):
        raise ValueError("No frames in the requested range")
    if np.ma.is_masked(frames) or not np.isfinite(frames).all():
        raise ValueError("Coordinates contain missing or non-finite values")
    model.add_coordsets(np.ascontiguousarray(frames, dtype=np.float64), replace=True)
    return len(frames)


def open_topology(session, path, name, *, psf, coords=None, has_box=None,
                  start=1, step=1, end=None, slider=True):
    if end is not None and end < start:
        raise UserError("end must be greater than or equal to start")
    if coords is None:
        if not session.ui.is_gui or session.in_script:
            raise UserError("Specify the coordinate file with 'coords'")
        from Qt.QtWidgets import QFileDialog

        coords, _ = QFileDialog.getOpenFileName(
            caption="Choose coordinates for " + Path(path).name,
            directory=str(Path(path).parent),
        )
        if not coords:
            raise CancelOperation("No coordinate file selected")
    model = None
    try:
        with open(path, encoding="ascii") as stream:
            residues, starts, atoms, bonds, topology_box = (
                read_psf(stream) if psf else read_parm7(stream))
        natoms = len(atoms)
        if not natoms or any(min(a, b) < 0 or max(a, b) >= natoms or a == b for a, b in bonds):
            raise ValueError("Topology has no atoms or contains an invalid bond")
        model = AtomicStructure(session, name=name, break_triangle_waters=False)
        ends = starts[1:] + [natoms]
        for (label, chain, number, insertion), first, last in zip(residues, starts, ends, strict=True):
            residue = model.new_residue(label, chain, number, insertion)
            for index in range(first, last):
                atom_name, number, mass = atoms[index]
                element = number if number > 0 else determine_element_from_mass(float(mass))
                atom = model.new_atom(atom_name, element)
                residue.add_atom(atom)
                atom.serial_number = index + 1
                atom.coord = (0.0, 0.0, 0.0)
        model_atoms = list(model.atoms)
        for first, second in bonds:
            model.new_bond(model_atoms[first], model_atoms[second]).halfbond = True
        if not psf and not any(residue[1] for residue in residues):
            chain = "A"
            for group in model.bonded_groups():
                linked_residues = group.unique_residues
                if len(linked_residues) > 1:
                    for residue in linked_residues:
                        residue.chain_id = chain
                    chain = next_chain_id(chain)
        count = load_coordinates(session, model, coords,
                                 topology_box if has_box is None else has_box, start, step, end)
        model.active_coordset_id = model.coordset_ids[0]
    except (ValueError, OSError, IndexError, KeyError, StopIteration) as error:
        if model is not None:
            model.delete()
        detail = str(error) or "Unexpected end of file"
        raise UserError(f"{Path(path).name} with {Path(coords).name}: {detail}") from error
    except BaseException:
        if model is not None:
            model.delete()
        raise
    if slider and count > 1 and session.ui.is_gui:
        from chimerax.std_commands.coordset import coordset_slider

        coordset_slider(session, [model])
    return [model], f"Opened {natoms:,} atoms and {count:,} coordinate frames"
