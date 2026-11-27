#!/usr/bin/env python3
"""Convert protein chains in a PDB or mmCIF file to Foldit BiS transfer data.

The output can be pasted into the "Bands data" field of
transfer_conformation_bis.lua and restored in a Foldit puzzle.
The file coordinates are expressed in the right-handed local frame defined by
three C-alpha atoms; therefore absolute PDB coordinates are not required in
the target puzzle. Requires Biopython.
"""

from __future__ import annotations

import argparse
import math
import re
import sys
from dataclasses import dataclass, replace
from pathlib import Path

from Bio.Data.PDBData import protein_letters_3to1_extended
from Bio.PDB import MMCIFParser, PDBParser


VERSION = "1.1.0"
RHO_SHIFT = 0.001
BACKBONE = ("N", "CA", "C", "O")
LARGE_SIDECHAIN_ATOMS = 4

# Heavy-atom ordering used by Foldit. This is the same map used by
# Foldit Monitor/savefile_api.py for reading Foldit savefiles.
ATOM_MAP = {
    "ALA": "CB", "ARG": "CB CG CD NE CZ NH1 NH2",
    "ASN": "CB CG OD1 ND2", "ASP": "CB CG OD1 OD2",
    "CYS": "CB SG", "GLN": "CB CG CD OE1 NE2",
    "GLU": "CB CG CD OE1 OE2", "GLY": "",
    "HIS": "CB CG ND1 CD2 CE1 NE2", "ILE": "CB CG1 CG2 CD1",
    "LEU": "CB CG CD1 CD2", "LYS": "CB CG CD CE NZ",
    "MET": "CB CG SD CE", "PHE": "CB CG CD1 CD2 CE1 CE2 CZ",
    "PRO": "CB CG CD", "SER": "CB OG", "THR": "CB OG1 CG2",
    "TRP": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
    "TYR": "CB CG CD1 CD2 CE1 CE2 CZ OH", "VAL": "CB CG1 CG2",
}
CHI_COUNT = {
    "ALA": 0, "ARG": 4, "ASN": 2, "ASP": 2, "CYS": 1,
    "GLN": 3, "GLU": 3, "GLY": 0, "HIS": 2, "ILE": 2,
    "LEU": 2, "LYS": 4, "MET": 3, "PHE": 2, "PRO": 1,
    "SER": 1, "THR": 1, "TRP": 2, "TYR": 2, "VAL": 1,
}
Vec = tuple[float, float, float]


@dataclass(frozen=True)
class Residue:
    segment: int
    code: str
    name: str
    pdb_id: str
    atoms: dict[str, Vec]


def sub(a: Vec, b: Vec) -> Vec:
    return a[0] - b[0], a[1] - b[1], a[2] - b[2]


def dot(a: Vec, b: Vec) -> float:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def cross(a: Vec, b: Vec) -> Vec:
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def scale(a: Vec, factor: float) -> Vec:
    return a[0] * factor, a[1] * factor, a[2] * factor


def norm(a: Vec) -> float:
    return math.sqrt(dot(a, a))


def distance2(a: Vec, b: Vec) -> float:
    delta = sub(a, b)
    return dot(delta, delta)


def _protein_chains(path: Path, model_number: int):
    suffix = path.suffix.lower()
    if suffix in {".cif", ".mmcif"}:
        # Label chain IDs stay unambiguous even when several chains share an
        # author chain ID; the CLI prints these IDs when --chain is missing.
        parser = MMCIFParser(QUIET=True, auth_chains=False, auth_residues=False)
    elif suffix in {".pdb", ".ent"}:
        parser = PDBParser(QUIET=True)
    else:
        raise ValueError("input must be .pdb, .ent, .cif, or .mmcif")
    structure = parser.get_structure(path.stem, str(path))
    models = list(structure.get_models())
    if not 1 <= model_number <= len(models):
        raise ValueError(f"model {model_number} is unavailable; file has {len(models)} model(s)")
    chains = list(models[model_number - 1].get_chains())
    protein_chains = []
    for chain in chains:
        count = sum(
            "CA" in residue and residue.get_resname().upper() in protein_letters_3to1_extended
            for residue in chain.get_residues()
        )
        if count:
            protein_chains.append((chain, count))
    if not protein_chains:
        raise ValueError("no protein chain with C-alpha coordinates found")
    return protein_chains


def available_chains(path: Path, model_number: int = 1) -> list[tuple[str, int]]:
    """List protein chain IDs and observed C-alpha counts for the GUI."""
    return [(chain.id, count) for chain, count in _protein_chains(path, model_number)]


def read_chain(path: Path, chain_id: str | None, model_number: int) -> tuple[str, list[Residue]]:
    protein_chains = _protein_chains(path, model_number)
    if chain_id is None:
        if len(protein_chains) != 1:
            choices = ", ".join(f"{chain.id} ({count} CA)" for chain, count in protein_chains)
            raise ValueError(f"multiple protein chains; choose --chain from: {choices}")
        chosen = protein_chains[0][0]
    else:
        matches = [chain for chain, _ in protein_chains if chain.id == chain_id]
        if not matches:
            choices = ", ".join(chain.id for chain, _ in protein_chains)
            raise ValueError(f"chain {chain_id!r} not found; available protein chains: {choices}")
        chosen = matches[0]

    residues = _read_residues(chosen)
    if len(residues) < 3:
        raise ValueError("need at least three protein residues with C-alpha coordinates")
    return chosen.id, residues


def _read_residues(chain) -> list[Residue]:
    residues: list[Residue] = []
    for item in chain.get_residues():
        name = item.get_resname().upper()
        code = protein_letters_3to1_extended.get(name)
        if not code or "CA" not in item:
            continue
        atoms: dict[str, Vec] = {}
        for atom in item.get_atoms():
            xyz = tuple(float(v) for v in atom.get_coord())
            if all(math.isfinite(v) for v in xyz):
                atoms[atom.get_name().upper()] = xyz  # type: ignore[assignment]
        if "CA" not in atoms:
            continue
        residue_id = item.get_id()
        label = f"{residue_id[1]}{residue_id[2].strip()}"
        residues.append(Residue(len(residues) + 1, code, name, label, atoms))
    return residues


def read_model_chains(path: Path, model_number: int) -> dict[str, list[Residue]]:
    model = {}
    for chain, _ in _protein_chains(path, model_number):
        residues = _read_residues(chain)
        if residues:
            model[chain.id] = residues
    if not model:
        raise ValueError("no protein chain with finite C-alpha coordinates found")
    return model


def read_chains(path: Path, chain_ids: list[str],
                model_number: int = 1) -> tuple[list[Residue], set[int]]:
    return join_chains(read_model_chains(path, model_number), chain_ids)


def join_chains(model: dict[str, list[Residue]],
                chain_ids: list[str]) -> tuple[list[Residue], set[int]]:
    """Join chains in puzzle order, leaving one virtual gap at each chain break."""
    if not chain_ids or any(not item for item in chain_ids) or len(set(chain_ids)) != len(chain_ids):
        raise ValueError("chain list must contain distinct, nonempty IDs")
    residues: list[Residue] = []
    terminal_segments: set[int] = set()
    for chain_id in chain_ids:
        if chain_id not in model:
            choices = ", ".join(model)
            raise ValueError(f"chain {chain_id!r} not found; available protein chains: {choices}")
        chain_residues = model[chain_id]
        first_segment = residues[-1].segment + 2 if residues else 1
        adjusted = [replace(item, segment=first_segment + offset)
                    for offset, item in enumerate(chain_residues)]
        residues.extend(adjusted)
        terminal_segments.add(adjusted[-1].segment)
    if len(residues) < 3:
        raise ValueError("need at least three protein residues with C-alpha coordinates")
    return residues, terminal_segments


def sidechain_atoms(residue: Residue) -> list[tuple[int, str]]:
    names = ATOM_MAP.get(residue.name, "").split()
    return [(index, name) for index, name in enumerate(names, 5) if name in residue.atoms]


def sidechain_counts(residues: list[Residue]) -> tuple[int, int]:
    """Count residues with measurable sidechains and the subset with four or more heavy atoms."""
    sizes = [len(sidechain_atoms(residue)) for residue in residues]
    return sum(size > 0 for size in sizes), sum(size >= LARGE_SIDECHAIN_ATOMS for size in sizes)


def choose_frame(residues: list[Residue]) -> tuple[Residue, Residue, Residue, Vec, Vec, Vec]:
    # Match transfer_conformation_bis.lua: farthest CA pair O/X, followed by
    # the CA farthest from the O-X line. Ties keep the first sequence pair.
    o, x = max(
        ((a, b) for i, a in enumerate(residues) for b in residues[i + 1:]),
        key=lambda pair: distance2(pair[0].atoms["CA"], pair[1].atoms["CA"]),
    )
    origin = o.atoms["CA"]
    axis = sub(x.atoms["CA"], origin)
    length = norm(axis)
    if length <= 1e-6:
        raise ValueError("cannot find a non-zero O-X axis")
    ex = scale(axis, 1.0 / length)
    y = max(
        (candidate for candidate in residues if candidate not in (o, x)),
        key=lambda candidate: norm(cross(ex, sub(candidate.atoms["CA"], origin))),
    )
    y_vector = sub(y.atoms["CA"], origin)
    y_perp = sub(y_vector, scale(ex, dot(y_vector, ex)))
    height = norm(y_perp)
    if height <= 1e-4:
        raise ValueError("C-alpha frame is effectively collinear")
    ey = scale(y_perp, 1.0 / height)
    ez = cross(ex, ey)
    return o, x, y, ex, ey, ez


def choose_ca(residues: list[Residue], frame_ids: tuple[int, int, int], percent: int) -> list[Residue]:
    wanted = min(len(residues), max(min(3, len(residues)),
                                    math.floor(len(residues) * percent / 100 + 0.5)))
    if wanted == len(residues):
        return residues[:]
    by_segment = {residue.segment: residue for residue in residues}
    selected = [by_segment[index] for index in frame_ids]
    chosen = set(frame_ids)
    while len(selected) < wanted:
        next_residue = max(
            (item for item in residues if item.segment not in chosen),
            key=lambda item: min(distance2(item.atoms["CA"], prior.atoms["CA"])
                                 for prior in selected),
        )
        selected.append(next_residue)
        chosen.add(next_residue.segment)
    return sorted(selected, key=lambda item: item.segment)


def spherical(xyz: Vec) -> tuple[float, float, float]:
    x, y, z = xyz
    z += RHO_SHIFT
    rho = math.sqrt(x * x + y * y + z * z)
    if rho <= 1e-12:
        raise ValueError("point is too close to frame origin after rho shift")
    theta = math.acos(max(-1.0, min(1.0, z / rho)))
    phi = math.atan2(y, x) % (2.0 * math.pi)
    return rho, theta, phi


def format_phi(phi: float) -> str:
    """Serialize an equivalent in-range azimuth after decimal rounding."""
    period = 2.0 * math.pi
    value = phi % period
    text = f"{value:.12f}"
    # Rounding values just below 2π to 12 decimals can put them above the
    # strict upper bound checked by Foldit's band.Add API. Zero is equivalent.
    if float(text) >= period:
        return "0.000000000000"
    return text


def make_record(residue: Residue, atom_name: str, atom_index: int, kind: str,
                strength: float, frame_ids: tuple[int, int, int],
                frame_basis: tuple[Vec, Vec, Vec], origin: Vec) -> str:
    relative = sub(residue.atoms[atom_name], origin)
    rho, theta, phi = spherical(tuple(dot(relative, axis) for axis in frame_basis))
    phi_text = format_phi(phi)
    o, x, y = frame_ids
    return (
        f"{{t=space,k={kind},rb={residue.segment},re=0,ab={atom_index},ae=0,"
        f"s={strength:.6f},gl=0.000000,en=true,og={o},xs={x},ys={y},"
        f"rh={rho:.12f},th={theta:.12f},ph={phi_text},ao=2,ax=2,ay=2}}"
    )


def generate(residues: list[Residue], ca_percent: int, sidechain_percent: float | None,
             full_backbone: bool, backbone_strength: float,
             sidechain_strength: float,
             terminal_segments: set[int] | None = None) -> tuple[str, dict[str, object]]:
    o, x, y, ex, ey, ez = choose_frame(residues)
    frame_ids = o.segment, x.segment, y.segment
    basis = ex, ey, ez
    origin = o.atoms["CA"]
    selected = choose_ca(residues, frame_ids, ca_percent)
    terminal_segments = terminal_segments or {residues[-1].segment}
    records: list[str] = []
    missing_backbone = 0
    for residue in selected:
        records.append(make_record(residue, "CA", 2, "ca", backbone_strength,
                                   frame_ids, basis, origin))
    backbone_count = len(records)
    if full_backbone:
        for residue in selected:
            for atom_name, atom_index in (("N", 1), ("C", 3), ("O", 4)):
                if atom_name not in residue.atoms:
                    missing_backbone += 1
                    continue
                records.append(make_record(residue, atom_name, atom_index, "bb",
                                           backbone_strength, frame_ids, basis, origin))
                backbone_count += 1

    side_candidates = []
    for residue in residues:
        atoms = sidechain_atoms(residue)
        if atoms:
            side_candidates.append((residue, atoms))
    side_candidates.sort(key=lambda item: (-len(item[1]), -CHI_COUNT.get(item[0].name, 0),
                                           item[0].segment))
    side_total = len(side_candidates)
    if sidechain_percent is None:
        wanted = sum(len(atoms) >= LARGE_SIDECHAIN_ATOMS for _, atoms in side_candidates)
        sidechain_percent = 100.0 * wanted / side_total if side_total else 0.0
    else:
        if not 0 <= sidechain_percent <= 100:
            raise ValueError("sidechain percentage must be between 0 and 100")
        wanted = math.floor(side_total * sidechain_percent / 100 + 0.5)
        if sidechain_percent > 0 and side_total:
            wanted = max(1, wanted)

    for residue, atoms in side_candidates[:wanted]:
        # Foldit inserts a second backbone oxygen before the sidechain at the C-terminus.
        terminal_shift = int(residue.segment in terminal_segments)
        for atom_index, atom_name in atoms:
            records.append(make_record(residue, atom_name, atom_index + terminal_shift, "sc",
                                       sidechain_strength, frame_ids, basis, origin))
    sidechain_bands = len(records) - backbone_count

    count = len(residues)
    sequence = "".join(residue.code for residue in residues)
    indices = ".".join(str(residue.segment) for residue in residues)
    metadata = (
        f"|bis={{{{v=2,n={residues[-1].segment},pn={count},seq={sequence},idx={indices},"
        f"count={len(records)},ca={len(selected)},bb={backbone_count},sc={sidechain_bands},"
        f"bbp={ca_percent},scp={sidechain_percent:.8g},full={str(full_backbone).lower()},"
        f"exsel=false,selonly=false,o={o.segment},x={x.segment},y={y.segment},a=2,"
        f"tx=0.000000000000,ty=0.000000000000,tz={RHO_SHIFT:.12f}}}}}"
    )
    payload = "{" + ",".join(records) + "}" + metadata
    info: dict[str, object] = {
        "residues": count, "ca": len(selected), "backbone": backbone_count,
        "sidechain": sidechain_bands, "sidechain_residues": wanted,
        "sidechain_total": side_total, "missing_backbone": missing_backbone,
        "frame": frame_ids, "sequence": sequence,
    }
    return payload, info


def sidechain_coverage(value: str) -> float:
    number = float(value)
    if not 0 <= number <= 100:
        raise argparse.ArgumentTypeError("percent must be between 0 and 100")
    return number


def ca_percent(value: str) -> int:
    number = int(value)
    if not 1 <= number <= 100:
        raise argparse.ArgumentTypeError("C-alpha percent must be between 1 and 100")
    return number


def strength(value: str) -> float:
    number = float(value)
    if not math.isfinite(number) or not 0 <= number <= 10:
        raise argparse.ArgumentTypeError("strength must be between 0 and 10")
    return number


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="local .pdb/.ent/.cif/.mmcif file")
    parser.add_argument("--chain", help="PDB chain ID or mmCIF label chain ID")
    parser.add_argument("--chains", help="several chain IDs in Foldit sequence order, e.g. A,B,C")
    parser.add_argument("--model", type=int, default=1, help="1-based model number (default: 1)")
    parser.add_argument("--ca-percent", type=ca_percent, default=100,
                        help="percent of C-alpha residues to band (default: 100)")
    parser.add_argument("--sidechain-percent", type=sidechain_coverage,
                        help="percent of residues with an available sidechain to export, largest first "
                             "(default: all sidechains with at least four available heavy atoms)")
    parser.add_argument("--full-backbone", action="store_true",
                        help="also anchor N, C and O wherever coordinates exist")
    parser.add_argument("--backbone-strength", type=strength, default=3.0)
    parser.add_argument("--sidechain-strength", type=strength, default=0.6)
    parser.add_argument("-o", "--output", type=Path, help="output text file")
    parser.add_argument("--force", action="store_true", help="overwrite existing output")
    args = parser.parse_args()
    try:
        if not args.input.is_file():
            raise ValueError(f"input file not found: {args.input}")
        if args.chain and args.chains:
            raise ValueError("use either --chain or --chains, not both")
        requested = [value.strip() for value in args.chains.split(",")] if args.chains else None
        if requested and (any(not value for value in requested) or len(set(requested)) != len(requested)):
            raise ValueError("--chains must contain distinct, nonempty chain IDs")
        if requested:
            residues, terminal_segments = read_chains(args.input, requested, args.model)
            chain_id = "-".join(requested)
        else:
            chain_id, residues = read_chain(args.input, args.chain, args.model)
            terminal_segments = {residues[-1].segment}
        payload, info = generate(residues, args.ca_percent, args.sidechain_percent,
                                 args.full_backbone, args.backbone_strength,
                                 args.sidechain_strength, terminal_segments)
        safe_chain_id = re.sub(r"[^A-Za-z0-9_-]", "_", chain_id)
        output = args.output or args.input.with_name(f"{args.input.stem}_{safe_chain_id}_bis.txt")
        if output.exists() and not args.force:
            raise ValueError(f"output already exists: {output} (use --force to replace it)")
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(payload + "\n", encoding="utf-8")
        print(f"Wrote {output.resolve()}")
        print(f"Chain {chain_id}, model {args.model}: {info['residues']} residues, "
              f"{info['ca']} CA, {info['backbone']} backbone, "
              f"{info['sidechain']} sidechain bands from {info['sidechain_residues']}/"
              f"{info['sidechain_total']} sidechains; frame O/X/Y={info['frame']}")
        if info["missing_backbone"]:
            print(f"Skipped {info['missing_backbone']} missing N/C/O atom coordinates")
        print("Paste the file contents into Bands data in transfer_conformation_bis.lua "
              "and press Restore in the target puzzle.")
        return 0
    except (OSError, ValueError, KeyError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
