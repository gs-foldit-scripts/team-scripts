#!/usr/bin/env python3
"""Prepare FBS2 data or BiS conformation bands from a protein structure.

The script accepts a local mmCIF file, an RCSB PDB ID, an RCSB structure
page, or a direct .cif/.cif.gz URL. The GUI also accepts local PDB files for
BiS export. Run without arguments for the graphical interface.
"""

from __future__ import annotations

import argparse
import gzip
import math
import re
import subprocess
import sys
import tempfile
import urllib.parse
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

from Bio.Data.PDBData import protein_letters_3to1_extended
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

import structure_to_bis as bis


VERSION = "2.2.0"
MAGIC = "FBS2"
SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_CACHE_DIR = SCRIPT_DIR / "cache"
DEFAULT_OUTPUT_DIR = SCRIPT_DIR / "generated"
RCSB_DOWNLOAD = "https://files.rcsb.org/download/{pdb_id}.cif"
PDB_ID_RE = re.compile(r"^[A-Za-z0-9]{4}$")
EXTENDED_PDB_ID_RE = re.compile(r"^pdb_[A-Za-z0-9]{8}$", re.IGNORECASE)
RESERVED = set("|/:;,\r\n")


@dataclass(frozen=True)
class ChainInfo:
    label_id: str
    auth_id: str
    entity_id: str
    description: str
    sequence: str
    ca_count: int
    model_count: int

    @property
    def display(self) -> str:
        name = self.description or "protein"
        return (
            f"label {self.label_id} / author {self.auth_id} — {name}; "
            f"{len(self.sequence)} aa, {self.ca_count} CA, {self.model_count} model(s)"
        )


@dataclass(frozen=True)
class ModelCoordinates:
    model_id: int
    coordinates: tuple[tuple[float, float, float] | None, ...]


@dataclass(frozen=True)
class PayloadData:
    structure_id: str
    label_chain_id: str
    auth_chain_id: str
    residue_count: int
    model_count: int
    sequence: str
    disulfides: tuple[tuple[int, int], ...]
    models: tuple[ModelCoordinates, ...]


@dataclass(frozen=True)
class LoadedSource:
    path: Path
    source_label: str
    cif_values: MMCIF2Dict
    chains: tuple[ChainInfo, ...]


def _as_list(value: object) -> list[str]:
    if value is None:
        return []
    if isinstance(value, list):
        return [str(item) for item in value]
    return [str(value)]


def _column(cif_values: MMCIF2Dict, name: str, length: int | None = None) -> list[str]:
    values = _as_list(cif_values.get(name))
    if length is not None and len(values) != length:
        raise ValueError(
            f"inconsistent mmCIF column {name}: expected {length} rows, got {len(values)}"
        )
    return values


def _clean_sequence(value: str) -> str:
    sequence = re.sub(r"\s+", "", value).upper()
    sequence = re.sub(r"\([^)]*\)", "X", sequence)
    if not sequence or not re.fullmatch(r"[A-Z]+", sequence):
        raise ValueError("polymer sequence is empty or is not a canonical one-letter sequence")
    return sequence


def _safe_field(value: str, label: str) -> str:
    text = str(value).strip()
    if not text or any(character in RESERVED for character in text):
        raise ValueError(f"{label} is empty or contains a reserved FBS2 delimiter: {value!r}")
    return text


def _structure_id(cif_values: MMCIF2Dict, cif_path: Path) -> str:
    entries = _as_list(cif_values.get("_entry.id"))
    value = entries[0] if entries and entries[0] not in {"?", ".", ""} else cif_path.stem
    return _safe_field(value.upper(), "structure ID")


def _entity_poly_seq_sequences(cif_values: MMCIF2Dict) -> dict[str, str]:
    """Rebuild protein sequences from the residue-wise mmCIF sequence table."""
    entity_ids = _as_list(cif_values.get("_entity_poly_seq.entity_id"))
    if not entity_ids:
        return {}

    row_count = len(entity_ids)
    numbers = _column(cif_values, "_entity_poly_seq.num", row_count)
    monomer_ids = _column(cif_values, "_entity_poly_seq.mon_id", row_count)
    residues_by_entity: dict[str, dict[int, set[str]]] = {}
    for entity_id, number, monomer_id in zip(entity_ids, numbers, monomer_ids):
        try:
            position = int(number)
        except ValueError as error:
            raise ValueError(
                "mmCIF _entity_poly_seq.num contains a non-integer residue number"
            ) from error
        monomer = monomer_id.upper()
        residue = protein_letters_3to1_extended.get(monomer)
        if residue is None:
            residue = {"SEC": "U", "PYL": "O"}.get(monomer, "X")
        residues_by_entity.setdefault(entity_id, {}).setdefault(position, set()).add(residue)

    # Microheterogeneous positions can have multiple monomers; mark those as unknown.
    return {
        entity_id: "".join(
            next(iter(alternatives)) if len(alternatives) == 1 else "X"
            for _, alternatives in sorted(positions.items())
        )
        for entity_id, positions in residues_by_entity.items()
    }


def _entity_sequences(cif_values: MMCIF2Dict) -> dict[str, str]:
    entity_ids = _column(cif_values, "_entity_poly.entity_id")
    polymer_types = _column(cif_values, "_entity_poly.type", len(entity_ids))
    sequences = _as_list(cif_values.get("_entity_poly.pdbx_seq_one_letter_code_can"))
    if not sequences:
        sequences = _as_list(cif_values.get("_entity_poly.pdbx_seq_one_letter_code"))

    monomer_sequences: dict[str, str] | None = None
    result: dict[str, str] = {}
    for index, (entity_id, polymer_type) in enumerate(zip(entity_ids, polymer_types)):
        if polymer_type.lower().startswith("polypeptide"):
            sequence = None
            if index < len(sequences):
                try:
                    sequence = _clean_sequence(sequences[index])
                except ValueError:
                    pass
            if sequence is None:
                if monomer_sequences is None:
                    monomer_sequences = _entity_poly_seq_sequences(cif_values)
                sequence = monomer_sequences.get(entity_id)
            if not sequence:
                raise ValueError(
                    "mmCIF protein sequence is unavailable: expected a one-letter "
                    "_entity_poly sequence or residue-wise _entity_poly_seq columns"
                )
            result[entity_id] = sequence
    return result


def _entity_descriptions(cif_values: MMCIF2Dict) -> dict[str, str]:
    ids = _as_list(cif_values.get("_entity.id"))
    descriptions = _as_list(cif_values.get("_entity.pdbx_description"))
    if not ids or len(ids) != len(descriptions):
        return {}
    return {
        entity_id: " ".join(description.split())
        for entity_id, description in zip(ids, descriptions)
        if description not in {"?", "."}
    }


def discover_chains(cif_values: MMCIF2Dict) -> tuple[ChainInfo, ...]:
    sequences = _entity_sequences(cif_values)
    descriptions = _entity_descriptions(cif_values)
    asym_ids = _column(cif_values, "_struct_asym.id")
    asym_entities = _column(cif_values, "_struct_asym.entity_id", len(asym_ids))

    atom_label_chains = _column(cif_values, "_atom_site.label_asym_id")
    atom_auth_chains = _as_list(cif_values.get("_atom_site.auth_asym_id"))
    if not atom_auth_chains:
        atom_auth_chains = list(atom_label_chains)
    if len(atom_auth_chains) != len(atom_label_chains):
        raise ValueError("inconsistent _atom_site.auth_asym_id column")
    atom_names = _column(cif_values, "_atom_site.label_atom_id", len(atom_label_chains))
    atom_seq_ids = _column(cif_values, "_atom_site.label_seq_id", len(atom_label_chains))
    model_numbers = _as_list(cif_values.get("_atom_site.pdbx_PDB_model_num"))
    if not model_numbers:
        model_numbers = ["1"] * len(atom_label_chains)
    if len(model_numbers) != len(atom_label_chains):
        raise ValueError("inconsistent _atom_site.pdbx_PDB_model_num column")

    auth_by_label: dict[str, str] = {}
    ca_ids_by_label: dict[str, set[int]] = {}
    models_by_label: dict[str, set[str]] = {}
    for label_id, auth_id, atom_name, seq_id, model_number in zip(
        atom_label_chains, atom_auth_chains, atom_names, atom_seq_ids, model_numbers
    ):
        if label_id not in auth_by_label and auth_id not in {"?", ".", ""}:
            auth_by_label[label_id] = auth_id
        if atom_name.upper() != "CA" or seq_id in {"?", "."}:
            continue
        try:
            residue_id = int(seq_id)
        except ValueError:
            continue
        ca_ids_by_label.setdefault(label_id, set()).add(residue_id)
        models_by_label.setdefault(label_id, set()).add(model_number)

    chains: list[ChainInfo] = []
    for label_id, entity_id in zip(asym_ids, asym_entities):
        sequence = sequences.get(entity_id)
        if sequence is None or label_id not in ca_ids_by_label:
            continue
        auth_id = auth_by_label.get(label_id, label_id)
        chains.append(
            ChainInfo(
                label_id=_safe_field(label_id, "label chain ID"),
                auth_id=_safe_field(auth_id, "author chain ID"),
                entity_id=entity_id,
                description=descriptions.get(entity_id, ""),
                sequence=sequence,
                ca_count=len(ca_ids_by_label.get(label_id, set())),
                model_count=len(models_by_label.get(label_id, set())),
            )
        )
    if not chains:
        raise ValueError("mmCIF contains no protein polymer chain with CA coordinates")
    return tuple(chains)


def _normalise_pdb_id(value: str) -> str | None:
    text = value.strip()
    if PDB_ID_RE.fullmatch(text) or EXTENDED_PDB_ID_RE.fullmatch(text):
        return text.upper()
    return None


def _id_from_rcsb_url(url: str) -> str | None:
    parsed = urllib.parse.urlparse(url)
    if parsed.scheme not in {"http", "https"}:
        return None
    match = re.search(r"/structure/([^/?#]+)", parsed.path, re.IGNORECASE)
    return _normalise_pdb_id(urllib.parse.unquote(match.group(1))) if match else None


def _download(url: str) -> bytes:
    request = urllib.request.Request(
        url,
        headers={"User-Agent": f"FolditBandData/{VERSION} (+https://www.rcsb.org/)"},
    )
    try:
        with urllib.request.urlopen(request, timeout=45) as response:
            return response.read()
    except Exception as error:
        raise RuntimeError(f"download failed for {url}: {error}") from error


def _atomic_write(path: Path, content: bytes) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        dir=path.parent, prefix=path.name, suffix=".tmp", delete=False
    ) as file:
        temporary = Path(file.name)
        file.write(content)
    temporary.replace(path)


def resolve_source(
    source: str,
    cache_dir: Path = DEFAULT_CACHE_DIR,
    refresh: bool = False,
) -> tuple[Path, str]:
    text = source.strip().strip('"')
    if not text:
        raise ValueError("RCSB URL, PDB ID, or local mmCIF path is required")

    local = Path(text).expanduser()
    if local.is_file():
        if local.suffix.lower() == ".gz":
            target = cache_dir / f"{local.stem}.cif"
            if refresh or not target.is_file():
                try:
                    content = gzip.decompress(local.read_bytes())
                except OSError as error:
                    raise ValueError(f"cannot decompress {local}: {error}") from error
                _atomic_write(target, content)
            return target.resolve(), str(local.resolve())
        return local.resolve(), str(local.resolve())

    pdb_id = _normalise_pdb_id(text)
    if pdb_id:
        url = RCSB_DOWNLOAD.format(pdb_id=pdb_id)
        target = cache_dir / f"{pdb_id.lower()}.cif"
    else:
        rcsb_id = _id_from_rcsb_url(text)
        if rcsb_id:
            url = RCSB_DOWNLOAD.format(pdb_id=rcsb_id)
            target = cache_dir / f"{rcsb_id.lower()}.cif"
        else:
            parsed = urllib.parse.urlparse(text)
            if parsed.scheme not in {"http", "https"}:
                raise ValueError(f"not a file, PDB ID, or supported URL: {source}")
            filename = Path(urllib.parse.unquote(parsed.path)).name or "download.cif"
            if not (
                filename.lower().endswith(".cif")
                or filename.lower().endswith(".cif.gz")
            ):
                raise ValueError("direct URL must end in .cif or .cif.gz")
            base_name = filename[:-3] if filename.lower().endswith(".gz") else filename
            target = cache_dir / base_name
            url = text

    if refresh or not target.is_file():
        content = _download(url)
        if url.lower().split("?", 1)[0].endswith(".gz") or content[:2] == b"\x1f\x8b":
            try:
                content = gzip.decompress(content)
            except OSError as error:
                raise RuntimeError(f"downloaded gzip data is invalid: {error}") from error
        _atomic_write(target, content)
    return target.resolve(), url


def load_source(
    source: str,
    cache_dir: Path = DEFAULT_CACHE_DIR,
    refresh: bool = False,
) -> LoadedSource:
    path, source_label = resolve_source(source, cache_dir, refresh)
    try:
        cif_values = MMCIF2Dict(str(path))
    except Exception as error:
        raise ValueError(f"cannot parse mmCIF {path}: {error}") from error
    return LoadedSource(path, source_label, cif_values, discover_chains(cif_values))


def choose_chain(chains: Sequence[ChainInfo], requested: str | None) -> ChainInfo:
    if requested:
        exact_label = [chain for chain in chains if chain.label_id == requested]
        if len(exact_label) == 1:
            return exact_label[0]
        exact_auth = [chain for chain in chains if chain.auth_id == requested]
        if len(exact_auth) == 1:
            return exact_auth[0]
        if len(exact_auth) > 1:
            labels = ", ".join(chain.label_id for chain in exact_auth)
            raise ValueError(
                f"author chain {requested!r} is ambiguous; use a label chain ID: {labels}"
            )
        raise ValueError(f"protein chain {requested!r} was not found")
    if len(chains) == 1:
        return chains[0]
    raise ValueError("multiple protein chains are present; choose one with --chain")


def _coordinates(
    cif_values: MMCIF2Dict, chain: ChainInfo
) -> tuple[ModelCoordinates, ...]:
    label_chains = _column(cif_values, "_atom_site.label_asym_id")
    row_count = len(label_chains)
    atom_names = _column(cif_values, "_atom_site.label_atom_id", row_count)
    seq_ids = _column(cif_values, "_atom_site.label_seq_id", row_count)
    model_numbers = _as_list(cif_values.get("_atom_site.pdbx_PDB_model_num")) or ["1"] * row_count
    if len(model_numbers) != row_count:
        raise ValueError("inconsistent _atom_site.pdbx_PDB_model_num column")
    xs = _column(cif_values, "_atom_site.Cartn_x", row_count)
    ys = _column(cif_values, "_atom_site.Cartn_y", row_count)
    zs = _column(cif_values, "_atom_site.Cartn_z", row_count)
    alt_ids = _as_list(cif_values.get("_atom_site.label_alt_id")) or ["."] * row_count
    occupancies = _as_list(cif_values.get("_atom_site.occupancy")) or ["1"] * row_count
    if len(alt_ids) != row_count or len(occupancies) != row_count:
        raise ValueError("inconsistent alternate-location or occupancy columns")

    model_order: list[str] = []
    points: dict[str, dict[int, tuple[tuple[int, float], tuple[float, float, float]]]] = {}
    for label_id, atom_name, seq_id, model_number, x, y, z, alt_id, occupancy in zip(
        label_chains,
        atom_names,
        seq_ids,
        model_numbers,
        xs,
        ys,
        zs,
        alt_ids,
        occupancies,
    ):
        if (
            label_id != chain.label_id
            or atom_name.upper() != "CA"
            or seq_id in {"?", "."}
        ):
            continue
        try:
            residue_id = int(seq_id)
            xyz = (float(x), float(y), float(z))
            occupancy_value = float(occupancy) if occupancy not in {"?", "."} else 0.0
        except ValueError:
            continue
        if residue_id < 1 or residue_id > len(chain.sequence):
            continue
        if model_number not in points:
            points[model_number] = {}
            model_order.append(model_number)
        preference = (1 if alt_id in {".", "?", "A"} else 0, occupancy_value)
        previous = points[model_number].get(residue_id)
        if previous is None or preference > previous[0]:
            points[model_number][residue_id] = (preference, xyz)

    models: list[ModelCoordinates] = []
    for model_number in model_order:
        coordinates = tuple(
            points[model_number].get(residue_id, ((0, 0.0), None))[1]
            for residue_id in range(1, len(chain.sequence) + 1)
        )
        if sum(point is not None for point in coordinates) < 2:
            continue
        models.append(ModelCoordinates(len(models) + 1, coordinates))
    if not models:
        raise ValueError(f"chain {chain.label_id!r} has no usable CA coordinate model")
    return tuple(models)


def _parse_disulfides(
    cif_values: MMCIF2Dict, chain: ChainInfo
) -> tuple[tuple[int, int], ...]:
    types = _as_list(cif_values.get("_struct_conn.conn_type_id"))
    if not types:
        return ()
    chain_a = _column(cif_values, "_struct_conn.ptnr1_label_asym_id", len(types))
    chain_b = _column(cif_values, "_struct_conn.ptnr2_label_asym_id", len(types))
    seq_a = _column(cif_values, "_struct_conn.ptnr1_label_seq_id", len(types))
    seq_b = _column(cif_values, "_struct_conn.ptnr2_label_seq_id", len(types))
    atom_a = _as_list(cif_values.get("_struct_conn.ptnr1_label_atom_id")) or ["SG"] * len(types)
    atom_b = _as_list(cif_values.get("_struct_conn.ptnr2_label_atom_id")) or ["SG"] * len(types)
    if len(atom_a) != len(types) or len(atom_b) != len(types):
        raise ValueError("inconsistent _struct_conn atom columns")

    pairs: set[tuple[int, int]] = set()
    for connection_type, ca, cb, sa, sb, aa, ab in zip(
        types, chain_a, chain_b, seq_a, seq_b, atom_a, atom_b
    ):
        if (
            connection_type.lower() != "disulf"
            or ca != chain.label_id
            or cb != chain.label_id
            or aa.upper() != "SG"
            or ab.upper() != "SG"
        ):
            continue
        try:
            a, b = int(sa), int(sb)
        except ValueError:
            continue
        if a > b:
            a, b = b, a
        if (
            1 <= a < b <= len(chain.sequence)
            and chain.sequence[a - 1] == "C"
            and chain.sequence[b - 1] == "C"
        ):
            pairs.add((a, b))
    return tuple(sorted(pairs))


def build_payload_data(loaded: LoadedSource, chain: ChainInfo) -> PayloadData:
    models = _coordinates(loaded.cif_values, chain)
    return PayloadData(
        structure_id=_structure_id(loaded.cif_values, loaded.path),
        label_chain_id=chain.label_id,
        auth_chain_id=chain.auth_id,
        residue_count=len(chain.sequence),
        model_count=len(models),
        sequence=chain.sequence,
        disulfides=_parse_disulfides(loaded.cif_values, chain),
        models=models,
    )


def _quantize(value: float) -> int:
    if value >= 0:
        return int(math.floor(value * 100.0 + 0.5))
    return int(math.ceil(value * 100.0 - 0.5))


def encode_payload(data: PayloadData) -> str:
    disulfides = ";".join(f"{a},{b}" for a, b in data.disulfides)
    model_chunks: list[str] = []
    for model in data.models:
        coordinate_chunks = []
        for point in model.coordinates:
            if point is None:
                coordinate_chunks.append(".")
            else:
                coordinate_chunks.append(",".join(str(_quantize(value)) for value in point))
        model_chunks.append(f"{model.model_id}:{';'.join(coordinate_chunks)}")
    return "|".join(
        (
            MAGIC,
            data.structure_id,
            data.label_chain_id,
            data.auth_chain_id,
            str(data.residue_count),
            str(data.model_count),
            data.sequence,
            disulfides,
            "/".join(model_chunks),
        )
    )


def decode_payload(payload: str) -> PayloadData:
    """Decode FBS2 for generator-side round-trip validation."""
    fields = payload.strip().split("|")
    if len(fields) != 9 or fields[0] != MAGIC:
        raise ValueError("invalid FBS2 payload header")
    residue_count, model_count = int(fields[4]), int(fields[5])
    disulfides: list[tuple[int, int]] = []
    if fields[7]:
        for record in fields[7].split(";"):
            a, b = record.split(",")
            disulfides.append((int(a), int(b)))

    models: list[ModelCoordinates] = []
    if fields[8]:
        for model_record in fields[8].split("/"):
            model_id_text, coordinates_text = model_record.split(":", 1)
            coordinates: list[tuple[float, float, float] | None] = []
            for record in coordinates_text.split(";"):
                if record == ".":
                    coordinates.append(None)
                else:
                    x, y, z = record.split(",")
                    coordinates.append((int(x) / 100.0, int(y) / 100.0, int(z) / 100.0))
            if len(coordinates) != residue_count:
                raise ValueError("FBS2 coordinate count does not match residue count")
            models.append(ModelCoordinates(int(model_id_text), tuple(coordinates)))
    if len(models) != model_count:
        raise ValueError("FBS2 model count is inconsistent")
    return PayloadData(
        structure_id=fields[1],
        label_chain_id=fields[2],
        auth_chain_id=fields[3],
        residue_count=residue_count,
        model_count=model_count,
        sequence=fields[6],
        disulfides=tuple(disulfides),
        models=tuple(models),
    )


def default_output_path(data: PayloadData, output_dir: Path = DEFAULT_OUTPUT_DIR) -> Path:
    safe_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", data.structure_id.lower())
    safe_chain = re.sub(r"[^A-Za-z0-9_.-]+", "_", data.label_chain_id)
    return output_dir / f"{safe_id}_{safe_chain}_foldit_band_data.txt"


def write_payload(data: PayloadData, path: Path | None = None) -> tuple[str, Path]:
    payload = encode_payload(data)
    decoded = decode_payload(payload)
    if encode_payload(decoded) != payload:
        raise RuntimeError("internal FBS2 round-trip validation failed")
    output = (path or default_output_path(data)).expanduser().resolve()
    _atomic_write(output, (payload + "\n").encode("utf-8"))
    return payload, output


def copy_to_clipboard(text: str) -> bool:
    try:
        import tkinter as tk

        root = tk.Tk()
        root.withdraw()
        root.clipboard_clear()
        root.clipboard_append(text)
        root.update()
        root.destroy()
        return True
    except Exception:
        if sys.platform == "win32":
            try:
                subprocess.run(["clip.exe"], input=text, text=True, check=True)
                return True
            except Exception:
                pass
    return False


def _cli_chain(loaded: LoadedSource, requested: str | None) -> ChainInfo:
    if requested or len(loaded.chains) == 1:
        return choose_chain(loaded.chains, requested)
    if not sys.stdin.isatty():
        raise ValueError("multiple protein chains are present; choose one with --chain")
    print("Protein chains:", file=sys.stderr)
    for index, chain in enumerate(loaded.chains, start=1):
        print(f"  {index}. {chain.display}", file=sys.stderr)
    try:
        answer = input("Select chain number: ").strip()
    except EOFError as error:
        raise ValueError("multiple protein chains are present; choose one with --chain") from error
    try:
        return loaded.chains[int(answer) - 1]
    except (ValueError, IndexError) as error:
        raise ValueError("invalid chain selection") from error


def run_gui(initial_source: str = "") -> int:
    try:
        import tkinter as tk
        from tkinter import filedialog, messagebox, ttk
    except ImportError as error:
        raise RuntimeError("Tkinter is unavailable; pass a source on the command line") from error

    root = tk.Tk()
    root.title(f"Foldit Band Data {VERSION}")
    root.geometry("1040x780")
    root.minsize(820, 600)

    source_var = tk.StringVar(value=initial_source)
    mode_var = tk.StringVar(value="FBS2 coordinate data")
    chain_var = tk.StringVar()
    bis_preview_var = tk.StringVar(value="Load a structure to see the combined sequence order.")
    bis_model_var = tk.StringVar(value="1")
    bis_auto_coverage = ""
    bis_side_var = tk.StringVar(value=bis_auto_coverage)
    bis_full_var = tk.BooleanVar(value=False)
    status_var = tk.StringVar(value="Paste an RCSB link or PDB ID, then click Load.")
    state: dict[str, object] = {
        "loaded": None,
        "loaded_source": "",
        "loaded_mode": "",
        "loaded_model": None,
        "chains": (),
        "chain_ids": (),
        "available_bis_chains": (),
        "selected_bis_chain_ids": [],
        "bis_model_chains": {},
        "payload": "",
    }

    outer = ttk.Frame(root, padding=12)
    outer.pack(fill="both", expand=True)
    outer.columnconfigure(1, weight=1)
    outer.rowconfigure(6, weight=1)

    source_label = ttk.Label(outer, text="RCSB URL, PDB ID, or local mmCIF:")
    source_label.grid(
        row=0, column=0, sticky="w"
    )
    source_entry = ttk.Entry(outer, textvariable=source_var)
    source_entry.grid(row=0, column=1, sticky="ew", padx=8)

    def browse() -> None:
        selected = filedialog.askopenfilename(
            title="Select protein structure",
            filetypes=(
                ("Protein structure", "*.cif *.mmcif *.cif.gz *.mmcif.gz *.pdb *.ent"),
                ("All files", "*.*"),
            ),
        )
        if selected:
            source_var.set(selected)
            if Path(selected).suffix.lower() in {".pdb", ".ent"}:
                mode_var.set("BiS conformation bands")
                mode_changed()

    ttk.Button(outer, text="Browse…", command=browse).grid(row=0, column=2)
    ttk.Label(outer, text="Output mode:").grid(row=1, column=0, sticky="w", pady=(10, 0))
    mode_box = ttk.Combobox(
        outer, textvariable=mode_var, state="readonly",
        values=("FBS2 coordinate data", "BiS conformation bands"),
    )
    mode_box.grid(row=1, column=1, columnspan=2, sticky="ew", padx=(8, 0), pady=(10, 0))
    chain_label = ttk.Label(outer, text="Protein chain:")
    chain_label.grid(
        row=2, column=0, sticky="w", pady=(10, 0)
    )
    chain_box = ttk.Combobox(outer, textvariable=chain_var, state="readonly")
    chain_box.grid(
        row=2, column=1, columnspan=2, sticky="ew", padx=(8, 0), pady=(10, 0)
    )

    bis_options = ttk.LabelFrame(outer, text="BiS chain order and options", padding=8)
    bis_options.grid(row=3, column=0, columnspan=3, sticky="ew", pady=(10, 0))
    bis_options.columnconfigure(0, weight=1)
    bis_options.columnconfigure(2, weight=1)
    ttk.Label(
        bis_options,
        text=(
            "Select the chains to combine. Arrange them in the same order as the "
            "residues in the Foldit puzzle; chain breaks are preserved."
        ),
        wraplength=900,
    ).grid(row=0, column=0, columnspan=3, sticky="w")

    available_frame = ttk.LabelFrame(bis_options, text="Available chains")
    available_frame.grid(row=1, column=0, sticky="nsew", pady=(8, 0))
    available_frame.columnconfigure(0, weight=1)
    available_frame.rowconfigure(0, weight=1)
    available_listbox = tk.Listbox(
        available_frame, height=5, width=25, selectmode=tk.EXTENDED, exportselection=False
    )
    available_listbox.grid(row=0, column=0, sticky="nsew")
    available_scroll = ttk.Scrollbar(
        available_frame, orient="vertical", command=available_listbox.yview
    )
    available_scroll.grid(row=0, column=1, sticky="ns")
    available_listbox.configure(yscrollcommand=available_scroll.set)

    chain_actions = ttk.Frame(bis_options, padding=(8, 18, 8, 0))
    chain_actions.grid(row=1, column=1, sticky="ns")
    selected_frame = ttk.LabelFrame(bis_options, text="Selected chains — Foldit sequence order")
    selected_frame.grid(row=1, column=2, sticky="nsew", pady=(8, 0))
    selected_frame.columnconfigure(0, weight=1)
    selected_frame.rowconfigure(0, weight=1)
    selected_listbox = tk.Listbox(
        selected_frame, height=5, width=34, selectmode=tk.EXTENDED, exportselection=False
    )
    selected_listbox.grid(row=0, column=0, sticky="nsew")
    selected_scroll = ttk.Scrollbar(
        selected_frame, orient="vertical", command=selected_listbox.yview
    )
    selected_scroll.grid(row=0, column=1, sticky="ns")
    selected_listbox.configure(yscrollcommand=selected_scroll.set)

    ttk.Button(chain_actions, text="Add selected →", command=lambda: add_bis_chains()).pack(
        fill="x", pady=2
    )
    ttk.Button(chain_actions, text="← Remove", command=lambda: remove_bis_chains()).pack(
        fill="x", pady=2
    )
    ttk.Separator(chain_actions).pack(fill="x", pady=5)
    ttk.Button(chain_actions, text="↑ Move up", command=lambda: move_bis_chain(-1)).pack(
        fill="x", pady=2
    )
    ttk.Button(chain_actions, text="↓ Move down", command=lambda: move_bis_chain(1)).pack(
        fill="x", pady=2
    )
    ttk.Separator(chain_actions).pack(fill="x", pady=5)
    ttk.Button(chain_actions, text="All in file order", command=lambda: select_all_bis_chains()).pack(
        fill="x", pady=2
    )
    ttk.Button(chain_actions, text="Clear", command=lambda: clear_bis_chains()).pack(
        fill="x", pady=2
    )

    ttk.Label(
        bis_options, textvariable=bis_preview_var, wraplength=900, justify="left"
    ).grid(row=2, column=0, columnspan=3, sticky="w", pady=(8, 0))

    bis_settings = ttk.Frame(bis_options)
    bis_settings.grid(row=3, column=0, columnspan=3, sticky="ew", pady=(8, 0))
    ttk.Label(bis_settings, text="Model:").grid(row=0, column=0, sticky="w")
    ttk.Spinbox(bis_settings, from_=1, to=100, textvariable=bis_model_var, width=6).grid(
        row=0, column=1, sticky="w", padx=(8, 16)
    )
    ttk.Label(bis_settings, text="Sidechains to export (%):").grid(row=0, column=2, sticky="w")
    ttk.Spinbox(bis_settings, from_=0, to=100, textvariable=bis_side_var, width=10).grid(
        row=0, column=3, sticky="w", padx=(8, 0)
    )
    ttk.Checkbutton(bis_settings, text="Also band N/C/O", variable=bis_full_var).grid(
        row=0, column=4, sticky="w", padx=(16, 0)
    )
    bis_options.grid_remove()

    output = tk.Text(outer, wrap="none", height=20, undo=False)
    output.grid(row=6, column=0, columnspan=3, sticky="nsew", pady=(12, 0))
    scroll_y = ttk.Scrollbar(outer, orient="vertical", command=output.yview)
    scroll_y.grid(row=6, column=3, sticky="ns", pady=(12, 0))
    output.configure(yscrollcommand=scroll_y.set)
    scroll_x = ttk.Scrollbar(outer, orient="horizontal", command=output.xview)
    scroll_x.grid(row=7, column=0, columnspan=3, sticky="ew")
    output.configure(xscrollcommand=scroll_x.set)

    def refresh_bis_chain_lists() -> None:
        nonlocal bis_auto_coverage
        available = tuple(state.get("available_bis_chains") or ())
        selected = list(state.get("selected_bis_chain_ids") or ())
        counts = {chain_id: count for chain_id, count in available}

        available_listbox.delete(0, tk.END)
        for chain_id, count in available:
            available_listbox.insert(tk.END, f"{chain_id} — {count} aa")

        selected_listbox.delete(0, tk.END)
        for chain_id in selected:
            selected_listbox.insert(tk.END, f"{chain_id} — {counts.get(chain_id, 0)} aa")

        if not selected:
            bis_preview_var.set(
                "No chains selected. Add at least one chain to build the BiS data."
            )
            return

        ranges = []
        next_position = 1
        for chain_id in selected:
            count = counts.get(chain_id, 0)
            if count < 1:
                continue
            last_position = next_position + count - 1
            ranges.append(f"{chain_id} {next_position}–{last_position}")
            next_position = last_position + 1
        model = state["bis_model_chains"]
        sidechain_total, sidechain_large = bis.sidechain_counts(
            [residue for chain_id in selected for residue in model[chain_id]]
        )
        coverage = 100.0 * sidechain_large / sidechain_total if sidechain_total else 0.0
        suggested = f"{coverage:.8g}"
        if bis_side_var.get().strip() in ("", bis_auto_coverage):
            bis_side_var.set(suggested)
        bis_auto_coverage = suggested
        bis_preview_var.set(
            "Foldit sequence preview: " + "  →  ".join(ranges)
            + f"    Total: {next_position - 1} aa. Chain breaks are preserved."
            + f"\nDefault: {sidechain_large}/{sidechain_total} sidechains ({suggested}%), all Cα."
        )

    def add_bis_chains() -> None:
        available = tuple(state.get("available_bis_chains") or ())
        selected = list(state.get("selected_bis_chain_ids") or ())
        included = set(selected)
        for index in available_listbox.curselection():
            chain_id = available[index][0]
            if chain_id not in included:
                selected.append(chain_id)
                included.add(chain_id)
        state["selected_bis_chain_ids"] = selected
        refresh_bis_chain_lists()

    def remove_bis_chains() -> None:
        selected = list(state.get("selected_bis_chain_ids") or ())
        remove = set(selected_listbox.curselection())
        state["selected_bis_chain_ids"] = [
            chain_id for index, chain_id in enumerate(selected) if index not in remove
        ]
        refresh_bis_chain_lists()

    def move_bis_chain(direction: int) -> None:
        selected = list(state.get("selected_bis_chain_ids") or ())
        positions = list(selected_listbox.curselection())
        if not positions:
            return
        selected_positions = set(positions)
        if direction < 0:
            for index in positions:
                if index > 0 and index - 1 not in selected_positions:
                    selected[index - 1], selected[index] = selected[index], selected[index - 1]
                    selected_positions.remove(index)
                    selected_positions.add(index - 1)
        else:
            for index in reversed(positions):
                if index + 1 < len(selected) and index + 1 not in selected_positions:
                    selected[index], selected[index + 1] = selected[index + 1], selected[index]
                    selected_positions.remove(index)
                    selected_positions.add(index + 1)
        state["selected_bis_chain_ids"] = selected
        refresh_bis_chain_lists()
        for index in sorted(selected_positions):
            selected_listbox.selection_set(index)
        selected_listbox.activate(min(selected_positions))

    def select_all_bis_chains() -> None:
        available = tuple(state.get("available_bis_chains") or ())
        state["selected_bis_chain_ids"] = [
            chain_id for chain_id, _ in available
        ]
        refresh_bis_chain_lists()

    def clear_bis_chains() -> None:
        state["selected_bis_chain_ids"] = []
        refresh_bis_chain_lists()

    def load_clicked() -> None:
        try:
            root.config(cursor="watch")
            root.update_idletasks()
            state["loaded"] = None
            mode = mode_var.get()
            if mode == "FBS2 coordinate data":
                loaded = load_source(source_var.get())
                values = [chain.display for chain in loaded.chains]
                chain_ids = tuple(chain.label_id for chain in loaded.chains)
                state["loaded"] = loaded
                state["chains"] = loaded.chains
                state["available_bis_chains"] = ()
                state["selected_bis_chain_ids"] = []
                state["bis_model_chains"] = {}
                path = loaded.path
                model_number = None
            else:
                model_number = int(bis_model_var.get())
                raw_source = source_var.get().strip().strip('"')
                local = Path(raw_source).expanduser()
                if local.is_file() and local.suffix.lower() in {".pdb", ".ent"}:
                    path = local.resolve()
                else:
                    path = load_source(source_var.get()).path
                model = bis.read_model_chains(path, model_number)
                available = [(chain_id, len(residues)) for chain_id, residues in model.items()]
                values = [f"{chain_id} — {count} CA" for chain_id, count in available]
                chain_ids = tuple(chain_id for chain_id, _ in available)
                state["loaded"] = path
                state["chains"] = ()
                state["available_bis_chains"] = tuple(available)
                state["bis_model_chains"] = model
                # A multi-chain structure starts in file order; users can remove
                # chains or rearrange them to match the Foldit puzzle sequence.
                state["selected_bis_chain_ids"] = list(chain_ids)
            state["loaded_source"] = source_var.get().strip()
            state["loaded_mode"] = mode
            state["loaded_model"] = model_number
            state["chain_ids"] = chain_ids
            chain_box.configure(values=values)
            if values:
                chain_box.current(0)
            if mode == "BiS conformation bands":
                refresh_bis_chain_lists()
                total_aa = sum(count for _, count in state["available_bis_chains"])
                status_var.set(
                    f"Loaded {path.name}: {len(chain_ids)} protein chain(s), "
                    f"{total_aa} aa total. Selected all in file order."
                )
            else:
                status_var.set(
                    f"Loaded {path.name}: {len(chain_ids)} protein chain(s)."
                )
        except Exception as error:
            messagebox.showerror("Cannot load structure", str(error), parent=root)
            status_var.set(str(error))
        finally:
            root.config(cursor="")

    def generate_clicked() -> None:
        loaded = state.get("loaded")
        chains = state.get("chains")
        mode = mode_var.get()
        current_model = bis_model_var.get() if mode == "BiS conformation bands" else None
        if (
            loaded is None
            or not isinstance(chains, tuple)
            or state.get("loaded_source") != source_var.get().strip()
            or state.get("loaded_mode") != mode
            or (mode == "BiS conformation bands"
                and str(state.get("loaded_model")) != str(current_model))
        ):
            load_clicked()
            loaded = state.get("loaded")
            chains = state.get("chains")
        if loaded is None or not isinstance(chains, tuple):
            return
        try:
            root.config(cursor="watch")
            root.update_idletasks()
            if mode == "FBS2 coordinate data":
                selected = chain_box.current()
                if selected < 0 or selected >= len(chains):
                    raise ValueError("Select a protein chain")
                if not isinstance(loaded, LoadedSource):
                    raise ValueError("Reload the mmCIF structure")
                data = build_payload_data(loaded, chains[selected])
                payload, path = write_payload(data)
                missing = sum(
                    point is None for model in data.models for point in model.coordinates
                )
                summary = (
                    f"{data.residue_count} aa, {data.model_count} model(s), "
                    f"{len(payload):,} chars, {missing} missing CA positions."
                )
            else:
                if not isinstance(loaded, Path):
                    raise ValueError("Reload the PDB/mmCIF structure")
                chosen = list(state.get("selected_bis_chain_ids") or ())
                if not chosen:
                    raise ValueError("Select at least one protein chain for BiS export")
                available_ids = set(state.get("chain_ids") or ())
                if any(item not in available_ids for item in chosen):
                    raise ValueError("Selected chain list contains an unavailable chain")
                residues, terminal_segments = bis.join_chains(state["bis_model_chains"], chosen)
                coverage = bis_side_var.get().strip()
                side_coverage = (
                    bis.sidechain_coverage(coverage) if coverage and coverage != bis_auto_coverage else None
                )
                payload, info = bis.generate(
                    residues, 100, side_coverage, bis_full_var.get(),
                    3.0, 0.6, terminal_segments,
                )
                safe_stem = re.sub(r"[^A-Za-z0-9_.-]+", "_", loaded.stem)
                safe_chains = re.sub(r"[^A-Za-z0-9_.-]+", "_", "-".join(chosen))
                path = DEFAULT_OUTPUT_DIR / f"{safe_stem}_{safe_chains}_bis.txt"
                _atomic_write(path, (payload + "\n").encode("utf-8"))
                summary = (
                    f"{info['residues']} aa, {info['ca']} CA bands, "
                    f"{info['backbone']} backbone bands, {info['sidechain']} sidechain bands "
                    f"from {info['sidechain_residues']}/{info['sidechain_total']} sidechains."
                )
            root.clipboard_clear()
            root.clipboard_append(payload)
            root.update()
            state["payload"] = payload
            output.delete("1.0", "end")
            output.insert("1.0", payload)
            status_var.set(f"Saved {path.name}; {summary} Copied to clipboard.")
        except Exception as error:
            messagebox.showerror("Cannot generate payload", str(error), parent=root)
            status_var.set(str(error))
        finally:
            root.config(cursor="")

    def copy_clicked() -> None:
        payload = str(state.get("payload") or output.get("1.0", "end-1c"))
        if payload:
            root.clipboard_clear()
            root.clipboard_append(payload)
            root.update()
            status_var.set("Payload copied to clipboard.")

    button_row = ttk.Frame(outer)
    button_row.grid(row=4, column=0, columnspan=3, sticky="w", pady=(12, 0))
    ttk.Button(button_row, text="Load", command=load_clicked).pack(side="left")
    ttk.Button(button_row, text="Generate and copy", command=generate_clicked).pack(
        side="left", padx=8
    )
    ttk.Button(button_row, text="Copy again", command=copy_clicked).pack(side="left")
    ttk.Label(outer, textvariable=status_var).grid(
        row=5, column=0, columnspan=3, sticky="w", pady=(10, 0)
    )

    def mode_changed(_event: object = None) -> None:
        state["loaded"] = None
        state["payload"] = ""
        state["chain_ids"] = ()
        state["available_bis_chains"] = ()
        state["selected_bis_chain_ids"] = []
        state["bis_model_chains"] = {}
        output.delete("1.0", "end")
        chain_box.configure(values=())
        chain_var.set("")
        refresh_bis_chain_lists()
        if mode_var.get() == "BiS conformation bands":
            source_label.configure(text="RCSB URL, PDB ID, or local PDB/mmCIF:")
            chain_label.grid_remove()
            chain_box.grid_remove()
            bis_options.grid()
            status_var.set(
                "BiS mode: load a structure, arrange chains in Foldit sequence order, then generate."
            )
        else:
            source_label.configure(text="RCSB URL, PDB ID, or local mmCIF:")
            chain_label.grid()
            chain_box.grid()
            bis_options.grid_remove()
            status_var.set("FBS2 mode: load an mmCIF structure, then generate.")

    mode_box.bind("<<ComboboxSelected>>", mode_changed)
    source_entry.bind("<Return>", lambda _event: load_clicked())
    source_entry.focus_set()
    root.mainloop()
    return 0


def parse_args(argv: Sequence[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate FBS2 CA-coordinate data from RCSB or a local mmCIF file."
    )
    parser.add_argument(
        "source", nargs="?", help="PDB ID, RCSB URL, direct CIF URL, or local file"
    )
    parser.add_argument("--chain", help="label chain ID, or an unambiguous author chain ID")
    parser.add_argument("--output", type=Path, help="output .txt path")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--refresh", action="store_true", help="redownload remote input")
    parser.add_argument("--no-copy", action="store_true", help="do not copy payload to clipboard")
    parser.add_argument("--gui", action="store_true", help="open the graphical interface")
    parser.add_argument("--list-chains", action="store_true", help="show protein chains and exit")
    parser.add_argument("--version", action="version", version=f"%(prog)s {VERSION}")
    return parser.parse_args(argv)


def main(argv: Sequence[str] | None = None) -> int:
    args = parse_args(argv)
    if args.gui or not args.source:
        return run_gui(args.source or "")

    loaded = load_source(args.source, args.cache_dir.expanduser().resolve(), args.refresh)
    if args.list_chains:
        for chain in loaded.chains:
            print(chain.display)
        return 0
    chain = _cli_chain(loaded, args.chain)
    data = build_payload_data(loaded, chain)
    payload, output_path = write_payload(data, args.output)
    copied = False if args.no_copy else copy_to_clipboard(payload)

    print(payload)
    missing = sum(point is None for model in data.models for point in model.coordinates)
    print(
        f"Generated {MAGIC} for {data.structure_id}: label chain {data.label_chain_id}, "
        f"author chain {data.auth_chain_id}, {data.residue_count} residues, "
        f"{data.model_count} model(s), {len(data.disulfides)} disulfide(s), "
        f"{missing} missing CA position(s), {len(payload):,} characters.",
        file=sys.stderr,
    )
    print(f"Saved: {output_path}", file=sys.stderr)
    print("Copied to clipboard." if copied else "Not copied to clipboard.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (FileNotFoundError, ValueError, RuntimeError) as error:
        print(f"error: {error}", file=sys.stderr)
        raise SystemExit(2) from error
