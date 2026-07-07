"""Structure loading and Shrake-Rupley SASA-backed buried surface area (BSA)
calculations."""

from __future__ import annotations

import copy
import json
from pathlib import Path

from Bio.PDB.Chain import Chain
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.PDBParser import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.PDB.Structure import Structure

from histo_sasa.selectors import QueryPart, parse_selector

_CIF_SUFFIXES = {".cif", ".mmcif"}
_PDB_SUFFIXES = {".pdb", ".ent"}


class StructureError(ValueError):
    """Raised for problems loading or querying a structure."""


def load_structure(path: str | Path, structure_id: str | None = None) -> Structure:
    """Parse a PDB or mmCIF file into a Bio.PDB Structure.

    Format is chosen from the file extension (case-insensitive):
    ``.cif``/``.mmcif`` -> mmCIF, ``.pdb``/``.ent`` -> legacy PDB.
    """
    path = Path(path)
    if not path.is_file():
        raise StructureError(f"No such file: {path}")

    suffix = path.suffix.lower()
    sid = structure_id or path.stem

    if suffix in _CIF_SUFFIXES:
        parser = MMCIFParser(QUIET=True)
    elif suffix in _PDB_SUFFIXES:
        parser = PDBParser(QUIET=True)
    else:
        raise StructureError(
            f"Unrecognised structure file extension {suffix!r} for {path}; "
            "expected one of .cif, .mmcif, .pdb, .ent"
        )

    structure = parser.get_structure(sid, str(path))
    if len(structure) == 0:
        raise StructureError(f"No models found in {path}")
    return structure


def _get_chain(model, chain_id: str) -> Chain:
    try:
        return model[chain_id]
    except KeyError:
        available = ", ".join(c.id for c in model)
        raise StructureError(
            f"No such chain {chain_id!r}; available chains: {available}"
        ) from None


def _default_chain(model) -> Chain:
    chains = list(model)
    if len(chains) != 1:
        ids = ", ".join(c.id for c in chains)
        raise StructureError(
            "A chain-less selector is only valid for single-chain structures; "
            f"this structure has {len(chains)} chains ({ids}). "
            "Prefix the selector with a chain id, e.g. 'A:1-180'."
        )
    return chains[0]


def _residues_for_part(model, part: QueryPart) -> tuple[Chain, list]:
    """Resolve one selector part to (chain, ATOM-record residues), filtering
    out HETATM residues (waters, ligands) — only polymer residues can be a
    BSA query/target side."""
    chain = _get_chain(model, part.chain) if part.chain else _default_chain(model)

    if part.start is None:
        residues = [r for r in chain if r.id[0] == " "]
    else:
        residues = [
            r for r in chain if r.id[0] == " " and part.start <= r.id[1] <= part.end
        ]
        if not residues:
            range_text = (
                str(part.start) if part.start == part.end else f"{part.start}-{part.end}"
            )
            raise StructureError(
                f"No residues in range {range_text} found in chain {chain.id!r}"
            )
    return chain, residues


def _is_real_atom(atom) -> bool:
    """Heavy (non-hydrogen) atom at its primary altloc — matches the
    original compute_buried_surface_area.py's is_real_atom filter."""
    element = (atom.element or "").strip().upper()
    if element == "H":
        return False
    if atom.altloc not in (" ", "A"):
        return False
    return True


class _Selection:
    """A resolved query/target selector: which residues/atoms it covers."""

    def __init__(
        self,
        residue_keys: set[tuple[str, int]],
        atom_ids: set[tuple[str, int, str]],
        resnames: dict[tuple[str, int], str],
    ):
        self.residue_keys = residue_keys
        self.atom_ids = atom_ids
        self.resnames = resnames


def _resolve_selector(model, spec: str, label: str) -> _Selection:
    parts = parse_selector(spec)
    residue_keys: set[tuple[str, int]] = set()
    atom_ids: set[tuple[str, int, str]] = set()
    resnames: dict[tuple[str, int], str] = {}
    for part in parts:
        chain, residues = _residues_for_part(model, part)
        for residue in residues:
            key = (chain.id, residue.id[1])
            residue_keys.add(key)
            resnames[key] = residue.resname.strip()
            for atom in residue.get_atoms():
                if not _is_real_atom(atom):
                    continue
                atom_ids.add((chain.id, residue.id[1], atom.name.strip()))
    if not residue_keys:
        raise StructureError(f"{label} selector {spec!r} matched no atoms")
    return _Selection(residue_keys, atom_ids, resnames)


def _sasa_for_model(model, sr: ShrakeRupley) -> dict[tuple[str, int, str], float]:
    """Run ShrakeRupley on `model`, return {(chain, resnum, atom_name): sasa}
    for every heavy ATOM atom remaining."""
    sr.compute(model, level="A")
    out: dict[tuple[str, int, str], float] = {}
    for chain in model.get_chains():
        for residue in chain.get_residues():
            if residue.id[0] != " ":
                continue
            for atom in residue.get_atoms():
                if not _is_real_atom(atom):
                    continue
                out[(chain.id, residue.id[1], atom.name.strip())] = float(atom.sasa)
    return out


def _sasa_with_ablation(
    base_model, ablate_keys: set[tuple[str, int]], sr: ShrakeRupley
) -> dict[tuple[str, int, str], float]:
    """Deepcopy base_model, detach the listed (chain, resnum) residues,
    recompute SASA, return {atom_id: sasa} for the atoms that remain."""
    m = copy.deepcopy(base_model)
    targets_by_chain: dict[str, set[int]] = {}
    for chain_id, resnum in ablate_keys:
        targets_by_chain.setdefault(chain_id, set()).add(resnum)
    for chain in list(m.get_chains()):
        targets = targets_by_chain.get(chain.id)
        if not targets:
            continue
        for residue_id in [r.id for r in list(chain)]:
            if residue_id[0] != " ":
                continue
            if residue_id[1] in targets:
                chain.detach_child(residue_id)
    return _sasa_for_model(m, sr)


class BsaCalculator:
    """Loads a structure once and computes buried surface area (BSA) between
    a query and target selection from it.

    >>> calc = BsaCalculator("structure.pdb")
    >>> calc.bsa("A:105-117", "H")
    """

    def __init__(self, path: str | Path):
        self.path = Path(path)
        self.structure = load_structure(self.path)
        self.model = self.structure[0]

    def bsa(self, query: str, target: str) -> dict:
        """Compute buried surface area between `query` and `target`
        selections (see docs/PLAN.md section 4 for the selector grammar).

        Returns a dict with `query`, `target`, `query_atoms`, `target_atoms`,
        `query_side`, `target_side`, `total` (all areas in Angstrom^2, 2dp),
        and `residues` (a per-residue dSASA breakdown, sorted by `bsa`
        descending).
        """
        query_sel = _resolve_selector(self.model, query, "Query")
        target_sel = _resolve_selector(self.model, target, "Target")

        overlap = query_sel.residue_keys & target_sel.residue_keys
        if overlap:
            residues = ", ".join(f"{c}:{n}" for c, n in sorted(overlap))
            raise StructureError(
                f"Query and target selectors overlap at residue(s) {residues}; "
                "an atom can't be on both sides of a BSA calculation."
            )

        sr = ShrakeRupley()
        sasa_full = _sasa_for_model(copy.deepcopy(self.model), sr)
        sasa_target_ablated = _sasa_with_ablation(self.model, target_sel.residue_keys, sr)
        sasa_query_ablated = _sasa_with_ablation(self.model, query_sel.residue_keys, sr)

        per_atom_query = {
            a: sasa_target_ablated[a] - sasa_full[a]
            for a in query_sel.atom_ids
            if a in sasa_target_ablated and a in sasa_full
        }
        per_atom_target = {
            a: sasa_query_ablated[a] - sasa_full[a]
            for a in target_sel.atom_ids
            if a in sasa_query_ablated and a in sasa_full
        }

        query_side = sum(per_atom_query.values())
        target_side = sum(per_atom_target.values())

        per_residue: dict[tuple[str, int], float] = {}
        for (chain_id, resnum, _atom), delta in per_atom_query.items():
            per_residue[(chain_id, resnum)] = per_residue.get((chain_id, resnum), 0.0) + delta
        for (chain_id, resnum, _atom), delta in per_atom_target.items():
            per_residue[(chain_id, resnum)] = per_residue.get((chain_id, resnum), 0.0) + delta

        residue_rows = []
        for (chain_id, resnum), total in per_residue.items():
            rounded = round(total, 2)
            if rounded == 0.0:
                # Not buried at all — common for residues far from the
                # interface in a whole-chain selection; omitted rather than
                # zero-filled to keep the breakdown to residues that
                # actually participate.
                continue
            side = "query" if (chain_id, resnum) in query_sel.residue_keys else "target"
            resname = (query_sel.resnames if side == "query" else target_sel.resnames)[
                (chain_id, resnum)
            ]
            residue_rows.append(
                {
                    "chain": chain_id,
                    "residue": resnum,
                    "aa": resname,
                    "side": side,
                    "bsa": rounded,
                }
            )
        residue_rows.sort(key=lambda r: (-r["bsa"], r["chain"], r["residue"]))

        return {
            "query": query,
            "target": target,
            "query_atoms": len(query_sel.atom_ids),
            "target_atoms": len(target_sel.atom_ids),
            "query_side": round(query_side, 2),
            "target_side": round(target_side, 2),
            "total": round(query_side + target_side, 2),
            "residues": residue_rows,
        }

    def write_json(self, result: dict, output_path: str | Path) -> Path:
        """Write a BSA result dict as JSON to `output_path`."""
        output_path = Path(output_path)
        output_path.write_text(json.dumps(result, indent=2))
        return output_path


def bsa(path: str | Path, query: str, target: str) -> dict:
    """Convenience wrapper: compute BSA between two selections in a structure file."""
    return BsaCalculator(path).bsa(query, target)
