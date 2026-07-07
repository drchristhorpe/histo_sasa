---
name: histo-sasa
description: Compute buried surface area (BSA) between two selections (chains and/or residue ranges) of a 3D biological structure (PDB/mmCIF file), using Biopython's Shrake-Rupley SASA and the "ablate the partner, measure dSASA" convention. Use when asked how much surface area is buried at an interface, to quantify interface size between a chain/residue range and another chain/residue range, or to rank which residues contribute most to burial at an interface.
---

# histo-sasa

`histo-sasa` is a CLI tool (installed from the `histo_sasa` package) that
computes buried surface area (BSA) between a query selection and a target
selection in a PDB or mmCIF structure file, using Biopython's Shrake-Rupley
solvent-accessible surface area (SASA) algorithm. Invoke it with the Bash
tool.

It answers a different question than `histo-contacts`/`histo-neighbours`
(which report *which* atoms/residues are in contact, and — for
`histo-contacts` — *what kind* of contact): `histo-sasa` reports *how much
surface area* is buried between two selections, and which residues
contribute most to that burial. Use `histo-sasa` when the question is about
interface **size** (Å²) rather than individual contacts.

## When to use this skill

The user provides (or references) a `.cif`/`.mmcif` or `.pdb`/`.ent`
structure file and asks about interface size or burial — e.g. "how much
surface area does this CDR loop bury against the MHC", "what's the buried
surface area between the peptide and the MHC groove", "which residues bury
the most surface at this interface".

## Checking availability

```bash
histo-sasa --help
```

If this fails with "command not found", install it first:

```bash
uv tool install histo_sasa   # or: pip install histo_sasa
```

(If working from a checkout of the `histo_sasa` source repo instead of an
installed package, use `uv run histo-sasa ...` there instead.)

## Usage

```
histo-sasa FILENAME --query SPEC --target SPEC --output PATH
```

- `--query`/`-q` (required): one side of the interface — comma-separated
  chains and/or chain:residue / chain:range tokens, e.g. `A:105-117`, `P`,
  `H:50-86,H:137-180`.
- `--target`/`-t` (required): the other side of the interface — same
  grammar as `--query`. Query and target must not overlap.
- `--output`/`-o` (required): path to write the BSA result as a JSON file.

There is no `--distance` option (not applicable to a SASA calculation).

Examples:

- **A CDR loop vs. a whole chain**: `histo-sasa structure.pdb --query A:105-117 --target H --output bsa.json`
- **A peptide vs. a chain**: `histo-sasa structure.pdb --query P --target H --output bsa.json`
- **A specific helix range vs. another chain's range**: `histo-sasa structure.pdb --query H:50-86 --target P --output bsa.json`

Note: each call runs three full-structure SASA computations (full complex,
target ablated, query ablated) — expect a few seconds for a typical
structure, longer for very large ones.

## Output

The JSON file at `--output` is a single object:

```json
{
  "query": "A:105-117",
  "target": "H",
  "query_atoms": 81,
  "target_atoms": 2222,
  "query_side": 130.1,
  "target_side": 127.51,
  "total": 257.61,
  "residues": [
    {"chain": "H", "residue": 62, "aa": "GLU", "side": "target", "bsa": 38.73},
    {"chain": "H", "residue": 66, "aa": "LYS", "side": "target", "bsa": 32.04}
  ]
}
```

- `total` (Å²) is the headline number — the total buried surface area
  between the query and target selections.
- `query_side`/`target_side` split that total by which selection's atoms
  became less solvent-accessible.
- `residues` is a per-residue breakdown, sorted by `bsa` descending (most
  buried first) — only residues that actually bury some surface are
  included (zero-value residues are omitted, not zero-filled), so this is
  the list to use for "which residues matter most at this interface".
- `query_atoms`/`target_atoms` are heavy-atom counts per side, useful for
  sanity-checking that a selector resolved to the residues you expected.

## Example

```bash
$ histo-sasa 8gvi_1_aligned_renumbered.pdb --query A:105-117 --target H --output bsa.json
╭─────────────────────────── BSA: 'A:105-117' ↔ 'H' ───────────────────────────╮
│ query_atoms=81  target_atoms=2222                                            │
│ query_side=130.10 Å²  target_side=127.51 Å²                                  │
│ total=257.61 Å²                                                              │
╰──────────────────────────────────────────────────────────────────────────────╯
BSA result written to bsa.json
```

Report the result back to the user in whatever form they asked for (the
total BSA, a side-by-side split, the top contributing residues, etc.) — this
skill only tells you how to obtain the BSA calculation. If the user instead
wants to know *which* atoms/residues are in contact or *what kind* of
contact it is, use `histo-neighbours` or `histo-contacts` instead.
