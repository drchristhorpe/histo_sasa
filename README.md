# histo-sasa

Compute **buried surface area (BSA)** between a query selection and a target
selection of a 3D biological structure (PDB/mmCIF), using Biopython's
Shrake-Rupley solvent-accessible surface area (SASA) algorithm and the
"ablate the partner, measure ΔSASA" convention:

```
query_side_bsa  = Σ over atoms in query  of [SASA(query | target ablated) - SASA(query | full complex)]
target_side_bsa = Σ over atoms in target of [SASA(target | query ablated) - SASA(target | full complex)]
total_bsa       = query_side_bsa + target_side_bsa
```

It generalizes Chris's
[`compute_buried_surface_area.py`](https://github.com/drchristhorpe/bsi_career_enhancing_grant/blob/master/code/compute_buried_surface_area.py)
(hardcoded to TCR CDR loops vs. MHC alpha1/alpha2/peptide) to work between
any two chain/residue-range selections in any structure.

It ships as:

- a Python library — `import histo_sasa`
- a CLI tool — `histo-sasa`
- a [Claude Code / Claude Desktop / Claude Science skill](skills/histo-sasa/SKILL.md)

Requires Python 3.14+.

## Install

```bash
uv sync                 # dev environment, from a checkout
uv tool install .       # install the `histo-sasa` CLI globally
# or
pip install .
```

## CLI usage

```
histo-sasa FILENAME --query SPEC --target SPEC --output PATH
```

- `FILENAME` — a `.cif`/`.mmcif` or `.pdb`/`.ent` structure file.
- `--query`, `-q` — one side of the interface: comma-separated chains and/or
  chain:residue / chain:range tokens.
- `--target`, `-t` — the other side of the interface: same grammar as
  `--query`.
- `--output`, `-o` — path to write the BSA result as a JSON file.

### Example: a TCR CDR3 loop vs. the MHC heavy chain

```bash
$ histo-sasa 8gvi_1_aligned_renumbered.pdb --query A:105-117 --target H --output bsa.json
╭─────────────────────────── BSA: 'A:105-117' ↔ 'H' ───────────────────────────╮
│ query_atoms=81  target_atoms=2222                                            │
│ query_side=130.10 Å²  target_side=127.51 Å²                                  │
│ total=257.61 Å²                                                              │
╰──────────────────────────────────────────────────────────────────────────────╯
          Per-residue breakdown
┏━━━━━━━┳━━━━━━━━━┳━━━━━┳━━━━━━━━┳━━━━━━━┓
┃ chain ┃ residue ┃ aa  ┃ side   ┃ bsa   ┃
┡━━━━━━━╇━━━━━━━━━╇━━━━━╇━━━━━━━━╇━━━━━━━┩
│ H     │ 62      │ GLU │ target │ 38.73 │
│ H     │ 66      │ LYS │ target │ 32.04 │
│ A     │ 112     │ GLY │ query  │ 30.95 │
│ ...   │ ...     │ ... │ ...    │ ...   │
└───────┴─────────┴─────┴────────┴───────┘
BSA result written to bsa.json
```

## Selector grammar

Both `--query` and `--target` use the same grammar (unlike `histo-contacts`,
whose target is chain-ids only — BSA is symmetric, so both sides need
residue-range precision):

| Token | Meaning |
|---|---|
| `A` | every (polymer) residue in chain `A` |
| `A:12` | residue 12 on chain `A` |
| `A:1-180` | residues 1–180 on chain `A` |
| `12` / `1-180` | residue/range on the *default chain* — only valid for single-chain structures |

Multiple comma-separated tokens union into one side, e.g.
`--query A:1-9,B:12` selects chain A residues 1–9 **and** chain B residue 12
as the query side. Query and target selections must not overlap — an atom
can't be on both sides of a BSA calculation.

## JSON output format

A single JSON object with the summary and a per-residue breakdown:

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

- `query_atoms`/`target_atoms` are heavy-atom counts per side (hydrogens and
  non-primary altloc atoms excluded), for sanity-checking selector resolution.
- `residues` holds one row per residue with at least one buried heavy atom,
  sorted by `bsa` descending (most-buried residue first, either side
  interleaved) — this is the primary signal for "which residues matter most"
  at an interface.
- Individual residue deltas can occasionally be a small negative number
  (SASA algorithm/geometric noise, not a real "anti-burial" effect) — not
  clipped to zero.

## Library usage

```python
from histo_sasa import BsaCalculator

calc = BsaCalculator("8gvi_1_aligned_renumbered.pdb")
result = calc.bsa("A:105-117", "H")   # -> dict, see JSON output format above
calc.write_json(result, "bsa.json")
```

A one-shot convenience function is also available:

```python
from histo_sasa import bsa

bsa("8gvi_1_aligned_renumbered.pdb", "A:105-117", "H")
```

## Notes and limitations

- Only the **first model** in a file is used — sufficient for X-ray/cryo-EM
  structures; NMR ensembles are not averaged/iterated across models.
- Waters, ligands, and other HETATM records are never removed from either
  side's ablation — they remain present as background geometry in every SASA
  computation, but can't themselves be a query/target side.
- Three Shrake-Rupley SASA computations are run per `bsa()` call (full
  complex, target ablated, query ablated) — for a large structure/wide
  selection this can take a few seconds; there is no distance cutoff to
  tune, unlike `histo-contacts`/`histo-neighbours`.
- Shrake-Rupley's own tunables (probe radius, sphere-point density) use
  Biopython's defaults and are not exposed as CLI options.

## Development

```bash
uv sync
uv run pytest
```

Test fixtures under `tests/fixtures/` are a real TCR-pMHC structure
(`8gvi_1_aligned_renumbered.pdb`, the same 8GVI entry as
`histo_contacts`/`histo_neighbours`' fixtures, aligned/renumbered via
`histo_aligner`/`histo_tcr_annotator`) plus its CDR-loop annotations JSON,
used only to construct realistic test selectors.

See [docs/PLAN.md](docs/PLAN.md) for the design rationale and
[CHANGELOG.md](CHANGELOG.md) for release history.
