# histo_sasa — Design & Implementation Plan

## 1. Purpose

`histo_sasa` computes **buried surface area (BSA)** between two arbitrary
selections (the **query** and **target**, both "sides" of an interface) of a
3D biological structure (PDB/mmCIF), using Biopython's Shrake-Rupley solvent
accessible surface area (SASA) algorithm and the "ablate the partner, measure
ΔSASA" convention:

```
query_side_bsa  = sum over atoms a in query  of [SASA(a | target ablated) - SASA(a | full complex)]
target_side_bsa = sum over atoms a in target of [SASA(a | query ablated)  - SASA(a | full complex)]
total_bsa       = query_side_bsa + target_side_bsa
```

It ships as:

1. A Python library (`import histo_sasa`)
2. A CLI tool (`histo-sasa`), built with Click, with Rich-formatted console
   output
3. A Claude Code / Claude Desktop / Claude Science skill that wraps the CLI

### Relationship to prior work

This generalizes Chris's `compute_buried_surface_area.py` from
[`bsi_career_enhancing_grant`](https://github.com/drchristhorpe/bsi_career_enhancing_grant/blob/master/code/compute_buried_surface_area.py),
which computed the same dSASA quantity but only between hardcoded TCR CDR-loop
patches and hardcoded MHC alpha1/alpha2/peptide regions for one specific
project's structures. `histo_sasa` keeps the algorithm identical but replaces
the hardcoded patch definitions with the family's general-purpose
query/target selector grammar (chains and/or residue ranges — see §4), so it
works on any two selections in any structure, not just TCR-pMHC complexes.

(Note: an earlier message linked `compute_patch_shape_complementarity.py`
instead — that script computes a different metric, shape complementarity
(Sc), not BSA. Corrected to `compute_buried_surface_area.py`, confirmed with
Chris.)

`histo_sasa` is a distinct, unrelated metric from the reserved (unbuilt)
`histo_shape_complimentarity` tool — BSA (how much surface area is buried)
and Sc (how well two surfaces' shapes match) are complementary but separate
calculations from the same prior body of work.

## 2. Tooling

- Python **3.14**, managed with **uv** (`uv venv`, `uv sync`, `uv run`, `uv build`)
- **Biopython** (`Bio.PDB.PDBParser`/`MMCIFParser`, `Bio.PDB.SASA.ShrakeRupley`)
  for structure parsing, selector resolution, and the SASA calculation
  itself — no other structure/geometry dependency needed (unlike
  `histo_contacts`, this tool needs no Arpeggio/gemmi/openbabel).
- **Click** for the CLI, **Rich** for console summary + table output
- `pytest` for tests

## 3. Structure loading

Identical to `histo_contacts`/`histo_neighbours`: `load_structure()` picks
`MMCIFParser`/`PDBParser` from the file extension (`.cif`/`.mmcif` vs
`.pdb`/`.ent`), `QUIET=True`, and only the **first model** is used
(sufficient for X-ray/cryo-EM; NMR ensembles are not averaged/iterated).

No normalization step is needed before Biopython's own SASA calculation
(unlike `histo_contacts`' mandatory gemmi round-trip for Arpeggio) — Biopython
computes SASA directly from parsed coordinates.

## 4. Selector grammar — symmetric, unlike `histo_contacts`

Reuses the same `QueryPart` token grammar as every sibling tool (comma-separated
chains and/or chain:residue / chain:range tokens — see `CONVENTIONS.md` §8),
reimplemented locally per house convention. **Both** `--query` and `--target`
use the *full* range-capable grammar — this is a deliberate divergence from
`histo_contacts`' asymmetric contract (whose `--target` is chain-ids only).
BSA is inherently symmetric (it's a property of an interface *between* two
patches) and the whole point of generalizing the original research script is
patch-vs-patch BSA (e.g. one CDR loop vs. one MHC helix), so both sides need
residue-range precision, not just whole-chain granularity.

- `parse_selector(spec) -> list[QueryPart]` — the one parser, used for both
  `--query` and `--target`.
- Tokens: `A` (whole chain), `A:12` (single residue), `A:1-180` (range),
  comma-joined tokens union into one atom set per side.
- A chain-less token (`12`, `1-180`) is only valid for single-chain structures.
- **Query and target must not resolve to overlapping atoms.** An atom can't
  be "buried by itself" — the ablation algorithm is undefined if a residue
  is on both sides. Raises `StructureError` listing the overlapping
  `(chain, resnum)` pairs.

## 5. BSA algorithm

`BsaCalculator` (in `core.py`):

1. Parses the structure once via Biopython in `__init__` (`self.structure`/
   `self.model`), first model only.
2. On each `bsa(query, target)` call:
   a. Resolves `query`/`target` via `parse_selector` into two disjoint sets of
      `(chain_id, resnum)` keys (checked for overlap, §4).
   b. Builds the set of heavy-atom ids (`(chain, resnum, atom_name)`) for each
      side, filtering to `ATOM` records only (`residue.id[0] == " "`),
      excluding hydrogens and non-primary altlocs (altloc in `(" ", "A")`) —
      identical filter to the original script's `is_real_atom`. Any other
      residues in the structure (other chains, waters, ligands, HETATM) are
      **never removed** and always contribute to the geometry of every SASA
      computation — they're context, not part of either side's ablation.
   c. Runs Biopython's `ShrakeRupley().compute(model, level="A")` three times,
      each on its own `copy.deepcopy` of the parsed model (SASA computation
      mutates atoms' `.sasa` attribute in place, so deep-copies are required
      to keep the three runs independent):
      - `sasa_full` — the unmodified structure.
      - `sasa_target_ablated` — target-side residues `detach_child`-ed from
        their chain before computing (only 3 SASA runs total, unlike the
        original script's 13 — because there are only two sides here, not many
        overlapping patch combinations).
      - `sasa_query_ablated` — query-side residues detached instead.
   d. `query_side_bsa = sum(sasa_target_ablated[a] - sasa_full[a] for a in query_atoms)`,
      `target_side_bsa = sum(sasa_query_ablated[a] - sasa_full[a] for a in target_atoms)`,
      `total_bsa = query_side_bsa + target_side_bsa`. All rounded to 2dp,
      matching the original script's convention.
   e. Per-residue breakdown: same deltas, summed per `(chain, resnum)` instead
      of globally, one row per residue that has at least one atom on either
      side.
3. Individual atom/residue deltas can occasionally be small negative numbers
   (SASA algorithm/geometric noise, not a real "anti-burial" effect) — not
   clipped to zero, matching the original script's raw-sum behaviour. Only
   documented, not treated as an error.
4. Probe radius / sphere-point density (`ShrakeRupley()` constructor defaults)
   are **not exposed as CLI options** — same precedent as `histo_contacts`
   hardcoding Arpeggio's own tunables (see Scope in `CLAUDE.md`).

## 6. Output format & sorting

A single JSON object (not a row-list like `histo_contacts`/`histo_neighbours`,
since the primary result is a scalar-per-side quantity, not an enumerable set
of contacts):

```json
{
  "query": "A:105-117",
  "target": "H",
  "query_atoms": 89,
  "target_atoms": 2114,
  "query_side": 210.43,
  "target_side": 195.81,
  "total": 406.24,
  "residues": [
    {"chain": "A", "residue": 108, "aa": "PHE", "side": "query", "bsa": 42.13},
    {"chain": "H", "residue": 63, "aa": "GLU", "side": "target", "bsa": 38.72}
  ]
}
```

- `aa` is the residue's 3-letter PDB code (`resname`), same convention as
  `histo_contacts`' `from_aa`/`to_aa`.
- `residues` is sorted by `bsa` descending (most-buried residue first, either
  side interleaved) — a low-stakes default chosen because "which residues
  bury the most surface" is the primary signal a caller wants from the
  breakdown, unlike the chain/residue-number sort `histo_contacts` uses for a
  full enumerable contact list. Only residues with at least one heavy atom on
  their side are included (zero-buried residues are omitted, not zero-filled).
- `query_atoms`/`target_atoms` are heavy-atom counts per side (post altloc/H
  filtering), for sanity-checking selector resolution.

## 7. Library API (`histo_sasa/core.py`)

```python
from histo_sasa import BsaCalculator

calc = BsaCalculator("structure.pdb")           # parses once
result = calc.bsa("A:105-117", "H")             # -> dict (see §6)
calc.write_json(result, "bsa.json")
```

Module-level convenience function `bsa(path, query, target)` wraps
`BsaCalculator` for one-shot scripting use — same shape as
`histo_contacts.contact_map()`.

## 8. CLI (`histo_sasa/cli.py`)

```
histo-sasa FILENAME --query SPEC --target SPEC --output PATH
```

Three required options only — `FILENAME`, `--query`/`-q`, `--target`/`-t`,
`--output`/`-o`. No `--distance` (not applicable to a SASA calculation) and
no exposed Shrake-Rupley tunables (§5.4).

After computing, the CLI prints a Rich panel with the summary
(`query`/`target`/atom counts/`query_side`/`target_side`/`total`), then a
Rich table of the residue breakdown (capped at 25 rows, same convention as
`histo_contacts`, with a "N more rows" note), then confirms the file written.

## 9. Claude skill

`skills/histo-sasa/SKILL.md` — describes when/how to invoke the `histo-sasa`
CLI (computing buried surface area between two chain/residue selections),
cross-referencing `histo-contacts`/`histo-neighbours` (which answer "what/how
close are the contacts") as related-but-distinct tools answering "how much
surface area is buried" instead.

## 10. Test fixture

The committed `data/8gvi_1_aligned_renumbered.pdb` +
`data/8gvi_1_aligned_annotations.json` (provided directly, not fetched) —
moved into `tests/fixtures/` per the family's repo-layout convention (§`CONVENTIONS.md`
§3), since a top-level `data/` directory has no other role in this package.
Same underlying 8GVI TCR-pMHC entry as `histo_contacts`/`histo_neighbours`'
fixtures, but aligned/renumbered via `histo_aligner`/`histo_tcr_annotator`
(IMGT-like renumbering) rather than the coordinate-only downloads those tools
use directly. Chains: `A`/`B` (TCR alpha/beta V domains), `H` (MHC heavy
chain), `L` (β2m), `P` (peptide/antigen) — same chain lettering convention as
`histo_contacts`/`histo_neighbours`' fixtures. The annotations JSON gives
real CDR loop boundaries (e.g. TCR alpha CDR3 `A:105-117`) used to construct
biologically meaningful test selectors, but is not read by any tool code —
it's test-selector provenance only, not a runtime input.

## 11. Package layout

```
histo_sasa/
  pyproject.toml
  README.md
  CLAUDE.md
  CHANGELOG.md
  docs/PLAN.md
  .gitignore
  src/histo_sasa/
    __init__.py
    core.py              # load_structure(), BsaCalculator, bsa()
    selectors.py         # parse_selector() — symmetric query/target grammar
    cli.py               # Click CLI (entry point: histo-sasa)
    py.typed
  skills/histo-sasa/SKILL.md
  tests/
    fixtures/
      8gvi_1_aligned_renumbered.pdb
      8gvi_1_aligned_annotations.json
    test_core.py
    test_selectors.py
    test_cli.py
  tmp/
    .gitkeep
```

## 12. Testing plan

Unit tests with pytest against the committed fixture — real Shrake-Rupley
SASA runs throughout, no mocking of the core domain logic:

- `test_selectors.py`: same shape of coverage as sibling tools' selector
  tests (whole chain, single residue, range, comma-joined, chain-less error
  on multi-chain structure, malformed tokens).
- `test_core.py` (`BsaCalculator`):
  - A real CDR-loop-vs-MHC-chain query (from the annotations fixture) returns
    a positive `total`, `query_side`/`target_side`/`total` are internally
    consistent (`total == query_side + target_side`), atom counts match
    independently-counted heavy atoms in that range.
  - Per-residue breakdown rows sum (within rounding) to the side totals.
  - Symmetry: swapping query and target swaps `query_side`/`target_side` but
    leaves `total` unchanged.
  - Widening the target selection (e.g. one chain vs. two) does not decrease
    `total` implausibly (sanity bound, not an exact equality).
  - Error paths: overlapping query/target selectors, unknown chain, malformed
    selector syntax, query or target selector matching zero atoms.
- `test_cli.py`: writes valid JSON to `--output`, matches the library result
  for the same arguments, non-zero exit + usage error when a required option
  is missing.

## 13. Workflow

1. Write this plan, commit-worthy on its own.
2. Scaffold project with `uv init`/`uv add`; move `data/*` into `tests/fixtures/`.
3. Implement `selectors.py`, `core.py`, `cli.py`.
4. Write and run tests against the committed fixture.
5. Write `README.md`, `CLAUDE.md`, `CHANGELOG.md`, the skill file.
6. Manually exercise the documented use cases end-to-end (`uv run histo-sasa
   ...`), inspect the JSON output in `tmp/`.
7. Present for approval, then commit.
