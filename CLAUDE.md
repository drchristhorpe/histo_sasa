# CLAUDE.md

Guidance for Claude Code when working in this repository.

## What this is

`histo_sasa` computes **buried surface area (BSA)** between a query
selection and a target selection (both sides of an interface) of a 3D
biological structure (PDB/mmCIF), using Biopython's Shrake-Rupley SASA
algorithm and the "ablate the partner, measure ΔSASA" convention. It
generalizes Chris's
[`compute_buried_surface_area.py`](https://github.com/drchristhorpe/bsi_career_enhancing_grant/blob/master/code/compute_buried_surface_area.py)
(hardcoded TCR CDR loops vs. MHC alpha1/alpha2/peptide) to work between any
two chain/residue-range selections. It's a Python library, a Click-based CLI
(`histo-sasa`) with Rich console output, and a Claude skill wrapping that CLI
(`skills/histo-sasa/`). See [README.md](README.md) for user-facing usage and
[docs/PLAN.md](docs/PLAN.md) for the full design rationale.

## Environment

- Python 3.14, managed with `uv`. Use `uv sync`, `uv run <cmd>`, `uv run pytest`.
- Don't invoke a bare `python`/`pip` — always go through `uv run` / `uv add`
  so the lockfile stays authoritative.
- No Arpeggio/gemmi/openbabel dependency (unlike `histo_contacts`) — the SASA
  calculation is pure Biopython (`Bio.PDB.SASA.ShrakeRupley`).

## Layout

```
src/histo_sasa/
  core.py        # load_structure(), BsaCalculator, bsa() convenience wrapper
  selectors.py   # parse_selector() — same grammar used for both query and target
  cli.py         # Click CLI + Rich panel/table output (entry point: histo-sasa)
tests/
  fixtures/      # real structure file + CDR annotations used by the tests, keep committed
  test_core.py
  test_selectors.py
  test_cli.py
skills/histo-sasa/SKILL.md
```

## Key invariants — don't break these

- **Both `--query` and `--target` use the identical, full range-capable
  selector grammar** (`parse_selector`) — this is a deliberate divergence
  from `histo_contacts`/`histo_neighbours`, whose `--target` is chain-ids
  only. BSA is symmetric between two patches, and the whole point of
  generalizing the original research script is patch-vs-patch BSA (e.g. one
  CDR loop vs. one MHC helix range), so both sides need residue-range
  precision.
- **Query and target selections must not overlap** (checked at the residue
  level, not atom level) — raises `StructureError`. An atom can't be
  "buried by itself"; the ablation algorithm is undefined if a residue
  belongs to both sides.
- **Only three Shrake-Rupley SASA computations per `bsa()` call**: full
  complex, target-side ablated, query-side ablated — each on its own
  `copy.deepcopy` of the parsed model (`ShrakeRupley.compute()` mutates
  atoms' `.sasa` attribute in place, so independent copies are required).
  This is simpler than the original research script's 13-computation
  multi-patch design because there are only two sides here, not many
  overlapping patch combinations.
- **Ablation removes only the *other side's* selected residues**, not the
  whole chain(s) they belong to. Any residues not part of either side
  (other chains, waters, ligands, HETATM) are never removed — they remain
  present as background geometry in every SASA computation. This matches
  the original script's "ablate the patch, not the partner's whole chain"
  behaviour.
- **Only heavy `ATOM`-record atoms count**, filtered by `_is_real_atom`
  (excludes explicit hydrogens and non-primary altlocs, keeping altloc
  `" "`/`"A"`) — identical filter to the original script's `is_real_atom`.
  HETATM residues (`residue.id[0] != " "`) are never part of a query/target
  selection, even if they share a chain id with a polymer, though they
  still contribute to the surrounding SASA geometry.
- **Per-residue breakdown rows with a rounded ΔSASA of exactly `0.0` are
  omitted**, not zero-filled — otherwise a whole-chain selection (e.g.
  `--target H` against a 274-residue MHC chain) would dump ~260 residues
  that never touch the interface into the output. Confirmed empirically
  against the committed fixture: an unfiltered whole-chain target produced
  261 zero-value rows before this filter was added.
- **Individual atom/residue deltas can be small negative numbers**
  (Shrake-Rupley geometric/sampling noise, not a real "anti-burial" effect)
  — not clipped to zero, matching the original script's raw-sum behaviour.
- **`residues` is sorted by `bsa` descending** (most-buried residue first,
  either side interleaved), not by chain/residue number like
  `histo_contacts`/`histo_neighbours`' row lists — "which residues bury the
  most surface" is the primary signal wanted from this breakdown. A
  low-stakes, deliberately chosen default, not left unconsidered.
- Only the first model (`structure[0]`) is used, same as sibling tools.
- The JSON output (`write_json()` / `--output`) is a **single object**
  (summary + `residues` list), not a plain row-list like
  `histo_contacts`/`histo_neighbours` — a BSA calculation is fundamentally a
  scalar-per-side quantity, not an enumerable set of contacts.

## Testing

- `uv run pytest` — the fixture is already committed in `tests/fixtures/`;
  real Shrake-Rupley SASA runs throughout (tens of seconds for a whole-chain
  target, since three full-structure SASA computations run per test), no
  mocking of the core domain logic.
- `8gvi_1_aligned_renumbered.pdb` + `8gvi_1_aligned_annotations.json` — the
  same 8GVI TCR-pMHC entry as `histo_contacts`/`histo_neighbours`' fixtures,
  but aligned/renumbered via `histo_aligner`/`histo_tcr_annotator` (provided
  directly by Chris, not fetched). Chains `A`/`B` (TCR alpha/beta), `H` (MHC
  heavy chain), `L` (β2m), `P` (peptide) — same lettering convention as the
  other tools' fixtures. The annotations JSON gives real CDR loop boundaries
  (e.g. TCR alpha CDR3 `A:105-117`) used only to construct realistic test
  selectors — it is not read by any tool code, it's test-selector provenance
  only.
- When changing selector parsing or the BSA algorithm, add a case to
  `test_selectors.py`/`test_core.py` rather than only eyeballing CLI output.

## Scope

The CLI intentionally exposes exactly three options: `filename`, `--query`,
`--target`, `--output`. No `--distance` (not applicable to a SASA
calculation) and no exposed Shrake-Rupley tunables (probe radius,
sphere-point density — Biopython's own defaults are used). Don't add further
options without checking with the user first — this was a deliberate
constraint from the initial design conversation, not an oversight.
