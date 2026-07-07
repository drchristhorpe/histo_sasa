# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

## [0.1.0] - 2026-07-07

### Added

- `histo_sasa` Python library: `BsaCalculator` class that parses a PDB/mmCIF
  structure once and computes buried surface area (BSA) between a query
  selection and a target selection using Biopython's Shrake-Rupley SASA and
  the "ablate the partner, measure dSASA" convention: three SASA
  computations per call (full complex, target-side ablated, query-side
  ablated), each atom's delta summed into its side's total.
- Generalizes Chris's `compute_buried_surface_area.py` (from
  `bsi_career_enhancing_grant`), which only computed BSA between hardcoded
  TCR CDR loops and hardcoded MHC alpha1/alpha2/peptide regions, to work
  between any two chain/residue-range selections in any structure.
- Selector grammar (`histo_sasa.selectors.parse_selector`): same token
  grammar as `histo_neighbours`/`histo_contacts` (`A`, `A:12`, `A:1-180`,
  comma-joined), used identically for **both** `--query` and `--target` —
  unlike `histo_contacts`, whose target is chain-ids only, since BSA is
  symmetric and both sides need residue-range precision.
- Query and target selections are validated as non-overlapping (residue
  level) before computing — an atom can't be on both sides of a BSA
  calculation.
- Only heavy `ATOM`-record atoms (no hydrogens, primary altloc only) count
  toward query/target atom sets and SASA sums; HETATM residues (waters,
  ligands) are never part of either side but remain present as background
  geometry in every SASA computation.
- Output is a single JSON object (`query`, `target`, `query_atoms`,
  `target_atoms`, `query_side`, `target_side`, `total`, `residues`) rather
  than a row-list — a per-residue dSASA breakdown sorted by `bsa` descending,
  with zero-value rows omitted (a whole-chain target selection would
  otherwise dump every non-interface residue into the output — confirmed
  empirically: 261 zero-value rows for a CDR3-loop-vs-whole-MHC-chain query
  before this filter was added).
- `histo-sasa` CLI (Click-based, Rich console panel + table output) with
  `--query`, `--target`, and `--output` options — no `--distance` (not
  applicable to SASA) and no exposed Shrake-Rupley tunables.
- Claude Code / Claude Desktop / Claude Science skill (`skills/histo-sasa/`)
  wrapping the CLI.
- Test suite (pytest) against a committed pMHC-TCR structure
  (`8gvi_1_aligned_renumbered.pdb`, aligned/renumbered via
  `histo_aligner`/`histo_tcr_annotator`) and its CDR-loop annotations JSON
  (used only to construct realistic test selectors, not read by tool code).
- `README.md`, `CLAUDE.md`, and design plan (`docs/PLAN.md`).
