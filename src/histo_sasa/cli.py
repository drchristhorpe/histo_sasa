"""Command line interface for histo_sasa."""

from __future__ import annotations

import click
from rich.console import Console
from rich.panel import Panel
from rich.table import Table

from histo_sasa.core import BsaCalculator, StructureError
from histo_sasa.selectors import SelectorError

_DISPLAY_CAP = 25


@click.command()
@click.argument("filename", type=click.Path(exists=True, dir_okay=False))
@click.option(
    "--query",
    "-q",
    required=True,
    help="Query selector (one side of the interface): comma-separated chains and/or "
    "chain:residue / chain:range tokens, e.g. 'A:105-117', 'H:50-86,H:137-180'.",
)
@click.option(
    "--target",
    "-t",
    required=True,
    help="Target selector (the other side of the interface): same grammar as --query, "
    "e.g. 'H', 'P:1-8'.",
)
@click.option(
    "--output",
    "-o",
    required=True,
    type=click.Path(dir_okay=False, writable=True),
    help="Path to write the BSA result as a JSON file.",
)
def main(filename: str, query: str, target: str, output: str) -> None:
    """Compute buried surface area (BSA) between a query selection and a
    target selection of a 3D biological structure (PDB/mmCIF), using
    Biopython's Shrake-Rupley SASA and the "ablate the partner, measure
    dSASA" convention.

    FILENAME is the path to a .cif/.mmcif or .pdb/.ent structure file.
    """
    console = Console()

    try:
        calc = BsaCalculator(filename)
        result = calc.bsa(query, target)
        calc.write_json(result, output)
    except (StructureError, SelectorError) as exc:
        raise click.ClickException(str(exc)) from exc

    console.print(
        Panel(
            f"query_atoms={result['query_atoms']}  target_atoms={result['target_atoms']}\n"
            f"query_side={result['query_side']:.2f} Å²  "
            f"target_side={result['target_side']:.2f} Å²\n"
            f"[bold]total={result['total']:.2f} Å²[/bold]",
            title=f"BSA: {query!r} ↔ {target!r}",
        )
    )

    residues = result["residues"]
    table = Table(title="Per-residue breakdown")
    for column in ("chain", "residue", "aa", "side", "bsa"):
        table.add_column(column)

    for row in residues[:_DISPLAY_CAP]:
        table.add_row(
            row["chain"],
            str(row["residue"]),
            row["aa"],
            row["side"],
            f"{row['bsa']:.2f}",
        )

    console.print(table)
    if len(residues) > _DISPLAY_CAP:
        console.print(f"... and {len(residues) - _DISPLAY_CAP} more rows (see {output})")

    console.print(f"BSA result written to {output}")


if __name__ == "__main__":
    main()
