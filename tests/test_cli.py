import json
from pathlib import Path

from click.testing import CliRunner

from histo_sasa.cli import main
from histo_sasa.core import bsa

FIXTURE = Path(__file__).parent / "fixtures" / "8gvi_1_aligned_renumbered.pdb"


def test_cli_writes_json_matching_library(tmp_path):
    output = tmp_path / "bsa.json"
    runner = CliRunner()
    result = runner.invoke(
        main,
        [str(FIXTURE), "--query", "A:105-117", "--target", "H", "--output", str(output)],
    )
    assert result.exit_code == 0, result.output
    assert output.exists()

    written = json.loads(output.read_text())
    expected = bsa(FIXTURE, "A:105-117", "H")
    assert written == expected
    assert str(written["total"]) in result.output or f"{written['total']:.2f}" in result.output


def test_cli_missing_required_option_errors():
    runner = CliRunner()
    result = runner.invoke(main, [str(FIXTURE), "--target", "H", "--output", "out.json"])
    assert result.exit_code != 0
    assert "query" in result.output.lower()


def test_cli_unknown_chain_errors_gracefully(tmp_path):
    output = tmp_path / "bsa.json"
    runner = CliRunner()
    result = runner.invoke(
        main,
        [str(FIXTURE), "--query", "A:105-117", "--target", "ZZ", "--output", str(output)],
    )
    assert result.exit_code != 0
    assert not output.exists()


def test_cli_overlapping_selectors_errors_gracefully(tmp_path):
    output = tmp_path / "bsa.json"
    runner = CliRunner()
    result = runner.invoke(
        main,
        [str(FIXTURE), "--query", "A:105-117", "--target", "A:110-120", "--output", str(output)],
    )
    assert result.exit_code != 0
    assert not output.exists()
