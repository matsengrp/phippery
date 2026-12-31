"""
Unit tests for the phippery command line interface.
"""

from click.testing import CliRunner

from sim_test_generator import make_hardcoded_ds

from phippery.cli import cli
from phippery.utils import load
from phippery.utils import to_wide_csv


def test_load_from_csv(tmp_path):
    """assert that load-from-csv restores a dataset written by to_wide_csv"""

    ds = make_hardcoded_ds()
    prefix = tmp_path / "test"
    output = tmp_path / "out.phip"
    to_wide_csv(ds, prefix)

    result = CliRunner().invoke(
        cli,
        [
            "load-from-csv",
            "--sample_table", f"{prefix}_sample_annotation_table.csv",
            "--peptide_table", f"{prefix}_peptide_annotation_table.csv",
            "--counts_matrix", f"{prefix}_counts.csv",
            "--output", str(output),
        ],
        catch_exceptions=False,
    )

    assert result.exit_code == 0
    assert load(output).equals(ds)
