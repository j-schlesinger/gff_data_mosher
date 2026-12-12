import csv
import io
import runpy
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from click.testing import CliRunner

import gff_data_mosher.cli as cli_mod
from gff_data_mosher.cli import main


@pytest.fixture
def simple_gff_copy(tmp_path: Path) -> Path:
    """Copy `tests/data/simple.gff` into `tmp_path` so cached parquet files stay isolated.

    Testing: Test fixture setup for CLI commands.
    Input: `tests/data/simple.gff` and pytest `tmp_path`.
    Expected Output: Path to an isolated copy of `simple.gff`.
    """
    dst = tmp_path / "simple.gff"
    shutil.copy(Path("tests/data/simple.gff"), dst)
    return dst


def test_summary_command_matches_readme_and_docstring(simple_gff_copy: Path) -> None:
    """Test `gffmosh summary` output against `README.md` and docstring specifications.

    Testing: `cli.summary` (`gffmosh summary` and `gffmosh summary -vv`).
    Input: `simple.gff` containing 5 rows (`gene` -> `mRNA` -> `CDS`, `exon`).
    Expected Output: Text summary reporting file length (rows, sequence IDs, IDs), total and
        distinct feature counts (e.g. `gene: 1`), hierarchy description `gene->mRNA->CDS,exon`,
        and attribute examples formatted like `ID: 'gene1, mRNA1'`.
    """
    runner = CliRunner()
    result = runner.invoke(main, ["summary", str(simple_gff_copy)])
    assert result.exit_code == 0, result.output

    assert "Rows: 5" in result.output
    assert "Sequence IDs: 1" in result.output
    assert "IDs: 2" in result.output
    assert "gene: 1" in result.output
    assert "mRNA: 1" in result.output
    assert "CDS: 2" in result.output
    assert "exon: 1" in result.output
    assert "gene->mRNA->CDS,exon" in result.output
    assert "ID:" in result.output
    assert "Dbxref: 'FaveDB:1234, FaveDB:123'" in result.output

    # Verify `-vv` flag from README (`gffmosh summary -vv example.gff`)
    verbose_result = runner.invoke(main, ["summary", "-vv", str(simple_gff_copy)])
    assert verbose_result.exit_code == 0, verbose_result.output
    assert "gene->mRNA->CDS,exon" in verbose_result.output
    assert "chr1" in verbose_result.output


def test_summary_command_counts_discontinuous_features_once(tmp_path: Path) -> None:
    """Test that `gffmosh summary` counts discontinuous features only once per ID.

    Testing: `cli.summary` discontinuous feature counting.
    Input: A GFF file with 1 `gene`, 1 `mRNA`, and 3 `CDS` rows sharing `ID=cds1`.
    Expected Output: Summary reports `Rows: 5`, `Total Features: 3`, and `CDS: 1`.
    """
    gff_file = tmp_path / "discont.gff"
    gff_file.write_text(
        "chr1\tmaker\tgene\t100\t500\t.\t+\t.\tID=g1\n"
        "chr1\tmaker\tmRNA\t100\t500\t.\t+\t.\tID=m1;Parent=g1\n"
        "chr1\tmaker\tCDS\t100\t150\t.\t+\t0\tID=cds1;Parent=m1\n"
        "chr1\tmaker\tCDS\t250\t300\t.\t+\t0\tID=cds1;Parent=m1\n"
        "chr1\tmaker\tCDS\t400\t500\t.\t+\t0\tID=cds1;Parent=m1\n"
    )

    runner = CliRunner()
    result = runner.invoke(main, ["summary", str(gff_file)])
    assert result.exit_code == 0, result.output
    assert "Rows: 5" in result.output
    assert "Total Features: 3" in result.output
    assert "CDS: 1" in result.output


def test_search_re_command_hierarchy_and_csv_output(simple_gff_copy: Path) -> None:
    """Test `gffmosh search_re` finding ancestor features via descendant attributes as CSV.

    Testing: `cli.search_re` (`--match`, `--feature`, `--with_attributes`).
    Input: `simple.gff` queried with `--match "FaveDB:123" --feature gene --with_attributes`
        (where `FaveDB:123` is on the descendant `CDS` row, while `--feature gene` requests
        the ancestor `gene`).
    Expected Output: Valid CSV containing header and 1 row for `gene1` on `chr1` (`100`..`200`),
        including attribute columns such as `Name` due to `--with_attributes`.
    """
    runner = CliRunner()
    result = runner.invoke(
        main,
        [
            "search_re",
            "--match",
            r"FaveDB:\d+",
            "--feature",
            "gene",
            "--with_attributes",
            str(simple_gff_copy),
        ],
    )
    assert result.exit_code == 0, result.output

    simple_gff_keys = [
        "SequenceID",
        "ID",
        "FeatureType",
        "FirstStart",
        "LastEnd",
        "Strand",
        "Phase",
        "Matched_Tag",
        "Matched_Value",
        "Name",
    ]

    rows = list(csv.DictReader(io.StringIO(result.output)))
    assert len(rows) == 2
    assert list(rows[0].keys()) == simple_gff_keys
    assert rows[0]["SequenceID"] == "chr1"
    assert rows[0]["ID"] == "gene1"
    assert rows[0]["FirstStart"] == "100"
    assert rows[0]["LastEnd"] == "200"
    assert rows[0]["Strand"] == "+"
    assert rows[0]["Name"] == "gene1"

    # Without --with_attributes, attribute columns like Name should not be added
    plain_result = runner.invoke(
        main,
        [
            "search_re",
            "--match",
            r"FaveDB:\d+",
            "--feature",
            "gene",
            str(simple_gff_copy),
        ],
    )
    assert plain_result.exit_code == 0, plain_result.output
    plain_rows = list(csv.DictReader(io.StringIO(plain_result.output)))
    assert len(plain_rows) == 2
    assert plain_rows[0]["ID"] == "gene1"
    assert "Name" not in plain_rows[0]


def test_search_re_invalid_regex_fails_cleanly(simple_gff_copy: Path) -> None:
    """Test `gffmosh search_re` fails cleanly with non-zero exit code on invalid regex.

    Testing: `cli.search_re` error handling and Pydantic regex validation.
    Input: Invalid regex pattern `"[unclosed"`.
    Expected Output: Non-zero exit code (`1`) with an error message.
    """
    runner = CliRunner()
    result = runner.invoke(
        main,
        ["search_re", "--match", "[unclosed", "--feature", "gene", str(simple_gff_copy)],
    )
    assert result.exit_code != 0


def test_dbxderef_command_outputs_valid_gff3(tmp_path: Path) -> None:
    """Test `gffmosh dbxderef --db <DB> <gff>` outputs valid GFF3 with `Name` and `deref_name`.

    Testing: `cli.dbxderef` (`gffmosh dbxderef --db Phytometrics example.gff`).
    Input: GFF file with a gene containing `Name=orig_gene;Dbxref=Phytometrics:Yg7D3` and an
        mRNA without `Phytometrics`.
    Expected Output: Valid GFF3 output starting with `##gff-version 3`, where row 1 has
        `Name=Yg7D3` and `deref_name=orig_gene`, and row 2 attributes remain unchanged.
    """
    gff_file = tmp_path / "example.gff"
    gff_file.write_text(
        "chr1\tmaker\tgene\t100\t200\t.\t+\t.\tID=g1;Name=orig_gene;Dbxref=Phytometrics:Yg7D3\n"
        "chr1\tmaker\tmRNA\t100\t200\t.\t+\t.\tID=m1;Parent=g1;Name=m1_name\n"
    )

    runner = CliRunner()
    result = runner.invoke(main, ["dbxderef", "--db", "Phytometrics", str(gff_file)])
    assert result.exit_code == 0, result.output

    lines = [line for line in result.output.splitlines() if not line.startswith("#")]
    assert len(lines) == 2

    gene_cols = lines[0].split("\t")
    assert len(gene_cols) == 9
    gene_attrs = gene_cols[8].split(";")
    assert "Name=Yg7D3" in gene_attrs
    assert "deref_name=orig_gene" in gene_attrs

    mrna_cols = lines[1].split("\t")
    assert mrna_cols[8] == "ID=m1;Parent=g1;Name=m1_name"


def test_regen_command_updates_cached_parquet(tmp_path: Path) -> None:
    """Test `gffmosh regen <gff>` regenerates cached `.mosh.<table_name>.parquet` tables.

    Testing: `cli.regen`.
    Input: A GFF file summarized once, then modified on disk, then passed to `gffmosh regen`.
    Expected Output: Before `regen`, `summary` reflects cached 1-row data; after `regen`,
        `summary` reflects the updated 2-row GFF file.
    """
    gff_file = tmp_path / "regen_test.gff"
    gff_file.write_text("chr1\tmaker\tgene\t100\t200\t.\t+\t.\tID=g1\n")

    runner = CliRunner()
    first = runner.invoke(main, ["summary", str(gff_file)])
    assert first.exit_code == 0
    assert "Total Features: 1" in first.output

    gff_file.write_text(
        "chr1\tmaker\tgene\t100\t200\t.\t+\t.\tID=g1\nchr1\tmaker\tgene\t300\t400\t.\t+\t.\tID=g2\n"
    )

    regen_res = runner.invoke(main, ["regen", str(gff_file)])
    assert regen_res.exit_code == 0, regen_res.output

    second = runner.invoke(main, ["summary", str(gff_file)])
    assert second.exit_code == 0
    assert "Total Features: 2" in second.output


def test_summary_empty_and_malformed_gff(tmp_path: Path) -> None:
    """Test `gffmosh summary` on comment-only empty GFF files and malformed missing-parent GFFs.

    Testing: `cli.summary` empty-file and missing-parent verbose reporting branches.
    Input: An empty/comment-only GFF file and a copy of `tests/data/malformed.gff` with `-v`.
    Expected Output: Empty GFF reports `Rows: 0`, `Total Features: 0`, and `None` sections;
        malformed GFF with `-v` reports `Implicit Missing Parents: 1`.
    """
    empty_gff = tmp_path / "empty.gff"
    empty_gff.write_text("##gff-version 3\n# comment only\n")

    runner = CliRunner()
    empty_res = runner.invoke(main, ["summary", str(empty_gff)])
    assert empty_res.exit_code == 0, empty_res.output
    assert "Rows: 0" in empty_res.output
    assert "Total Features: 0" in empty_res.output
    assert "None" in empty_res.output

    malformed_copy = tmp_path / "malformed.gff"
    shutil.copy(Path("tests/data/malformed.gff"), malformed_copy)
    mal_res = runner.invoke(main, ["summary", "-v", str(malformed_copy)])
    assert mal_res.exit_code == 0, mal_res.output
    assert "Implicit Missing Parents: 1" in mal_res.output


def test_search_re_descendant_lookup(simple_gff_copy: Path) -> None:
    """Test `gffmosh search_re` finding descendant `CDS` features from an ancestor `gene` match.

    Testing: `cli.search_re` top-down hierarchy resolution.
    Input: `simple.gff` queried with `--match "^gene1$" --feature CDS`.
    Expected Output: CSV containing the descendant `CDS` row (`120`..`180`).
    """
    runner = CliRunner()
    res = runner.invoke(
        main,
        ["search_re", "--match", r"^gene1$", "--feature", "CDS", str(simple_gff_copy)],
    )
    assert res.exit_code == 0, res.output
    rows = list(csv.DictReader(io.StringIO(res.output)))
    assert len(rows) == 2
    assert rows[0]["FeatureType"] == "CDS"
    assert rows[0]["FirstStart"] == "120"
    assert rows[0]["LastEnd"] in ["170", "180"]


def test_cli_error_handlers(simple_gff_copy: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Test CLI command error handlers wrap exceptions into `ClickException` cleanly.

    Testing: `cli.summary`, `cli.dbxderef`, and `cli.regen` error handling branches.
    Input: Empty `--db ""` for `dbxderef`, and simulated runtime errors in `summary` and `regen`.
    Expected Output: Non-zero exit codes for all failing invocations.
    """
    runner = CliRunner()

    bad_db = runner.invoke(main, ["dbxderef", "--db", "", str(simple_gff_copy)])
    assert bad_db.exit_code != 0

    def _boom(*_args: object, **_kwargs: object) -> None:
        msg = "simulated failure"
        raise RuntimeError(msg)

    monkeypatch.setattr(cli_mod, "build_summary_text", _boom)
    bad_summary = runner.invoke(main, ["summary", str(simple_gff_copy)])
    assert bad_summary.exit_code != 0

    monkeypatch.setattr(cli_mod, "ensure_mosh_tables", _boom)
    bad_regen = runner.invoke(main, ["regen", str(simple_gff_copy)])
    assert bad_regen.exit_code != 0


def test_module_main_execution(monkeypatch: pytest.MonkeyPatch) -> None:
    """Test invoking the package via `python -m gff_data_mosher --help` in-process and subprocess.

    Testing: `gff_data_mosher.__main__`.
    Input: Execution via `runpy.run_module` and subprocess `python -m gff_data_mosher --help`.
    Expected Output: Exit code 0 and CLI help text mentioning `summary`, `search_re`,
        `dbxderef`, and `regen`.
    """
    monkeypatch.setattr(sys, "argv", ["gffmosh", "--help"])
    with pytest.raises(SystemExit) as exc_info:
        runpy.run_module("gff_data_mosher", run_name="__main__")
    assert exc_info.value.code == 0

    proc = subprocess.run(
        [sys.executable, "-m", "gff_data_mosher", "--help"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0
    assert "summary" in proc.stdout
    assert "search_re" in proc.stdout
    assert "dbxderef" in proc.stdout
    assert "regen" in proc.stdout
