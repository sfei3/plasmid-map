from plasmid_qc.cli import main
from plasmid_qc.diagnostics import collect_install_diagnostics


def test_collect_install_diagnostics_reports_expected_keys():
    diagnostics = collect_install_diagnostics()

    assert "python_version" in diagnostics
    assert "biopython" in diagnostics
    assert "ab1_reading_available" in diagnostics
    assert "snapgene_reading_available" in diagnostics
    assert "blastn_available" in diagnostics
    assert "package_import_status" in diagnostics


def test_check_install_flag_prints_dependency_status(capsys):
    exit_code = main(["--check-install"])
    output = capsys.readouterr().out

    assert exit_code == 0
    assert "Python version:" in output
    assert "Biopython:" in output
    assert "AB1 reading:" in output
    assert "SnapGene .dna reading:" in output
    assert "BLAST+ blastn:" in output
    assert "Package imports:" in output

