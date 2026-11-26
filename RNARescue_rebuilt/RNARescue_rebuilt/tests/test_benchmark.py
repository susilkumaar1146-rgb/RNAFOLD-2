from pathlib import Path

from bench import benchmark


def test_built_in_references_verify():
    for ref in benchmark.references():
        assert benchmark.verify(ref) == [], ref.name


def test_run_writes_csv_to_given_folder(tmp_path: Path):
    out = benchmark.run(results_dir=tmp_path, with_timing=False)
    assert out["problems"] == {}
    assert out["rows"] and out["summary"]
    assert (tmp_path / "per_structure.csv").exists()
    assert (tmp_path / "summary.csv").exists()
    for row in out["rows"]:
        for key in ("sensitivity", "ppv", "f1", "mcc"):
            if row[key] is not None:
                assert -1.0 <= row[key] <= 1.0, key
        assert row["reference_energy"] is not None
