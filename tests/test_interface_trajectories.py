from pathlib import Path

import pytest

from tools.interface_trajectories import check_trajectory, trajectory_summary


def test_backend_and_tolerance_are_observed(tmp_path):
    folder = tmp_path / "native" / "interfaces"
    folder.mkdir(parents=True)
    log = "build_s=40 allocated=100 backend=interfaces 1e-6 1e-12\n"
    for t, n in [(60, 2), (3600, 61), (86400, 1441), (345600, 5761)]:
        log += f"duration_s={t} solve_s=20 samples={n}\n"
        for kind in ("states", "flux"):
            (folder / f"{kind}_{t}.csv").write_text("data")
    check_trajectory(tmp_path, "native-interfaces", log)
    with pytest.raises(ValueError, match="backend"):
        check_trajectory(tmp_path, "native-interfaces", log.replace("interfaces", "legacy"))
    with pytest.raises(ValueError, match="tolerances"):
        check_trajectory(tmp_path, "native-noise", log.replace("interfaces", "legacy"))
    with pytest.raises(ValueError, match="grid"):
        check_trajectory(tmp_path, "native-interfaces", log.replace("5761", "5760"))
    (folder / "withdrawals_60.csv").touch()
    with pytest.raises(ValueError, match="withdrawal"):
        check_trajectory(tmp_path, "native-interfaces", log)


@pytest.fixture
def trajectories(tmp_path: Path) -> Path:
    metrics = (
        "species,scale,noise,limit,error,pass,legacy_peak,legacy_peak_s,"
        "noise_peak,noise_peak_s,interfaces_peak,interfaces_peak_s\n"
        "O3,1,0,1e-5,1e-6,True,1,0,1,0,1,0\n"
        "HBr,0,2e-11,1e-10,5e-11,True,0,0,0,0,0,0\n"
        + "".join(f"X{i},0,0,1e-11,0,True,0,0,0,0,0,0\n" for i in range(361))
    )
    integrals = "yaml_index,source,batch,legacy,noise,interfaces\n" + "".join(
        f"{i},R{i}.c1,G1,0,0,0\n" for i in range(1, 124)
    )
    for variant in ("bath", "native"):
        directory = tmp_path / variant
        directory.mkdir()
        for seconds in (60, 3600, 86400, 345600):
            (directory / f"metrics_{seconds}.csv").write_text(metrics)
            (directory / f"integrals_{seconds}.csv").write_text(integrals)
    return tmp_path


def test_all_horizons_rank_by_scaled_error(trajectories):
    assert trajectory_summary(trajectories) == [
        dict(variant=variant, seconds=seconds, species=363, channels=123,
             worst_species="HBr", max_ratio=0.5)
        for variant in ("bath", "native")
        for seconds in (60, 3600, 86400, 345600)
    ]


@pytest.mark.parametrize(("table", "before", "after"), [
    ("metrics", "HBr,", "O3,"),
    ("metrics", "HBr,", "New,"),
    ("metrics", "1e-10,5e-11", "1e-7,5e-11"),
    ("metrics", "5e-11,True", "2e-10,True"),
    ("metrics", "5e-11,True", "-5e-11,True"),
    ("metrics", "5e-11,True", "nan,True"),
    ("metrics", "5e-11,True", "5e-11,False"),
    ("metrics", "5e-11,True,0,0", "5e-11,True,inf,0"),
    ("metrics", "X360,0,0,1e-11,0,True,0,0,0,0,0,0\n", ""),
    ("integrals", "1,R1.c1", "2,R1.c1"),
    ("integrals", "1,R1.c1", "1,R2.c1"),
    ("integrals", "1,R1.c1", "1,R999.c1"),
    ("integrals", "1,R1.c1,G1,0,0,0\n", ""),
    ("integrals", "G1,0,0,0", "G1,0,inf,0"),
])
def test_corrupt_evidence_fails(trajectories, table, before, after):
    path = trajectories / "native" / f"{table}_345600.csv"
    path.write_text(path.read_text().replace(before, after, 1))
    with pytest.raises(ValueError, match=path.name):
        trajectory_summary(trajectories)


def test_missing_evidence_fails(trajectories):
    (trajectories / "bath" / "metrics_3600.csv").unlink()
    with pytest.raises(FileNotFoundError, match="metrics_3600.csv"):
        trajectory_summary(trajectories)
