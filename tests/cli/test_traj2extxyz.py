from unittest import mock

import numpy as np
import pytest

from PQAnalysis.cli.traj2extxyz import Traj2ExtXYZCLI, main, traj2extxyz
from PQAnalysis.cli.main import main as pqanalysis_main
from PQAnalysis.core import Atom, Cell
from PQAnalysis.io import read_trajectory
from PQAnalysis.io.conversion_api import _split_test_frames
from PQAnalysis.traj import TrajectoryFormat

from PQAnalysis.exceptions import PQValueError
from PQAnalysis.utils.units import eV, kcal_per_mol

from . import ArgparseNamespace
from ..conftest import assert_logging, assert_logging_with_exception



def _write_pq_xyz(filename: str) -> None:
    with open(filename, "w", encoding="utf-8") as file:
        print("2 10.0 11.0 12.0 90.0 90.0 90.0", file=file)
        print("", file=file)
        print("H 0.0 0.0 0.0", file=file)
        print("O 0.0 0.0 1.0", file=file)


def _assert_extxyz_output(filename: str) -> None:
    from ase.io import read as ase_read

    with open(filename, "r", encoding="utf-8") as file:
        lines = file.read().splitlines()

    assert lines[0] == "2"
    assert "Lattice=" in lines[1]
    assert 'Properties="species:S:1:pos:R:3"' in lines[1]

    trajectory = read_trajectory(filename, traj_format=TrajectoryFormat.EXTXYZ)
    frame = trajectory[0]

    assert frame.atoms == [Atom("h"), Atom("o")]
    assert np.allclose(frame.pos, [[0.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
    assert frame.cell == Cell(10.0, 11.0, 12.0)

    ase_frame = ase_read(filename, index=0)
    assert ase_frame.get_chemical_symbols() == ["H", "O"]
    assert np.allclose(ase_frame.cell.lengths(), [10.0, 11.0, 12.0])


@pytest.mark.usefixtures("tmpdir")
def test_traj2extxyz():
    _write_pq_xyz("input.xyz")

    traj2extxyz(["input.xyz"], output="output.extxyz")

    _assert_extxyz_output("output.extxyz")


@pytest.mark.usefixtures("tmpdir")
def test_main():
    _write_pq_xyz("input.xyz")

    main_traj2extxyz()


@pytest.mark.usefixtures("tmpdir")
def test_pqanalysis_main():
    _write_pq_xyz("input.xyz")

    main_pqanalysis_traj2extxyz()


def test_run_passes_extxyz_profile():
    args = ArgparseNamespace(
        trajectory_file=["input.xyz"],
        output="output.extxyz",
        engine="PQ",
        mode="w",
        extxyz_profile="pq",
        test_ratio=0.25,
    )

    with mock.patch("PQAnalysis.cli.traj2extxyz.traj2extxyz") as convert:
        Traj2ExtXYZCLI.run(args)

    convert.assert_called_once_with(
        ["input.xyz"],
        "output.extxyz",
        "w",
        "PQ",
        "pq",
        0.25,
    )


@mock.patch(
    "argparse.ArgumentParser.parse_args",
    return_value=ArgparseNamespace(
        trajectory_file=["input.xyz"],
        output="output.extxyz",
        engine="PQ",
        mode="w",
        extxyz_profile="ase",
        test_ratio=0.0,
        log_file=None,
        logging_level="INFO",
    )
)
def main_traj2extxyz(mock_args):
    assert Traj2ExtXYZCLI.program_name() == "traj2extxyz"

    main()

    _assert_extxyz_output("output.extxyz")


@mock.patch(
    "argparse.ArgumentParser.parse_args",
    return_value=ArgparseNamespace(
        cli_command="traj2extxyz",
        trajectory_file=["input.xyz"],
        output="output.extxyz",
        engine="PQ",
        mode="w",
        extxyz_profile="ase",
        test_ratio=0.0,
        log_file=None,
        logging_level="INFO",
    )
)
def main_pqanalysis_traj2extxyz(mock_args):
    pqanalysis_main()

    _assert_extxyz_output("output.extxyz")


def _write_pq_extxyz(filename: str, units: str | None = "pq") -> None:
    units_key = f" units={units}" if units is not None else ""
    with open(filename, "w", encoding="utf-8") as file:
        print("2", file=file)
        print(
            'Lattice="10 0 0 0 11 0 0 0 12" '
            "Properties=species:S:1:pos:R:3:vel:R:3:forces:R:3:charge:R:1 "
            f'pbc="T T T" step=10 energy=-1.5{units_key}',
            file=file,
        )
        print(
            "H 0.0 0.0 0.0 1.0e13 2.0e13 3.0e13 0.5 0.0 0.0 0.41", file=file
        )
        print(
            "O 0.0 0.0 1.0 4.0e13 5.0e13 6.0e13 -0.5 0.0 0.0 -0.82",
            file=file,
        )


@pytest.mark.usefixtures("tmpdir")
def test_traj2extxyz_converts_pq_extxyz_to_ase_units():
    from ase.io import read as ase_read
    from ase.units import fs

    _write_pq_extxyz("run.extxyz")

    traj2extxyz(["run.extxyz"], output="ase.extxyz", extxyz_profile="ase")

    with open("ase.extxyz", "r", encoding="utf-8") as file:
        assert "units=ase" in file.read().splitlines()[1]

    frame = ase_read("ase.extxyz", index=0)
    factor = eV / kcal_per_mol

    assert np.isclose(frame.get_potential_energy(), -1.5 * factor)
    assert np.allclose(frame.get_forces()[0], [0.5 * factor, 0.0, 0.0])
    assert np.allclose(
        frame.arrays["vel"][1],
        np.array([4.0e13, 5.0e13, 6.0e13]) * 1e-15 / fs,
        rtol=1e-7,
    )
    assert np.allclose(frame.cell.lengths(), [10.0, 11.0, 12.0])


@pytest.mark.usefixtures("tmpdir")
def test_traj2extxyz_warns_without_units(caplog):
    _write_pq_extxyz("run.extxyz", units=None)

    assert_logging(
        caplog,
        "io.conversion_api",
        "WARNING",
        "run.extxyz has no units key; it is read as PQ units.",
        traj2extxyz,
        ["run.extxyz"],
        output="nep.extxyz",
        extxyz_profile="nep",
    )

    with open("nep.extxyz", "r", encoding="utf-8") as file:
        assert "units=nep" in file.read().splitlines()[1]


@pytest.mark.usefixtures("tmpdir")
def test_traj2extxyz_rejects_converted_files(caplog):
    _write_pq_extxyz("ase.extxyz", units="ase")

    assert_logging_with_exception(
        caplog,
        "io.conversion_api",
        "ERROR",
        (
            "ase.extxyz is in ase units, but only files in PQ units "
            "(units=pq) can be converted."
        ),
        PQValueError,
        traj2extxyz,
        ["ase.extxyz"],
        output="twice.extxyz",
    )


@pytest.mark.parametrize(("n_frames", "ratio", "n_test"), [(10, 0.25, 3), (4, 1.0, 4)])
def test_split_test_frames(monkeypatch, n_frames, ratio, n_test):
    monkeypatch.setenv("CONSTANT_SEED", "7")

    train, test = _split_test_frames(list(range(n_frames)), ratio)

    indices = np.arange(n_frames)
    np.random.default_rng(seed=7).shuffle(indices)
    assert test == sorted(indices[n_frames - n_test:])
    assert train == sorted(indices[:n_frames - n_test])


def _write_pq_xyz_frames(filename: str, n_frames: int) -> None:
    with open(filename, "w", encoding="utf-8") as file:
        for i in range(n_frames):
            print("1 10.0 10.0 10.0 90.0 90.0 90.0", file=file)
            print("", file=file)
            print(f"H {float(i)} 0.0 0.0", file=file)


@pytest.mark.usefixtures("tmpdir")
def test_traj2extxyz_test_ratio_splits_frames(monkeypatch):
    monkeypatch.setenv("CONSTANT_SEED", "3")
    _write_pq_xyz_frames("a.xyz", 3)
    _write_pq_xyz_frames("b.xyz", 2)

    traj2extxyz(["a.xyz", "b.xyz"], output="train.xyz", test_ratio=0.4)

    train = read_trajectory("train.xyz", traj_format=TrajectoryFormat.EXTXYZ)
    test = read_trajectory("train.xyz_test", traj_format=TrajectoryFormat.EXTXYZ)
    expected = _split_test_frames([0.0, 1.0, 2.0, 0.0, 1.0], 0.4)

    assert [f.pos[0][0] for f in train] == expected[0]
    assert [f.pos[0][0] for f in test] == expected[1]


@pytest.mark.parametrize(("output", "ratio"), [("out.xyz", 1.5), (None, 0.5)])
def test_traj2extxyz_rejects_bad_test_ratio(caplog, output, ratio):
    assert_logging_with_exception(
        caplog,
        "io.conversion_api",
        "ERROR",
        f"The test ratio {ratio} must be at most 1 and needs an output file.",
        PQValueError,
        traj2extxyz,
        ["input.xyz"],
        output=output,
        test_ratio=ratio,
    )


# not symmetric, as the virial of rigid or constrained molecules
PQ_VIRIAL = np.array(
    [[1.0, 2.0, 3.0], [-4.0, 5.0, 6.0], [7.0, -8.0, 9.0]]
)


def _write_pq_virial_run(name: str) -> None:
    virial = " ".join(f"{value}" for value in PQ_VIRIAL.flatten())
    with open(f"{name}.extxyz", "w", encoding="utf-8") as file:
        print("1", file=file)
        print(
            'Lattice="10 0 0 0 11 0 0 0 12" '
            "Properties=species:S:1:pos:R:3:forces:R:3 "
            f'pbc="T T T" step=1 energy=-1.5 virial="{virial}" units=pq',
            file=file,
        )
        print("H 0.0 0.0 0.0 0.5 0.0 0.0", file=file)

    with open(f"{name}.vir", "w", encoding="utf-8") as file:
        print(f"1 {virial}", file=file)


@pytest.mark.usefixtures("tmpdir")
def test_pq_extxyz_virial_is_the_vir_tensor():
    from PQAnalysis.io.virial.api import read_virial_file

    _write_pq_virial_run("run")

    frame = read_trajectory("run.extxyz", traj_format=TrajectoryFormat.EXTXYZ)[0]

    assert np.array_equal(frame.virial, PQ_VIRIAL)
    assert np.array_equal(frame.virial, read_virial_file("run.vir")[0])


@pytest.mark.usefixtures("tmpdir")
def test_virial_order_of_the_profiles():
    from ase.io import read as ase_read

    _write_pq_virial_run("run")
    factor = eV / kcal_per_mol

    for profile in ("pq", "ase", "nep"):
        traj2extxyz(
            ["run.extxyz"], output=f"{profile}.xyz", extxyz_profile=profile
        )

    def written(filename):
        with open(filename, "r", encoding="utf-8") as file:
            comment = file.read().splitlines()[1]
        return np.array(comment.split('virial="')[1].split('"')[0].split(), float)

    # GPUMD reads xx xy xz yx yy yz zx zy zz
    assert np.allclose(written("nep.xyz"), PQ_VIRIAL.flatten() * factor)
    assert np.allclose(written("pq.xyz"), PQ_VIRIAL.flatten())
    assert np.allclose(
        ase_read("ase.xyz", index=0).info["virial"], PQ_VIRIAL * factor
    )

    for profile in ("pq", "ase", "nep"):
        frame = read_trajectory(
            f"{profile}.xyz", traj_format=TrajectoryFormat.EXTXYZ
        )[0]
        expected = PQ_VIRIAL if profile == "pq" else PQ_VIRIAL * factor
        assert np.allclose(frame.virial, expected)
