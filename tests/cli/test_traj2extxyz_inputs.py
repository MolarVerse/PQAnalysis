import numpy as np
import pytest

from PQAnalysis.cli.traj2extxyz import traj2extxyz
from PQAnalysis.exceptions import PQFileNotFoundError, PQValueError
from PQAnalysis.io import TrajectoryReader, read_trajectory
from PQAnalysis.traj import TrajectoryFormat, TrajectoryFormatError
from PQAnalysis.utils.units import eV, kcal_per_mol

from ..conftest import assert_logging_with_exception

NAMES = ["O", "H", "H"]
SPECIES = [8, 1, 1]



def _write_h5md(tmp_path):
    from ..io.test_h5mdReader import write_h5md
    return write_h5md(
        str(tmp_path / "run.h5md"), names=NAMES, species=SPECIES
    )



def _write_zarr(tmp_path):
    from ..io.test_zarrTrajReader import write_zarr
    return write_zarr(
        str(tmp_path / "run.traj.zarr"), names=NAMES, species=SPECIES
    )



def _write_ase(tmp_path):
    from ..io.test_aseTrajReader import write_traj
    return write_traj(str(tmp_path / "run.ase.traj"))



WRITERS = {"h5md": _write_h5md, "zarr": _write_zarr, "ase": _write_ase}



@pytest.fixture(name="input_file", params=list(WRITERS))
def input_file_fixture(request, tmp_path):
    return WRITERS[request.param](tmp_path)



def test_pq_profile_keeps_all_values(input_file, tmp_path):
    output = str(tmp_path / "out.extxyz")

    traj2extxyz([input_file], output=output, extxyz_profile="pq")

    expected = TrajectoryReader(input_file).read()
    converted = read_trajectory(output, traj_format=TrajectoryFormat.EXTXYZ)

    assert len(converted) == len(expected)
    for frame, reference in zip(converted, expected):
        assert frame.atoms == reference.atoms
        assert frame.cell == reference.cell
        assert np.allclose(frame.pos, reference.pos, atol=1e-9)
        assert np.allclose(frame.vel, reference.vel, atol=1e-9)
        assert np.allclose(frame.forces, reference.forces, atol=1e-9)
        assert np.allclose(frame.charges, reference.charges, atol=1e-9)
        assert np.isclose(frame.energy, reference.energy, atol=1e-9)
        assert not frame.has_virial



@pytest.mark.parametrize("profile", ["ase", "nep"])
def test_eV_profiles(input_file, tmp_path, profile):
    output = str(tmp_path / "out.extxyz")

    traj2extxyz([input_file], output=output, extxyz_profile=profile)

    expected = TrajectoryReader(input_file).read()
    converted = read_trajectory(output, traj_format=TrajectoryFormat.EXTXYZ)
    factor = eV / kcal_per_mol
    velocity_factor = 1e-15
    if profile == "ase":
        velocity_factor /= pytest.importorskip("ase.units").fs

    with open(output, "r", encoding="utf-8") as file:
        assert f"units={profile}" in file.read().splitlines()[1]

    for frame, reference in zip(converted, expected):
        assert np.allclose(frame.pos, reference.pos, atol=1e-9)
        assert np.allclose(
            frame.vel, reference.vel * velocity_factor, rtol=1e-7, atol=1e-9
        )
        assert np.allclose(
            frame.forces, reference.forces * factor, atol=1e-9
        )
        assert np.isclose(frame.energy, reference.energy * factor)



def test_ase_reads_the_output(input_file, tmp_path):
    ase_io = pytest.importorskip("ase.io")
    ase_units = pytest.importorskip("ase.units")
    output = str(tmp_path / "out.extxyz")

    traj2extxyz([input_file], output=output, extxyz_profile="ase")

    expected = TrajectoryReader(input_file).read()
    frames = ase_io.read(output, index=":")
    factor = eV / kcal_per_mol

    assert len(frames) == len(expected)
    for frame, reference in zip(frames, expected):
        assert frame.get_chemical_symbols() == ["O", "H", "H"]
        assert np.isclose(
            frame.get_potential_energy(), reference.energy * factor
        )
        assert np.allclose(
            frame.get_forces(), reference.forces * factor, atol=1e-9
        )
        assert np.allclose(
            frame.arrays["vel"] * ase_units.fs,
            reference.vel * 1e-15,
            rtol=1e-7,
            atol=1e-9,
        )



def test_test_ratio_with_mixed_inputs(tmp_path, monkeypatch):
    monkeypatch.setenv("CONSTANT_SEED", "5")
    h5md = _write_h5md(tmp_path)
    ase_traj = _write_ase(tmp_path)
    output = str(tmp_path / "train.xyz")

    traj2extxyz([h5md, ase_traj], output=output, test_ratio=0.5)

    train = read_trajectory(output, traj_format=TrajectoryFormat.EXTXYZ)
    test = read_trajectory(
        f"{output}_test", traj_format=TrajectoryFormat.EXTXYZ
    )
    n_frames = len(TrajectoryReader([h5md]).read()) + len(
        TrajectoryReader([ase_traj]).read()
    )

    assert len(test) == int(np.ceil(n_frames * 0.5))
    assert len(train) + len(test) == n_frames



def _unsupported_message(filename):
    return (
        f"{filename} cannot be converted. traj2extxyz reads PQ xyz, "
        "extended xyz, H5MD (.h5md, .h5), Zarr (.zarr) and ASE (.traj) "
        "trajectories."
    )



def _write_binary(tmp_path):
    filename = tmp_path / "run.dat"
    filename.write_bytes(b"\x89HDF\r\n\x1a\n\0\0\0")
    return str(filename)



def _write_directory(tmp_path):
    directory = tmp_path / "run"
    directory.mkdir()
    return str(directory)



def _write_velocities(tmp_path):
    filename = tmp_path / "run.vel"
    filename.write_text("1 10.0 10.0 10.0\n\nH 1.0 2.0 3.0\n")
    return str(filename)



@pytest.mark.parametrize(
    "write", [_write_binary, _write_directory, _write_velocities]
)
def test_unsupported_input(caplog, tmp_path, write):
    filename = write(tmp_path)

    assert_logging_with_exception(
        caplog,
        "io.conversion_api",
        "ERROR",
        _unsupported_message(filename),
        PQValueError,
        traj2extxyz,
        [filename],
        output=str(tmp_path / "out.extxyz"),
    )



@pytest.mark.parametrize("name", ["run.h5md", "run.xyz", "run.vel"])
def test_missing_input(tmp_path, name):
    with pytest.raises(PQFileNotFoundError):
        traj2extxyz([str(tmp_path / name)], output=str(tmp_path / "out"))



def test_text_with_cut_multibyte_character(tmp_path):
    filename = tmp_path / "run.xyz"
    # the two bytes of the e acute are bytes 1024 and 1025 of the file
    comment = "a" * 1006 + "é"
    filename.write_text(
        f"1 10.0 10.0 10.0\n{comment}\nH 1.0 2.0 3.0\n", encoding="utf-8"
    )
    output = str(tmp_path / "out.extxyz")

    traj2extxyz([str(filename)], output=output, extxyz_profile="pq")

    frame = read_trajectory(output, traj_format=TrajectoryFormat.EXTXYZ)[0]
    assert np.allclose(frame.pos, [[1.0, 2.0, 3.0]])



def test_match_extension():
    assert TrajectoryFormat.match_extension("a.ase.traj") is TrajectoryFormat.ASE
    assert TrajectoryFormat.match_extension("a.traj.zarr/") is TrajectoryFormat.ZARR
    assert TrajectoryFormat.match_extension("a.h5") is TrajectoryFormat.H5MD
    assert TrajectoryFormat.match_extension("a.xyz") is None


def test_infer_format_from_unknown_extension(caplog):
    assert_logging_with_exception(
        caplog,
        "TrajectoryFormat",
        "ERROR",
        "Could not infer the trajectory format from the file "
        "extension of the file a.unknown.",
        TrajectoryFormatError,
        TrajectoryFormat.infer_format_from_extension,
        "a.unknown",
    )
