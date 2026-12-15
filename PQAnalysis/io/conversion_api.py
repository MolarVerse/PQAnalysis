"""
A module containing API functions to convert between different file formats.
"""

import codecs
import logging
import os
import shlex

import numpy as np

from beartype.typing import List

from PQAnalysis.core import Atoms, Cell, Residue, Residues
from PQAnalysis.topology import Topology
from PQAnalysis.traj import MDEngineFormat, Trajectory, TrajectoryFormat
from PQAnalysis.io.formats import ExtXYZProfile, FileWritingMode
from PQAnalysis.type_checking import runtime_type_checking
from PQAnalysis.exceptions import PQValueError
from PQAnalysis.types import PositiveReal
from PQAnalysis.utils.custom_logging import setup_logger
from PQAnalysis.utils.random import get_random_seed
from PQAnalysis import __package_name__

from .moldescriptor_reader import MoldescriptorReader
from .restart_file.exceptions import RestartFileWriterError
from .traj_file import (
    TrajectoryWriter,
    TrajectoryReader,
)
from .box_writer import BoxWriter
from .formats import BoxFileFormat
from .gen_file import (
    write_gen_file,
    read_gen_file,
)
from .restart_file.api import (
    read_restart_file,
    write_restart_file
)
from .traj_file.api import write_trajectory



logger = logging.getLogger(__package_name__).getChild("io.conversion_api")
logger = setup_logger(logger)

# traj2extxyz input formats read by the file readers of TrajectoryReader
_FILE_READER_FORMATS = (
    TrajectoryFormat.H5MD,
    TrajectoryFormat.ZARR,
    TrajectoryFormat.ASE,
)


@runtime_type_checking
def gen2xyz(
    gen_file: str,
    output: str | None = None,
    md_format: MDEngineFormat | str = MDEngineFormat.PQ,
    print_box: bool = True,
    mode: FileWritingMode | str = "w"
) -> None:
    """
    Converts a gen file to a xyz file and prints it to stdout or writes it to a file.

    Parameters
    ----------
    gen_file : str
        The gen file to be converted.
    output : str | None
        The output file. If not specified, the output is printed to stdout.
    md_format : MDEngineFormat | str, optional
        The format of the md engine for the output file. The default is MDEngineFormat.PQ.
    print_box : bool, optional
        If True, the box is not printed. If False, the box is printed. Default is False.
    mode : FileWritingMode | str, optional
        The writing mode, by default "w". The following modes are available:
        - "w": write
        - "a": append
        - "o": overwrite
    """
    system = read_gen_file(gen_file)

    if not print_box:
        system.cell = Cell()

    write_trajectory(
        system,
        output,
        engine_format=md_format,
        traj_type="xyz",
        mode=mode,
    )


@runtime_type_checking
def xyz2gen(
    xyz_file: str,
    output: str | None = None,
    periodic: bool | None = None,
    mode: FileWritingMode | str = "w",
    md_format: MDEngineFormat | str = MDEngineFormat.PQ,
) -> None:
    """
    Converts a xyz file to a gen file and prints it to stdout or writes it to a file.

    Parameters
    ----------
    xyz_file : str
        The xyz file to be converted.
    output : str | None
        The output file. If not specified, the output is printed to stdout.
    periodic : bool | None, optional
        The periodicity of the system. If True, the system is considered periodic.
        If False, the system is considered non-periodic. If None, the periodicity 
        is inferred from the system, by default None.
    mode : FileWritingMode | str, optional
        The writing mode, by default "w". The following modes are available:
        - "w": write
        - "a": append
        - "o": overwrite
    md_format : MDEngineFormat | str, optional
        The format of the md engine for the output file. The default is MDEngineFormat.PQ.
    """

    system = TrajectoryReader(
        xyz_file,
        md_format=md_format,
        traj_format="xyz",
    ).read()

    write_gen_file(
        filename=output,
        system=system[0],
        periodic=periodic,
        mode=mode,
    )


@runtime_type_checking
def rst2xyz(
    restart_file: str,
    output: str | None = None,
    print_box: bool = True,
    md_format: MDEngineFormat | str = MDEngineFormat.PQ,
    mode: FileWritingMode | str = "w"
) -> None:
    """
    Converts a restart file to a xyz file and prints it to stdout or writes it to a file.

    When the print_box flag is set to True, the box is printed as well.
    This means that after the number of atoms the box is printed in the
    same line in the format a b c alpha beta gamma.

    Parameters
    ----------
    restart_file : str
        The restart file to be converted.
    output : str | None
        The output file. If not specified, the output is printed to stdout.
    print_box : bool
        If True, the box is printed. If False, the box is not printed. Default is True.
    md_format : MDEngineFormat | str, optional
        The format of the md engine for the output file. The default is MDEngineFormat.PQ.
    mode : FileWritingMode | str, optional
        The writing mode, by default "w". The following modes are available:
        - "w": write
        - "a": append
        - "o": overwrite
    """
    system = read_restart_file(restart_file)

    if not print_box:
        system.cell = Cell()

    write_trajectory(
        system, output, engine_format=md_format, traj_type="xyz", mode=mode
    )


@runtime_type_checking
def xyz2rst(
    xyz_file: str,
    velocity_file: str | None = None,
    force_file: str | None = None,
    moldescriptor_file: str | None = None,
    randomize: float = 0.0,
    random_seed: int | None = 0,
    output: str | None = None,
    md_format: MDEngineFormat | str = MDEngineFormat.PQ,
    mode: FileWritingMode | str = "w"
) -> None:
    """
    Converts a xyz file to a restart file and prints it to stdout or writes it to a file.

    When the print_box flag is set to True, the box is printed as well.
    This means that after the number of atoms the box is printed in the
    same line in the format a b c alpha beta gamma.

    Parameters
    ----------
    xyz_file : str
        The xyz file to be converted.
    velocity_file : str | None
        The velocity file to be converted. Default is None.
    force_file : str | None
        The force file to be converted. Default is None.
    moldescriptor_file : str | None
        The moldescriptor file used to infer restart-file moltypes.
        Default is None.
    randomize : float, optional
        Randomize the atom order. Default is 0.0.
    output : str | None
        The output file. If not specified, the output is printed to stdout.
    md_format : MDEngineFormat | str, optional
        The format of the md engine for the output file. The default is MDEngineFormat.PQ.
    mode : FileWritingMode | str, optional
        The writing mode, by default "w". The following modes are available:
        - "w": write
        - "a": append
        - "o": overwrite
    """

    system = TrajectoryReader(
        xyz_file,
        md_format=md_format,
        traj_format="xyz",
    ).read()[-1]

    if velocity_file is not None:
        system.vel = TrajectoryReader(
            velocity_file,
            md_format=md_format,
            traj_format="vel",
        ).read()[-1].vel

    if force_file is not None:
        system.forces = TrajectoryReader(
            force_file,
            md_format=md_format,
            traj_format="force",
        ).read()[-1].forces

    if moldescriptor_file is not None:
        reference_residues = MoldescriptorReader(moldescriptor_file).read()
        system.topology = Topology(
            atoms=system.atoms,
            residue_ids=_infer_residue_ids_from_moldescriptor(
                system.atoms,
                reference_residues,
            ),
            reference_residues=reference_residues,
        )

    if randomize != 0.0:
        system.randomize_positions(stdev=randomize, seed=random_seed)

    write_restart_file(
        atomic_system=system,
        filename=output,
        md_engine_format=md_format,
        mode=mode,
    )


def _infer_residue_ids_from_moldescriptor(
    atoms: Atoms,
    reference_residues: Residues,
) -> np.ndarray:
    """
    Infers moltype ids from an atom sequence and moldescriptor residues.
    """
    residue_ids = []
    atom_index = 0

    while atom_index < len(atoms):
        residue = _find_next_matching_residue(
            atoms,
            reference_residues,
            atom_index,
        )

        if residue is None:
            raise RestartFileWriterError(
                "Could not infer moltype from moldescriptor at "
                f"atom index {atom_index}."
            )

        residue_ids += [residue.id] * residue.n_atoms
        atom_index += residue.n_atoms

    return np.array(residue_ids)


def _find_next_matching_residue(
    atoms: Atoms,
    reference_residues: Residues,
    atom_index: int,
) -> Residue | None:
    """
    Finds the residue matching atoms at the current atom index.
    """
    for residue in reference_residues:
        end_index = atom_index + residue.n_atoms

        if end_index > len(atoms):
            continue

        atom_elements = [atom.element for atom in atoms[atom_index:end_index]]
        if atom_elements == residue.elements:
            return residue

    return None


@runtime_type_checking
def traj2box(
    trajectory_files: List[str],
    vmd: bool,
    output: str | None = None,
    mode: FileWritingMode | str = "w"
) -> None:
    """
    Converts multiple trajectory files to a box file and 
    prints it to stdout or writes it to a file.

    Without the vmd option the output is printed in a data file format.
    The first column represents the step starting from 1, the second to fourth column
    represent the box vectors a, b, c, the fifth to seventh column represent the box angles.

    With the vmd option the output is printed in a VMD file format. Meaning the output is
    in xyz format with 8 particle entries representing the vertices of the box. The comment
    line contains the information about the box dimensions a, b and c and the box angles.

    Parameters
    ----------
    trajectory_files : list of str
        The trajectory file(s) to be converted, PQ xyz or PQ extended xyz.
    vmd : bool
        Output in VMD format.
    output : str | None, optional
        The output file. If not specified, the output is printed to stdout. Default is None.
    mode : FileWritingMode | str, optional
        The writing mode, by default "w". The following modes are available:
        - "w": write
        - "a": append
        - "o": overwrite
    """

    if vmd:
        output_format = BoxFileFormat.VMD
    else:
        output_format = BoxFileFormat.DATA

    writer = BoxWriter(filename=output, output_format=output_format, mode=mode)

    for filename in trajectory_files:
        reader = TrajectoryReader(filename)
        trajectory = reader.read()

        writer.write(trajectory, reset_counter=False)


@runtime_type_checking
def traj2qmcfc(
    trajectory_files: List[str],
    output: str | None = None,
    mode: FileWritingMode | str = "w"
) -> None:
    """
    Converts multiple trajectory files from a PQ format to a 
    QMCFC format and prints it to stdout or writes it to a file.

    Parameters
    ----------
    trajectory_files : list of str
        The trajectory file(s) to be converted.
    output : str, optional
        The output file. If not specified, the output is printed to stdout.
    mode : FileWritingMode | str, optional
        The writing mode, by default "w". The following modes are available:
        - "w": write
        - "a": append
        - "o": overwrite
    """

    writer = TrajectoryWriter(
        filename=output, engine_format="qmcfc", mode=mode
    )

    for filename in trajectory_files:
        reader = TrajectoryReader(filename)
        trajectory = reader.read()

        writer.write(trajectory)


@runtime_type_checking
def traj2extxyz(  # pylint: disable=too-many-arguments,too-many-positional-arguments
    trajectory_files: List[str],
    output: str | None = None,
    mode: FileWritingMode | str = "w",
    md_format: MDEngineFormat | str = MDEngineFormat.PQ,
    extxyz_profile: ExtXYZProfile | str = ExtXYZProfile.ASE,
    test_ratio: PositiveReal = 0.0,
) -> None:
    """
    Converts one or more PQ trajectory files to extended xyz format and
    prints it to stdout or writes it to a file.

    The input files can be PQ xyz, PQ extended xyz, H5MD (``.h5md``,
    ``.h5``), Zarr (``.zarr``) or ASE (``.traj``) trajectories. Energies,
    virials, forces, velocities and charges are converted if the input
    has them; H5MD, Zarr and ASE trajectories have no virial. Extended xyz
    input must be in PQ units (``units=pq``, as PQ writes it); a file
    without units key is read as PQ units with a warning.

    Parameters
    ----------
    trajectory_files : list of str
        The trajectory file(s) to be converted.
    output : str, optional
        The output file. If not specified, the output is printed to stdout.
    mode : FileWritingMode | str, optional
        The writing mode, by default "w". The following modes are available:
        - "w": write
        - "a": append
        - "o": overwrite
    md_format : MDEngineFormat | str, optional
        The format of the input trajectory. The default is MDEngineFormat.PQ.
    extxyz_profile : ExtXYZProfile | str, optional
        The unit convention for the extended xyz output. The default is
        ExtXYZProfile.ASE.
    test_ratio : PositiveReal, optional
        The fraction of frames, rounded up, written to ``<output>_test``
        instead of ``output``, by default 0.0 (no split). The frames are
        picked at random; set the CONSTANT_SEED environment variable for a
        reproducible split.

    Raises
    ------
    PQValueError
        If test_ratio is larger than 1, or is set without an output file,
        or if an input file is not in a supported format.
    """

    if test_ratio > 1.0 or (test_ratio > 0.0 and output is None):
        logger.error(
            (
                f"The test ratio {test_ratio} must be at most 1 and needs "
                "an output file."
            ),
            exception=PQValueError
        )

    writer = TrajectoryWriter(
        filename=output,
        mode=mode,
        extxyz_profile=extxyz_profile,
    )
    frames = []

    for filename in trajectory_files:
        reader = TrajectoryReader(
            filename,
            md_format=md_format,
            traj_format=_read_input_format(filename),
        )
        trajectory = reader.read()

        if test_ratio > 0.0:
            frames.extend(trajectory)
        else:
            writer.write(trajectory, traj_type="extxyz")

    if test_ratio > 0.0:
        train, test = _split_test_frames(frames, test_ratio)

        writer.write(Trajectory(train), traj_type="extxyz")
        TrajectoryWriter(
            filename=f"{output}_test",
            mode=mode,
            extxyz_profile=extxyz_profile,
        ).write(Trajectory(test), traj_type="extxyz")


def _split_test_frames(frames: list, test_ratio: float) -> tuple[list, list]:
    """
    Picks ceil(len(frames) * test_ratio) random test frames, seeded by
    :py:func:`PQAnalysis.utils.random.get_random_seed`.

    Parameters
    ----------
    frames : list
        The frames.
    test_ratio : float
        The fraction of test frames.

    Returns
    -------
    tuple[list, list]
        The train and the test frames, each in their input order.
    """
    n_train = len(frames) - int(np.ceil(len(frames) * test_ratio))

    indices = np.arange(len(frames))
    np.random.default_rng(seed=get_random_seed()).shuffle(indices)

    is_test = np.zeros(len(frames), dtype=bool)
    is_test[indices[n_train:]] = True

    return (
        [frame for frame, test in zip(frames, is_test) if not test],
        [frame for frame, test in zip(frames, is_test) if test],
    )


def _read_input_format(filename: str) -> TrajectoryFormat:
    """
    Detects the format of a traj2extxyz input file. H5MD, Zarr and ASE
    trajectories are detected by their extension like
    :py:class:`~PQAnalysis.io.traj_file.trajectory_reader.TrajectoryReader`
    does, text files as extended xyz or else PQ xyz.

    Parameters
    ----------
    filename : str
        The trajectory file.

    Returns
    -------
    TrajectoryFormat
        The format to read the file with.

    Raises
    ------
    PQValueError
        If the file is neither a PQ xyz, extended xyz, H5MD, Zarr nor ASE
        trajectory, or is an extended xyz file in other than PQ units.
    """
    traj_format = TrajectoryFormat.match_extension(filename)

    if traj_format in _FILE_READER_FORMATS or not os.path.exists(filename):
        return traj_format or TrajectoryFormat.XYZ

    if traj_format is not None or not _is_text_file(filename):
        logger.error(
            (
                f"{filename} cannot be converted. traj2extxyz reads PQ xyz, "
                "extended xyz, H5MD (.h5md, .h5), Zarr (.zarr) and ASE "
                "(.traj) trajectories."
            ),
            exception=PQValueError
        )

    is_extxyz, units = _read_extxyz_units(filename)

    if not is_extxyz:
        return TrajectoryFormat.XYZ

    _check_extxyz_units(filename, units)

    return TrajectoryFormat.EXTXYZ


def _is_text_file(filename: str) -> bool:
    """
    Checks whether a file is a text file and not a directory or a binary
    file, from its first kilobyte.

    Parameters
    ----------
    filename : str
        The file.

    Returns
    -------
    bool
        Whether the file is a UTF-8 text file.
    """
    if os.path.isdir(filename):
        return False

    with open(filename, "rb") as file:
        start = file.read(1024)

    try:
        # final=False accepts a character cut at the end of the kilobyte
        codecs.getincrementaldecoder("utf-8")().decode(start, final=False)
    except UnicodeDecodeError:
        return False

    return b"\0" not in start


def _read_extxyz_units(filename: str) -> tuple[bool, str | None]:
    """
    Reads whether a trajectory file is an extended xyz file and the value of
    its units key, from the comment line of the first frame.

    Parameters
    ----------
    filename : str
        The trajectory file.

    Returns
    -------
    tuple[bool, str | None]
        Whether the file is an extended xyz file, and its units or None.
    """
    with open(filename, "r", encoding="utf-8") as file:
        file.readline()
        comment = file.readline()

    is_extxyz = (
        filename.endswith((".extxyz", ".extended.xyz")) or
        "properties=" in comment.lower()
    )

    if not is_extxyz:
        return False, None

    for token in shlex.split(comment):
        key, _, value = token.partition("=")
        if key.lower() == "units":
            return True, value.lower()

    return True, None


def _check_extxyz_units(filename: str, units: str | None) -> None:
    """
    Checks that an extended xyz file is in PQ units before it is converted,
    so that no file is converted twice.

    Parameters
    ----------
    filename : str
        The trajectory file.
    units : str | None
        The value of its units key.

    Raises
    ------
    PQValueError
        If the file is in other units than PQ units.
    """
    if units is None:
        logger.warning(
            f"{filename} has no units key; it is read as PQ units."
        )
    elif units != ExtXYZProfile.PQ.value:
        logger.error(
            (
                f"{filename} is in {units} units, but only files in PQ "
                "units (units=pq) can be converted."
            ),
            exception=PQValueError
        )
