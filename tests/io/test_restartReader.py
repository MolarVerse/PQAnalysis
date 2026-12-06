import pytest
import numpy as np

from . import pytestmark

from PQAnalysis.io import RestartFileReader
from PQAnalysis.io.restart_file.exceptions import RestartFileReaderError
from PQAnalysis.traj import MDEngineFormat
from PQAnalysis.core import Atom, Cell, Residue, Element
from PQAnalysis.exceptions import PQFileNotFoundError



class Test_RestartFileReader:

    @pytest.mark.parametrize(
        "example_dir", ["readRestartFile"], indirect=False
    )
    def test__init__(self, test_with_data_dir):
        with pytest.raises(PQFileNotFoundError) as exception:
            RestartFileReader("tmp")
        assert str(exception.value) == "File tmp not found."

        filename = "md-01.rst"

        reader = RestartFileReader(filename)
        assert reader.filename == filename
        assert reader.md_engine_format == MDEngineFormat.PQ
        assert reader.moldescriptor_filename == None
        assert reader.reference_residues == None

        reader = RestartFileReader(
            filename,
            md_engine_format="qmcfc",
            moldescriptor_filename="moldescriptor.dat",
        )
        assert reader.filename == filename
        assert reader.md_engine_format == MDEngineFormat.QMCFC
        assert reader.moldescriptor_filename == "moldescriptor.dat"
        assert reader.reference_residues == None

        residue = Residue("H2O", 1, 0, Element("Ar"), 1, 0)
        reader = RestartFileReader(
            filename, md_engine_format="qmcfc", reference_residues=[residue]
        )
        assert reader.filename == filename
        assert reader.md_engine_format == MDEngineFormat.QMCFC
        assert reader.moldescriptor_filename == None
        assert reader.reference_residues == [residue]

        with pytest.raises(RestartFileReaderError) as exception:
            RestartFileReader(
                filename,
                md_engine_format="qmcfc",
                moldescriptor_filename="moldescriptor.dat",
                reference_residues=[residue]
            )
        assert str(
            exception.value
        ) == "Both moldescriptor_filename and reference_residues are given. They are mutually exclusive."

    def test__parse_box(self):
        line = ["box"]
        assert RestartFileReader._parse_box(line) == Cell()

        line = ["box", "1.0", "2.0", "3.0"]
        assert RestartFileReader._parse_box(line) == Cell(1.0, 2.0, 3.0)

        line = ["box", "1.0", "2.0", "3.0", "90.0", "90.0", "120.0"]
        assert RestartFileReader._parse_box(line) == Cell(
            1.0, 2.0, 3.0, 90.0, 90.0, 120.0
        )

        with pytest.raises(RestartFileReaderError) as exception:
            line = ["box", "1.0", "2.0"]
            RestartFileReader._parse_box(line)
        assert str(exception.value) == "Invalid number of arguments for box: 3"

    def test__parse_atoms(self):
        with pytest.raises(RestartFileReaderError) as exception:
            lines = []
            RestartFileReader._parse_atoms(lines, Cell())
        assert str(exception.value) == "No atoms found in restart file."

        with pytest.raises(RestartFileReaderError) as exception:
            lines = ["C 0 1 1.0 1.0"]
            RestartFileReader._parse_atoms(lines, Cell())
        assert str(
            exception.value
        ) == "Invalid number of arguments for atom: 5"

        lines = ["C 0 1 1.0 1.0 1.0"]
        frame = RestartFileReader._parse_atoms(lines, Cell())
        assert frame.n_atoms == 1
        assert np.allclose(frame.pos, np.array([[1.0, 1.0, 1.0]]))
        assert np.allclose(frame.vel, np.zeros((1, 3)))
        assert np.allclose(frame.forces, np.zeros((1, 3)))

        lines = [
            "C 0 1 1.0 1.0 1.0 1.1 1.2 1.3 1.4 1.5 1.6",
            "H 0 2 2.0 2.0 2.0 2.1 2.2 2.3 2.4 2.5 2.6"
        ]
        frame = RestartFileReader._parse_atoms(lines, Cell())
        system = frame
        residue_ids = frame.topology.residue_ids
        assert system.n_atoms == 2
        assert system.atoms == [Atom(name) for name in ["C", "H"]]
        assert system.pos.shape == (2, 3)
        assert np.allclose(
            system.pos, np.array([[1.0, 1.0, 1.0], [2.0, 2.0, 2.0]])
        )
        assert system.vel.shape == (2, 3)
        assert np.allclose(
            system.vel, np.array([[1.1, 1.2, 1.3], [2.1, 2.2, 2.3]])
        )
        assert system.forces.shape == (2, 3)
        assert np.allclose(
            system.forces, np.array([[1.4, 1.5, 1.6], [2.4, 2.5, 2.6]])
        )
        assert np.allclose(residue_ids, np.array([1, 2]))
        assert system.cell == Cell()

    @pytest.mark.parametrize(
        "example_dir", ["readRestartFile"], indirect=False
    )
    def test_read(self, test_with_data_dir):
        frame = RestartFileReader(
            "md-01.rst", moldescriptor_filename="moldescriptor.dat"
        ).read()
        system = frame
        residue_ids = frame.topology.residue_ids

        assert np.allclose(residue_ids, np.array([1, 1, 2, 2]))
        assert system.n_atoms == 4
        assert system.atoms == [Atom(name) for name in ["C", "H", "N", "N"]]

        assert system.pos.shape == (4, 3)
        assert np.allclose(
            system.pos,
            np.array(
                [
                    [1.0, 1.1, 1.2], [2.0, 2.1, 2.2], [3.0, 3.1, 3.2],
                    [4.0, 4.1, 4.2]
                ]
            )
        )
        assert system.vel.shape == (4, 3)
        assert np.allclose(
            system.vel,
            np.array(
                [
                    [1.3, 1.4, 1.5], [2.3, 2.4, 2.5], [3.3, 3.4, 3.5],
                    [4.3, 4.4, 4.5]
                ]
            )
        )
        assert system.forces.shape == (4, 3)
        assert np.allclose(
            system.forces,
            np.array(
                [
                    [1.6, 1.7, 1.8], [2.6, 2.7, 2.8], [3.6, 3.7, 3.8],
                    [4.6, 4.7, 4.8]
                ]
            )
        )
        assert system.cell == Cell(
            15.0623, 15.0964, 20.0232, 89.9232, 90.2261, 120.324
        )
        assert np.allclose(system.topology.residue_ids, np.array([1, 1, 2, 2]))
        assert len(system.topology.reference_residues) == 2



class Test_RestartFileMetaData:

    """
    The restart files of newer PQ versions start with ``!META_DATA`` lines
    and write numbers with all digits that are needed to read them back.
    """

    POSITIONS = np.array([[1 / 3, 0.1, -2 / 3], [1e-20, 5.0, 123456.789]])
    VELOCITIES = np.array([[-1.5e12, 0.0, 2.25e-7], [3e8, -0.0, 1 / 7]])
    FORCES = np.array([[0.1, 0.2, 0.30000000000000004], [-4.0, 5e-5, 6.0]])
    BOX = "Box   15.0623   15.0964  20.0232  89.9232 90.2261 120.324"

    def _write(self, path, head, chain=True):
        lines = list(head) + [self.BOX]
        if chain:
            lines.append("chi  1\t1.2e-05\t0.25")
        for index, name in enumerate(["C", "H"]):
            values = [
                *self.POSITIONS[index], *self.VELOCITIES[index],
                *self.FORCES[index]
            ]
            lines.append(
                f"{name}\t1\t{index + 1}\t" + "\t".join(repr(float(v)) for v in values)
            )
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")

        return str(path)

    @pytest.mark.parametrize(
        "head", [
            ["Step 100"],
            ["Step 100 Simulation_Time 0.05"],
            ["!META_DATA Version v1.1.0", "Step 100 Simulation_Time 0.05"],
            ["!meta_data version v1.1.0", "Step 100"],
            ["!META-DATA Version v1.1.0", "Step 100"],
            [
                "!META_DATA Version v1.1.0", "!META_DATA Unknown_Key some-value",
                "Step 100"
            ],
        ],
        ids=[
            "old", "old-with-time", "metadata", "lower-case", "dash",
            "unknown-key"
        ]
    )
    @pytest.mark.parametrize("chain", [True, False], ids=["chi", "no-chi"])
    def test_the_same_system_with_and_without_metadata(
        self, tmp_path, head, chain
    ):
        system = RestartFileReader(self._write(tmp_path / "a.rst", head, chain)
                                  ).read()

        assert system.n_atoms == 2
        assert system.atoms == [Atom("C"), Atom("H")]
        # the numbers are read back bit for bit
        assert np.array_equal(system.pos, self.POSITIONS)
        assert np.array_equal(system.vel, self.VELOCITIES)
        assert np.array_equal(system.forces, self.FORCES)
        assert system.cell == Cell(
            15.0623, 15.0964, 20.0232, 89.9232, 90.2261, 120.324
        )

    def test_metadata_in_the_middle_of_the_file(self, tmp_path):
        path = self._write(tmp_path / "a.rst", ["Step 1"])
        lines = (tmp_path / "a.rst").read_text(encoding="utf-8").splitlines()
        lines.insert(2, "!META_DATA Version v1.1.0")
        (tmp_path / "a.rst").write_text("\n".join(lines) + "\n", encoding="utf-8")

        assert RestartFileReader(path).read().n_atoms == 2

    def test_a_file_with_only_metadata_has_no_atoms(self, tmp_path):
        path = tmp_path / "a.rst"
        path.write_text(
            "!META_DATA Version v1.1.0\nStep 1\nBox 10 10 10\n",
            encoding="utf-8",
        )

        with pytest.raises(RestartFileReaderError) as exception:
            RestartFileReader(str(path)).read()

        assert str(exception.value) == "No atoms found in restart file."

    def test_an_invalid_atom_line_is_still_an_error(self, tmp_path):
        path = tmp_path / "a.rst"
        path.write_text(
            "!META_DATA Version v1.1.0\nBOX 10 10 10\nC 1 1 0.0 0.0\n",
            encoding="utf-8",
        )

        with pytest.raises(RestartFileReaderError) as exception:
            RestartFileReader(str(path)).read()

        assert "Invalid number of arguments for atom: 5" in str(exception.value)

    def test_the_cli_converts_a_file_with_metadata(self, tmp_path, monkeypatch):
        import sys
        from PQAnalysis.cli.main import main

        path = self._write(
            tmp_path / "a.rst",
            ["!META_DATA Version v1.1.0", "Step 1 Simulation_Time 0.001"],
        )
        output = str(tmp_path / "a.xyz")
        monkeypatch.setattr(
            sys, "argv", ["pqanalysis", "--log-file", "off", "rst2xyz", path,
                          "-o", output]
        )
        main()

        lines = (tmp_path / "a.xyz").read_text(encoding="utf-8").splitlines()
        assert lines[0].split()[0] == "2"
        assert [line.split()[0] for line in lines[2:4]] == ["C", "H"]
