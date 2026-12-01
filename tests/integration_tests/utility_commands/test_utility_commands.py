"""
End-to-end tests of build_spectrum and continue_input through the real
command line.

The expected numbers are computed in the tests with plain NumPy from the
documented formulas and from the input files:

* build_spectrum: Gaussian ``sum_k I_k exp(-alpha (g - nu_k)^2)`` and
  Lorentzian ``sum_k I_k gamma^2 / ((g - nu_k)^2 + gamma^2)`` with
  ``gamma^2 = ln(2) / alpha``, ``alpha = 4 ln(2) / fwhm^2`` for the full width
  at half maximum.
* continue_input: the next input file differs from the previous one only in
  the file names, whose counters are incremented.
"""

import math
import re
import sys
from pathlib import Path

import numpy as np
import pytest

from PQAnalysis.cli.main import main as pqanalysis_main
from PQAnalysis.io.exceptions import FileWritingModeError

pytestmark = pytest.mark.integration


def run_cli(monkeypatch, *arguments):
    monkeypatch.setattr(
        sys, "argv", ["pqanalysis", "--log-file", "off", *arguments]
    )
    pqanalysis_main()


def read_table(filename):
    return np.loadtxt(filename, comments="#")


def gaussian(grid, sticks, alpha):
    delta = grid[:, None] - sticks[None, :, 0]

    return (sticks[None, :, 1] * np.exp(-alpha * delta**2)).sum(axis=1)


def lorentzian(grid, sticks, alpha):
    gamma_squared = math.log(2.0) / alpha
    delta = grid[:, None] - sticks[None, :, 0]

    return (
        sticks[None, :, 1] * gamma_squared / (delta**2 + gamma_squared)
    ).sum(axis=1)


STICKS = np.array([
    [1000.0, 1.0],
    [1500.0, 3.0],
    [3000.0, 0.5],
])


@pytest.fixture(name="sticks")
def sticks_fixture(tmpdir):  # pylint: disable=unused-argument
    Path("sticks.dat").write_text(
        "\n".join(f"{nu} {intensity}" for nu, intensity in STICKS) + "\n",
        encoding="utf-8",
    )

    return STICKS


class TestBuildSpectrum:

    def test_the_default_gaussian(self, sticks, monkeypatch):
        run_cli(monkeypatch, "build_spectrum", "sticks.dat", "-o", "out.dat")

        table = read_table("out.dat")
        grid = np.arange(10.0, 4000.0, 0.25)

        assert np.allclose(table[:, 0], grid)
        assert np.allclose(table[:, 1], gaussian(grid, sticks, 0.0025), rtol=1e-9, atol=1e-12)
        # the maximum of a stick at 1500 cm^-1 with the intensity 3
        assert table[:, 1].max() == pytest.approx(3.0, rel=1e-3)
        assert grid[table[:, 1].argmax()] == pytest.approx(1500.0)

    @pytest.mark.parametrize(
        "kernel, function", [("--lorentzian", lorentzian), (None, gaussian)]
    )
    def test_the_alpha_and_the_grid(self, sticks, monkeypatch, kernel, function):
        arguments = [
            "build_spectrum", "sticks.dat", "--alpha", "0.01", "--min", "900",
            "--max", "1600", "--step", "5", "-o", "out.dat",
        ]
        if kernel:
            arguments.append(kernel)
        run_cli(monkeypatch, *arguments)

        table = read_table("out.dat")
        grid = np.arange(900.0, 1600.0, 5.0)

        assert np.allclose(table[:, 0], grid)
        assert np.allclose(table[:, 1], function(grid, sticks, 0.01), rtol=1e-9, atol=1e-12)

    def test_the_width_as_a_full_width_at_half_maximum(self, sticks, monkeypatch):
        run_cli(
            monkeypatch, "build_spectrum", "sticks.dat", "--fwhm", "50",
            "--min", "1000", "--max", "1100", "--step", "1", "-o", "out.dat",
        )

        table = read_table("out.dat")
        alpha = 4.0 * math.log(2.0) / 50.0**2

        assert np.allclose(table[:, 1], gaussian(table[:, 0], sticks, alpha), rtol=1e-9, atol=1e-12)
        # a Gaussian of the width 50 has half its maximum 25 cm^-1 away
        assert gaussian(np.array([1025.0]), STICKS[:1], alpha)[0] == pytest.approx(0.5)

    def test_the_stick_file_may_have_a_header_and_more_columns(
        self, tmpdir, monkeypatch
    ):
        # the output of the vibrations command: header lines and 4 columns
        Path("vibrations.dat").write_text(
            "# PQAnalysis: Vibrational analysis\n"
            "# FIELDS wavenumber ir_intensity force_constant reduced_mass\n"
            "1492.5\t150.5\t1.4\t1.08\n3669.0\t86.4\t8.3\t1.05\n",
            encoding="utf-8",
        )

        run_cli(
            monkeypatch, "build_spectrum", "vibrations.dat", "-o", "out.dat"
        )

        table = read_table("out.dat")
        expected = gaussian(
            table[:, 0], np.array([[1492.5, 150.5], [3669.0, 86.4]]), 0.0025
        )
        assert np.allclose(table[:, 1], expected, rtol=1e-9, atol=1e-12)

    def test_the_exports(self, sticks, monkeypatch):
        run_cli(
            monkeypatch, "build_spectrum", "sticks.dat", "--max", "200", "-o",
            "out.dat", "--export", "out.csv", "--export", "out.xvg",
        )

        native = read_table("out.dat")
        csv = np.loadtxt("out.csv", delimiter=",", skiprows=1)

        assert np.allclose(csv, native, rtol=1e-10)
        assert Path("out.xvg").is_file()

    def test_the_writing_modes(self, sticks, monkeypatch):
        run_cli(monkeypatch, "build_spectrum", "sticks.dat", "--max", "50", "-o", "out.dat")

        with pytest.raises(FileWritingModeError):
            run_cli(monkeypatch, "build_spectrum", "sticks.dat", "--max", "50", "-o", "out.dat")

        run_cli(
            monkeypatch, "build_spectrum", "sticks.dat", "--max", "50", "-o",
            "out.dat", "--mode", "o",
        )


@pytest.mark.parametrize("example_dir", ["water"], indirect=False)
def test_the_spectrum_of_the_vibrations_of_water(
    test_integration_folder, monkeypatch
):
    # the pipeline: vibrations of water, then a broadened spectrum of its sticks
    run_cli(monkeypatch, "vibrations", "vibrations.in")
    run_cli(
        monkeypatch, "build_spectrum", "wavenumbers.dat", "--fwhm", "30",
        "--min", "1000", "--max", "4000", "--step", "2", "-o", "ir.dat",
    )

    sticks = read_table("wavenumbers.dat")[:, :2]
    table = read_table("ir.dat")
    alpha = 4.0 * math.log(2.0) / 30.0**2

    assert np.allclose(table[:, 1], gaussian(table[:, 0], sticks, alpha), rtol=1e-8, atol=1e-10)
    # the bending band of water near 1500 cm^-1
    region = table[(table[:, 0] > 1400) & (table[:, 0] < 1600)]
    assert region[:, 0][region[:, 1].argmax()] == pytest.approx(1492.5, abs=2.0)


FILE_KEYS = (
    "start_file", "output_file", "info_file", "energy_file", "traj_file",
    "vel_file", "charge_file", "force_file", "restart_file", "file_prefix",
)


def numbered(text):
    """The numbers in a value such as pq-md-08.rst: (prefix, number, rest)."""

    match = re.fullmatch(r"(.*?)(\d+)(\D*)", text)

    return match.group(1), int(match.group(2)), match.group(3)


@pytest.mark.parametrize("example_dir", ["continue_input"], indirect=False)
class TestContinueInput:

    def test_pq_the_next_input_file(self, test_integration_folder, monkeypatch):
        run_cli(monkeypatch, "continue_input", "pq/run-08.in")

        previous = Path("pq/run-08.in").read_text(encoding="utf-8").splitlines()
        following = Path("pq/run-09.in").read_text(encoding="utf-8").splitlines()

        assert len(previous) == len(following)
        changed = [
            (old, new) for old, new in zip(previous, following) if old != new
        ]
        assert changed
        for old, new in changed:
            key = old.split("=")[0].strip()
            assert key in FILE_KEYS
            old_value = old.split("=")[1].strip().rstrip(";")
            new_value = new.split("=")[1].strip().rstrip(";")
            old_parts, new_parts = numbered(old_value), numbered(new_value)
            assert new_parts[0] == old_parts[0]
            assert new_parts[2] == old_parts[2]
            # the counter of the file names goes up by one
            assert new_parts[1] == old_parts[1] + 1 or key == "start_file"

        # the start file of the next run is the restart file of the previous run
        values = {
            line.split("=")[0].strip(): line.split("=")[1].strip().rstrip(";")
            for line in following if "=" in line
        }
        old_values = {
            line.split("=")[0].strip(): line.split("=")[1].strip().rstrip(";")
            for line in previous if "=" in line
        }
        assert values["start_file"] == old_values["restart_file"]
        assert values["restart_file"] == "pq-md-09.rst"

    def test_the_result_equals_the_reference_of_the_example(
        self, test_integration_folder, monkeypatch
    ):
        run_cli(monkeypatch, "continue_input", "pq/run-08.in")

        assert Path("pq/run-09.in").read_text(encoding="utf-8") == Path(
            "pq/run-09.in.ref"
        ).read_text(encoding="utf-8")

    def test_qmcfc_with_its_format(self, test_integration_folder, monkeypatch):
        run_cli(
            monkeypatch, "continue_input", "qmcfc/run-01.in", "--input-format",
            "QMCFC",
        )

        assert Path("qmcfc/run-02.in").read_text(encoding="utf-8") == Path(
            "qmcfc/run-02.in.ref"
        ).read_text(encoding="utf-8")

    def test_several_continuations_in_a_row(
        self, test_integration_folder, monkeypatch
    ):
        run_cli(monkeypatch, "continue_input", "pq/run-08.in", "-n", "3")

        for number in (9, 10, 11):
            assert Path(f"pq/run-{number:02d}.in").is_file()
        text = Path("pq/run-11.in").read_text(encoding="utf-8")

        assert "start_file = pq-md-10.rst;" in text
        assert "restart_file = pq-md-11.rst;" in text
        assert "traj_file = pq-md-11.xyz;" in text
