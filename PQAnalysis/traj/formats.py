"""
A module containing different format types of the trajectory.
"""

import logging

from typing import Any

from PQAnalysis.formats import BaseEnumFormat
from PQAnalysis.utils.custom_logging import setup_logger
from PQAnalysis import __package_name__

from .exceptions import TrajectoryFormatError, MDEngineFormatError

logger = logging.getLogger(__package_name__).getChild("TrajectoryFormat")
logger = setup_logger(logger)



class TrajectoryFormat(BaseEnumFormat):

    """
    An enumeration of the supported trajectory formats.
    """

    #: inference of the trajectory format from the file extension
    AUTO = "auto"

    #: The xyz trajectory format.
    XYZ = "XYZ"

    #: The vel trajectory format.
    VEL = "VEL"

    #: The force trajectory format.
    FORCE = "FORCE"

    #: The charge trajectory format.
    CHARGE = "CHARGE"

    #: The extended xyz trajectory format.
    EXTXYZ = "EXTXYZ"

    #: The H5MD trajectory format (HDF5 based, needs h5py).
    H5MD = "H5MD"

    #: The ASE trajectory format (binary .traj files, needs ase).
    ASE = "ASE"

    #: The Zarr trajectory format (.zarr stores in H5MD layout, needs zarr).
    ZARR = "ZARR"

    @classmethod
    def _missing_(cls, values: Any) -> Any:  # pylint: disable=arguments-differ
        """
        This method returns the missing value of the enumeration.

        Parameters
        ----------
        values : Tuple[Any | str] | Any
            The value to be converted to the enumeration or 
            a tuple containing the value and the filename.

        Returns
        -------
        Any
            The value to return.
        """

        if isinstance(values, tuple):
            value = values[0]
            filename = values[1]
        else:
            value = values
            filename = None

        traj_format = super()._missing_(value, TrajectoryFormatError)

        if traj_format == cls.AUTO and filename is None:
            logger.error(
                "The trajectory format could not be inferred from the file extension.",
                exception=TrajectoryFormatError
            )

        if traj_format == cls.AUTO:
            return cls.infer_format_from_extension(filename)

        return traj_format

    @classmethod
    def infer_format_from_extension(cls, file_path: str) -> "TrajectoryFormat":
        """
        Infer the trajectory format from the file extension.

        Parameters
        ----------
        file_path : str
            The file path to infer the trajectory format from.

        Returns
        -------
        TrajectoryFormat
            The inferred trajectory format.
        """
        if (
            file_path.endswith(".extxyz") or
            file_path.endswith(".extended.xyz")
        ):
            return cls.EXTXYZ

        if file_path.endswith(".xyz"):
            if cls._is_extxyz_file(file_path):
                return cls.EXTXYZ

            return cls.XYZ

        traj_format = cls.match_extension(file_path)
        if traj_format is not None:
            return traj_format

        logger.error(
            (
            "Could not infer the trajectory format from the file "
            f"extension of the file {file_path}."
            ),
            exception=TrajectoryFormatError
        )

    @classmethod
    def match_extension(cls, file_path: str) -> "TrajectoryFormat | None":
        """
        Match the file extension of the vel, force, charge, H5MD, ASE and
        Zarr formats.

        Parameters
        ----------
        file_path : str
            The file path to match.

        Returns
        -------
        TrajectoryFormat | None
            The matching trajectory format, None if no format matches.
        """
        for traj_format, extensions in (
            (cls.VEL, (".vel", ".velocs")),
            (cls.FORCE, (".force", ".forces", ".frc")),
            (cls.CHARGE, (".charge", ".chrg")),
            (cls.H5MD, (".h5md", ".h5")),
            (cls.ASE, (".traj", )),
            (cls.ZARR, (".zarr", )),
        ):
            if file_path.rstrip("/\\").endswith(extensions):
                return traj_format

        return None

    @staticmethod
    def _is_extxyz_file(file_path: str) -> bool:
        """
        Check whether an xyz file uses the extended xyz comment line.
        """
        try:
            with open(file_path, "r", encoding="utf-8") as file:
                file.readline()
                comment_line = file.readline().lower()
        except OSError:
            return False

        return "properties" in comment_line

    def lower(self) -> str:
        """
        This method returns the lower case representation of the enumeration.

        Returns
        -------
        str
            The lower case representation of the enumeration.
        """

        return self.value.lower()



class MDEngineFormat(BaseEnumFormat):

    """
    An enumeration of the supported MD engine formats.
    """

    PQ = "PQ"
    QMCFC = "QMCFC"

    @classmethod
    def _missing_(cls, value: Any) -> Any:  # pylint: disable=arguments-differ
        """
        This method returns the missing value of the enumeration.

        Parameters
        ----------
        value : Any
            The value to return.

        Returns
        -------
        Any
            The value to return.
        """

        return super()._missing_(value, MDEngineFormatError)

    @classmethod
    def is_qmcfc_type(cls, engine_format: Any) -> bool:
        """
        This method checks if the given format is the QMCFC format.

        Parameters
        ----------
        engine_format : Any
            The format to check.

        Returns
        -------
        bool
            True if the format is the QMCFC format, False otherwise.
        """
        return cls(engine_format) == cls.QMCFC
