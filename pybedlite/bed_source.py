"""
Reader class for BED files producing BedRecords.
------------------------------------------------

Module Contents
~~~~~~~~~~~~~~~

The module contains the following public classes:

    - :class:`~pybedtools.bed_source.BedSource` -- Reader class for parsing BED files and iterate
        over their contained records.
"""

from collections.abc import Callable
from typing import Any
from typing import ClassVar

from pybedlite._delimited import BedPath as BedPath  # re-exported for backwards compatibility
from pybedlite._delimited import _DelimitedSource
from pybedlite._delimited import _parse_optional_fields
from pybedlite.bed_record import MIN_BED_FIELDS
from pybedlite.bed_record import BedRecord
from pybedlite.bed_record import BedStrand


def _parse_rgb(x: str) -> tuple[int, int, int]:
    """
    Parse an item_rgb field into a three element tuple.

    Args:
        x: the comma separated field to parse.
    """
    # This is fairly verbose for what it's doing, but it makes mypy happy because
    # if converted to a tuple directly there's no bounds on its size.
    rgb_split = [int(val) for val in x.split(",")]
    if len(rgb_split) != 3:
        raise ValueError(
            f"item_rgb, if defined, must contain 3 comma separated integers, got {len(rgb_split)}"
        )
    r, g, b = rgb_split
    return (r, g, b)


def _parse_ints(x: str) -> list[int]:
    """
    Parse a comma separated list of integers, as used by the block fields.

    Args:
        x: the comma separated field to parse.
    """
    # UCSC tools commonly write these lists with a trailing comma, e.g. "100,200,".
    return [int(y) for y in x.rstrip(",").split(",")]


#: The optional BED fields, in the order they follow the three required fields, paired with the
#: function used to parse them from their string representation.
_OPTIONAL_FIELDS: tuple[tuple[str, Callable[[str], Any]], ...] = (
    ("name", str),
    ("score", int),
    ("strand", BedStrand),
    ("thick_start", int),
    ("thick_end", int),
    ("item_rgb", _parse_rgb),
    ("block_count", int),
    ("block_sizes", _parse_ints),
    ("block_starts", _parse_ints),
)


class BedSource(_DelimitedSource[BedRecord]):
    """
    Reader for BED records stored in a BED file.

    Attributes:
        num_fields: the number of BED fields present for records in this file. This will be set to
            the number of fields present in the first record parsed by this class. Note that while
            the official BED spec indicates that all BED records in the same file should be written
            with the same number of fields, we do not enforce that this is the case in the BED
            files this reader parses.
    """

    _FORMAT_NAME: ClassVar[str] = "BED"
    _MIN_FIELDS: ClassVar[int] = MIN_BED_FIELDS

    def _parse(self, fields: list[str]) -> BedRecord:
        """
        Build a BedRecord from the tab-separated fields of a single BED line.

        Args:
            fields: the fields of the line, split on tabs after stripping whitespace.
        """
        init_args: dict[str, Any] = {
            "chrom": fields[0],
            "start": int(fields[1]),
            "end": int(fields[2]),
        }
        init_args.update(
            _parse_optional_fields(
                fields, MIN_BED_FIELDS, _OPTIONAL_FIELDS, BedRecord.MissingValue
            )
        )

        return BedRecord(**init_args)
