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
from typing import TypeVar

from pybedlite._delimited import BedPath as BedPath  # re-exported for backwards compatibility
from pybedlite._delimited import _DelimitedSource
from pybedlite.bed_record import MIN_BED_FIELDS
from pybedlite.bed_record import BedRecord
from pybedlite.bed_record import BedStrand

T = TypeVar("T")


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

    def _parse(self, fields: list[str]) -> BedRecord:  # noqa: C901
        """
        Build a BedRecord from the tab-separated fields of a single BED line.

        Args:
            fields: the fields of the line, split on tabs after stripping whitespace.
        """

        def helper(fields: list[str], index: int, present_fn: Callable[[str], T]) -> T | None:
            if len(fields) <= index or fields[index] == BedRecord.MissingValue:
                return None
            return present_fn(fields[index])

        def parse_rgb(x: str) -> tuple[int, int, int]:
            # This is fairly verbose for what it's doing, but it makes mypy happy because
            # if converted to a tuple directly there's no bounds on its size.
            rgb_split = [int(val) for val in x.split(",")]
            if len(rgb_split) != 3:
                raise ValueError(
                    f"item_rgb, if defined, must contain 3 comma separated integers, "
                    f"got {len(rgb_split)}"
                )
            r, g, b = rgb_split
            return (r, g, b)

        num_fields = len(fields)

        init_args: dict[str, Any] = {}

        init_args["chrom"] = fields[0]
        init_args["start"] = int(fields[1])
        init_args["end"] = int(fields[2])
        if num_fields >= 10:
            init_args["block_count"] = helper(fields=fields, index=9, present_fn=int)
            init_args["block_sizes"] = helper(
                fields=fields, index=10, present_fn=lambda x: [int(y) for y in x.split(",")]
            )
            init_args["block_starts"] = helper(
                fields=fields, index=11, present_fn=lambda x: [int(y) for y in x.split(",")]
            )
        if num_fields >= 9:
            init_args["item_rgb"] = helper(fields=fields, index=8, present_fn=parse_rgb)
        if num_fields >= 7:
            init_args["thick_start"] = helper(fields=fields, index=6, present_fn=int)
            init_args["thick_end"] = helper(fields=fields, index=7, present_fn=int)
        if num_fields >= 6:
            init_args["strand"] = helper(fields=fields, index=5, present_fn=BedStrand)
        if num_fields >= 5:
            init_args["score"] = helper(fields=fields, index=4, present_fn=int)
        if num_fields >= 4:
            init_args["name"] = helper(fields=fields, index=3, present_fn=lambda x: x)

        return BedRecord(**init_args)
