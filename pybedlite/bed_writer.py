"""
Writer class for outputting BedRecords to a file.
-------------------------------------------------

Module Contents
~~~~~~~~~~~~~~~

The module contains the following public classes:

    - :class:`~pybedtools.bed_source.BedWriter` -- Writer class for writing BED files.
"""

from typing import ClassVar

from pybedlite._delimited import _DelimitedWriter
from pybedlite.bed_record import (
    MAX_BED_FIELDS as MAX_BED_FIELDS,  # re-exported for backwards compatibility
)
from pybedlite.bed_record import MIN_BED_FIELDS
from pybedlite.bed_record import BedRecord


class BedWriter(_DelimitedWriter[BedRecord]):
    """
    Writer class for writing BED records to a file.

    Attributes:
        num_fields: The number of BED fields to report. Must be between 3 and 12.
    """

    _FORMAT_NAME: ClassVar[str] = "BED"
    _MIN_FIELDS: ClassVar[int] = MIN_BED_FIELDS
    _MAX_FIELDS: ClassVar[int] = MAX_BED_FIELDS

    def _field_num(self, record: BedRecord) -> int:
        """
        Return the number of BED fields that are defined in the given record.

        Args:
            record: the record to inspect.
        """
        return record.bed_field_num

    def _as_line(self, record: BedRecord, num_fields: int) -> str:
        """
        Render the given record as a tab-delimited BED line, without a trailing newline.

        Args:
            record: the record to render.
            num_fields: the number of fields the rendered line should contain.
        """
        return record.as_bed_line(number_of_output_fields=num_fields)
