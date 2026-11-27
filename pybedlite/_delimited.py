"""
Shared file handling for readers and writers of tab-delimited interval files.
-----------------------------------------------------------------------------

Module Contents
~~~~~~~~~~~~~~~

The module contains the following private classes, which are not part of the public API:

    - :class:`~pybedlite._delimited._DelimitedSource` -- Base class holding the file handling
        for readers such as :class:`~pybedlite.bed_source.BedSource`.
    - :class:`~pybedlite._delimited._DelimitedWriter` -- Base class holding the file handling
        for writers such as :class:`~pybedlite.bed_writer.BedWriter`.

These bases let further tab-delimited formats (e.g. BEDPE) reuse the BED file handling rather
than copying it. Subclasses supply the name of the format and its field count bounds as class
variables, and implement the one method that differs between formats: parsing a record from a
line's fields in the case of a source, and rendering a record back to a line in the case of a
writer.
"""

import io
from abc import abstractmethod
from collections.abc import Callable
from collections.abc import Iterable
from collections.abc import Iterator
from pathlib import Path
from types import TracebackType
from typing import IO
from typing import Any
from typing import ClassVar
from typing import ContextManager
from typing import Generic
from typing import TypeVar

#: The classes that should be treated as file-like classes
_IOClasses = (io.TextIOBase, io.BufferedIOBase, io.RawIOBase, io.IOBase)

#: The valid base classes for opening a BED file.
BedPath = Path | str | IO[Any]

#: The type of record read or written by a source or writer.
RecordType = TypeVar("RecordType")

#: The type of the source itself, so that `open` and `__enter__` return the subclass' own type.
SourceType = TypeVar("SourceType", bound="_DelimitedSource[Any]")

#: The type of the writer itself, so that `open` and `__enter__` return the subclass' own type.
WriterType = TypeVar("WriterType", bound="_DelimitedWriter[Any]")

#: The first words of the lines that are treated as UCSC headers, and skipped, by all sources.
#: Comment lines (starting with "#") are skipped too.
_HEADER_KEYWORDS = ("browser", "track")


def _is_header_or_blank(line: str) -> bool:
    """
    Return true if the line is blank, a comment, or a UCSC `browser` or `track` header.

    A header's first word must be exactly `browser` or `track`, so that records on contigs whose
    names merely start with those words (e.g. `track1`) are not skipped.

    Args:
        line: the line to inspect, with surrounding whitespace removed.
    """
    if line.startswith("#") or not line.strip():
        return True
    return line.startswith(_HEADER_KEYWORDS) and line.split(maxsplit=1)[0] in _HEADER_KEYWORDS


def _parse_optional_fields(
    fields: list[str],
    first_index: int,
    parsers: tuple[tuple[str, Callable[[str], Any]], ...],
    missing_value: str,
) -> dict[str, Any]:
    """
    Parse the optional fields of a line into keyword arguments for a record.

    Fields that are absent from the line, or hold `missing_value`, are left out.

    Args:
        fields: all the fields of the line.
        first_index: the index of the first optional field.
        parsers: the optional fields in order, each as its name and the function that parses it.
        missing_value: the string that marks a field as missing.
    """
    values: dict[str, Any] = {}
    for index, (name, parse) in enumerate(parsers, start=first_index):
        if index < len(fields) and fields[index] != missing_value:
            values[name] = parse(fields[index])
    return values


class _DelimitedSource(ContextManager, Iterable[RecordType], Generic[RecordType]):
    """
    Base class for readers of tab-delimited genomic interval records.

    Attributes:
        num_fields: the number of fields present for records in this file. This will be set to the
            number of fields present in the first record parsed by this class. Note that while the
            relevant specs require all records in a file to use the same number of fields, this
            reader does not enforce that constraint for records after the first.
    """

    #: The name of the format, as it should appear in error messages.
    _FORMAT_NAME: ClassVar[str]

    #: The minimum number of fields that must be present in a well formed record.
    _MIN_FIELDS: ClassVar[int]

    def __init__(self, path: BedPath) -> None:
        """
        Initialize a source.

        Args:
            path: Path to the file or a file handle.
        """
        self._path: Path | None
        self._in_fh: IO[Any] | None
        self._file_is_open: bool

        if isinstance(path, (str, Path)):
            self._path = Path(path)
            self._in_fh = None
            self._file_is_open = False
        elif isinstance(path, _IOClasses):
            self._path = None
            self._in_fh = path
            self._file_is_open = not self._in_fh.closed
        else:
            raise TypeError(f"Cannot open '{type(path)}' for reading.")

        self.num_fields: int | None = None

    @abstractmethod
    def _parse(self, fields: list[str]) -> RecordType:
        """
        Build a record from the tab-separated fields of a single line.

        The fields are guaranteed to number at least `_MIN_FIELDS`, but may number more than the
        format's maximum; extra fields should be ignored.

        Args:
            fields: the fields of the line, split on tabs after stripping surrounding whitespace.
        """

    def __enter__(self: SourceType) -> SourceType:
        """Enter context manager and open the file."""
        return self.open()

    def __exit__(
        self,
        __exc_type: type[BaseException] | None,
        __exc_value: BaseException | None,
        __traceback: TracebackType | None,
    ) -> None:
        """Exit context manager and close the file."""
        self.close()

    def open(self: SourceType) -> SourceType:
        """
        Open the file for reading.

        Must be called before iterating over the file. Make sure to close when done.
        """
        if self._in_fh is None or (not self._file_is_open and self._path is not None):
            assert self._path is not None, "Assertion present to satisfy mypy"
            self._in_fh = self._path.open("r")
            self._file_is_open = True
        else:
            if not self._file_is_open:
                raise ValueError("File must be pre-opened if filehandle specified")
        return self

    def close(self) -> None:
        """Closes the file. Should be called after iterating over the file."""
        if not self._file_is_open:
            raise ValueError(f"Cannot close file {self._path} if it is not already open!")
        self._file_is_open = False
        if self._in_fh is not None:
            self._in_fh.close()

    def __iter__(self) -> Iterator[RecordType]:
        """Iterate over the records in the file."""
        opened_fh: IO[Any] | None = None
        if not self._file_is_open:
            self.open()
            opened_fh = self._in_fh

        if self._in_fh is None:
            raise ValueError("File must be opened before iterating over it!")
        try:
            for line_number, line in enumerate(self._in_fh, start=1):
                line = line.strip()
                if _is_header_or_blank(line):
                    continue
                fields = line.split("\t")
                if len(fields) < self._MIN_FIELDS:
                    raise ValueError(
                        f"{self._FORMAT_NAME} records must conform to specifications, which "
                        f"requires at least {self._MIN_FIELDS} input fields. Line {line_number} "
                        f"in {self._name} had only {len(fields)} fields"
                    )

                if self.num_fields is None:
                    self.num_fields = len(fields)

                try:
                    record = self._parse(fields)
                except ValueError as e:
                    raise ValueError(
                        f"Invalid {self._FORMAT_NAME} record on line {line_number} in "
                        f"{self._name}: {e}"
                    ) from e
                else:
                    yield record
        finally:
            # Close a file this iterator opened, including when the caller stops iterating early
            # or parsing fails, so the next iteration starts from the top. Skip it if the caller
            # has since closed or reopened the source, so their handle is left alone.
            if opened_fh is not None and self._file_is_open and self._in_fh is opened_fh:
                self.close()

    @property
    def _name(self) -> str:
        """The path of the file being read, or a placeholder if reading from a file handle."""
        return str(self._path) if self._path is not None else "<file handle>"


class _DelimitedWriter(ContextManager, Generic[RecordType]):
    """
    Base class for writers of tab-delimited genomic interval records.

    Attributes:
        num_fields: The number of fields to report. If not set at construction time, this is
            inferred from the first record passed to :meth:`write`. May be changed between calls to
            :meth:`write`, but doing so will affect all subsequent records written.
    """

    #: The name of the format, as it should appear in error messages.
    _FORMAT_NAME: ClassVar[str]

    #: The minimum number of fields that may be written for a record.
    _MIN_FIELDS: ClassVar[int]

    #: The maximum number of fields that may be written for a record.
    _MAX_FIELDS: ClassVar[int]

    def __init__(self, path: BedPath, num_fields: int | None = None) -> None:
        """
        Instantiate a writer.

        Args:
            path: Path specifying where to write the file output by this class
            num_fields: Number of columns to write for each record
        """
        if num_fields is not None and not (self._MIN_FIELDS <= num_fields <= self._MAX_FIELDS):
            raise ValueError(
                f"{self._FORMAT_NAME} files must contain between {self._MIN_FIELDS} and "
                f"{self._MAX_FIELDS} columns, got {num_fields}"
            )

        self._path: Path | None
        self._file_handle: IO[Any] | None
        self._file_is_open: bool
        if isinstance(path, (str, Path)):
            self._path = Path(path)
            self._file_handle = None
            self._file_is_open = False
        elif isinstance(path, _IOClasses):
            self._path = None
            self._file_handle = path
            self._file_is_open = not self._file_handle.closed
        else:
            raise TypeError(f"Cannot open '{type(path)}' for writing.")

        self.num_fields: int | None = num_fields

    @abstractmethod
    def _field_num(self, record: RecordType) -> int:
        """
        Return the number of fields that are defined in the given record.

        Args:
            record: the record to inspect.
        """

    @abstractmethod
    def _as_line(self, record: RecordType, num_fields: int) -> str:
        """
        Render the given record as a tab-delimited line, without a trailing newline.

        Args:
            record: the record to render.
            num_fields: the number of fields the rendered line should contain.
        """

    def __enter__(self: WriterType) -> WriterType:
        """Enter context manager and open the file."""
        return self.open()

    def __exit__(
        self,
        __exc_type: type[BaseException] | None,
        __exc_value: BaseException | None,
        __traceback: TracebackType | None,
    ) -> None:
        """Exit context manager and close the file."""
        self.close()

    def open(self: WriterType) -> WriterType:
        """Open the writer's file handle."""
        if self._file_handle is None or (not self._file_is_open and self._path is not None):
            assert self._path is not None, "Assertion present to satisfy mypy"
            self._file_handle = self._path.open("w")
            self._file_is_open = True
        else:
            if not self._file_is_open:
                raise ValueError("File must be pre-opened if filehandle specified")
        return self

    def close(self) -> None:
        """
        Close the file.

        Should be called after all records to write have been added.
        """
        if not self._file_is_open:
            raise ValueError(f"Cannot close file {self._path} if it is not already open!")
        self._file_is_open = False
        if self._file_handle is not None:
            self._file_handle.close()

    def write(self, record: RecordType, truncate: bool = False, add_missing: bool = False) -> None:
        """
        Write a single record to the file.

        Args:
            record: the record to write to the file.
            truncate: if false and a record is passed with more fields than the writer is set to
                output a `ValueError` will be raised. If true such a record will be written in a
                truncated fashion, with only the number of fields written by this writer.
            add_missing: if false and a record is passed with fewer fields than the writer is set
                to output a `ValueError` will be raised. If true such a record will be written in a
                padded fashion, with '.' output for the missing fields up to the number of fields
                written by this writer.

        Raises:
            ValueError: if the writer has not been opened or has been closed, or if the record's
                field count differs from `num_fields` and the matching `truncate` or
                `add_missing` flag is not set.
        """
        if not self._file_is_open:
            state = "an unopened" if self._file_handle is None else "a closed"
            raise ValueError(f"Cannot write to {state} {type(self).__name__}!")

        record_field_num = self._field_num(record)
        if self.num_fields is None:
            self.num_fields = record_field_num

        if self.num_fields < record_field_num and not truncate:
            raise ValueError(
                f"To write a record to a {self._FORMAT_NAME} file with fewer "
                f"{self._FORMAT_NAME} fields than are present in the record truncate must be set "
                f"to True. number of fields expected {self.num_fields}, "
                f"number of fields observed: {record_field_num}"
            )
        elif self.num_fields > record_field_num and not add_missing:
            raise ValueError(
                f"To write a record to a {self._FORMAT_NAME} file with more fields than are "
                f"present in the record add_missing must be set to True. "
                f"number of fields expected {self.num_fields}, "
                f"number of fields observed: {record_field_num}"
            )

        assert self._file_handle is not None, "Assertion present to satisfy mypy"
        self._file_handle.write(f"{self._as_line(record, self.num_fields)}\n")

    def write_all(
        self,
        records: Iterable[RecordType],
        truncate: bool = False,
        add_missing: bool = False,
    ) -> None:
        """
        Write multiple records to a file.

        Args:
            records: the records to write to the file (must be iterable)
            truncate: if false and a record is passed with more fields than the writer is set to
                output a `ValueError` will be raised. If true such records will be written in a
                truncated fashion, with only the number of fields written by this writer
            add_missing: if false and a record is passed with fewer fields than the writer is set
                to output a `ValueError` will be raised. If true such records will be written in a
                padded fashion, with '.' output for the missing fields up to the number of fields
                written by this writer.
        """
        for record in records:
            self.write(record, truncate=truncate, add_missing=add_missing)
