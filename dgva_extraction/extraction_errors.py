"""The error that fails a study in the reader."""


class ExtractionError(RuntimeError):
    """The study can't be converted as it is in the database (W2, conflicting rows, unknown method...)."""
