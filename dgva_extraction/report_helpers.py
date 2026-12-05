"""Small helpers for the TSV reports that the commands write."""
import resource
import sys


def peak_memory_mb():
    """Peak resident memory of this process (ru_maxrss is in bytes on macOS, kilobytes on Linux)."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak / (1024 * 1024) if sys.platform == 'darwin' else peak / 1024


def write_rows(path, columns, rows):
    """A TSV with a header line; each row is a dict, and a missing or None value is written as empty."""
    with open(path, 'w') as handle:
        handle.write('\t'.join(columns) + '\n')
        for row in rows:
            handle.write('\t'.join('' if row.get(column) is None else str(row[column]) for column in columns) + '\n')
