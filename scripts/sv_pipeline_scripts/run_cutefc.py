#!/usr/bin/env python3
"""Run the pinned cuteFC release with empty search intervals treated as uncovered."""

from functools import partial
from importlib.metadata import PackageNotFoundError, version
import logging
import multiprocessing
import os
import runpy
import shutil
import sys


def safe_overlap(original, intervals, reads):
    # cuteFC processes interval ends before starts at the same position.
    valid = [i for i, (left, right) in enumerate(intervals) if left < right]
    if len(valid) == len(intervals):
        return original(intervals, reads)
    logging.warning("cuteFC: %d empty/reversed search intervals; no coverage assigned",
                    len(intervals) - len(valid))
    covered = original([intervals[i] for i in valid], reads) if valid else ({}, {}, {}, {})
    results = tuple({valid[k]: v for k, v in d.items()} for d in covered)
    for i, (left, right) in enumerate(intervals):
        if left >= right:
            for d, default in zip(results, (int, int, set, set)):
                d[i] = default()
    return results


def log_empty_candidate(original, read_range, record):
    parsed = original(record)
    kind, chrom, partner, pos, end, length, _, rid, *_ = parsed
    if (kind == "DUP" and end <= pos) or (kind == "DEL" and length == 0 and read_range >= 500):
        logging.warning("cuteFC: candidate %s:%s ID=%s SVTYPE=%s CHR2=%s SVLEN=%s "
                        "VCF_STOP=%s has an empty/reversed search interval",
                        chrom, pos, rid, kind, partner, length, record.stop)
    return parsed


def main():
    cli = shutil.which("cuteFC")
    if not cli:
        raise SystemExit("cuteFC executable not on PATH")
    # The hook wraps private APIs in 1.0.2. Keep custom releases on their native CLI.
    try:
        installed_version = version("cuteFC")
    except PackageNotFoundError:
        installed_version = None
    if installed_version != "1.0.2":
        os.execv(cli, [cli, *sys.argv[1:]])

    # The worker processes must inherit the compatibility hook.
    multiprocessing.set_start_method("fork")
    from cuteFC.cuteFC_Description import parseArgs
    import cuteFC.cuteFC_forcecalling as fc

    args = parseArgs(sys.argv[1:])
    fc.parse_record = partial(log_empty_candidate, fc.parse_record, args.read_range)
    fc.overlap_cover = partial(safe_overlap, fc.overlap_cover)
    sys.argv[0] = cli
    runpy.run_path(cli, run_name="__main__")


if __name__ == "__main__":
    main()
