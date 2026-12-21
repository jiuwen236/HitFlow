"""Keep MultiQC's Rosetta check local to this invocation."""
import os
import shlex
import sys
from functools import lru_cache
from pathlib import Path


def pid_args(args):
    """Preserve user-supplied bind mounts and other container options."""
    args = args or ""
    tokens = shlex.split(args)
    if "--no-pid" in tokens:
        raise ValueError("MultiQC requires PID isolation. Remove --no-pid from --apptainer-args.")
    if "--pid" in tokens or "-p" in tokens:
        return args
    return (args + " --pid").lstrip()


def under_rosetta():
    # Only inspect this interpreter. Reading another process's cmdline can
    # block indefinitely on Linux while the kernel waits for its memory lock.
    marker = "/run/rosetta/rosetta"
    try:
        if os.readlink("/proc/self/exe") == marker:
            return True
        with open("/proc/self/maps", encoding="utf-8", errors="replace") as maps:
            return any(marker in line for line in maps)
    except OSError:
        return Path(marker).exists()


def main():
    from multiqc.__main__ import run_multiqc
    from multiqc.plots import plot

    # Conda runs without a container. Avoid unprivileged namespace creation
    # and limit the replacement to MultiQC's own detector in this process.
    if sys.platform == "linux" and hasattr(plot, "is_running_under_rosetta"):
        plot.is_running_under_rosetta = lru_cache(maxsize=1)(under_rosetta)
    return run_multiqc()


if __name__ == "__main__":
    sys.exit(main())
