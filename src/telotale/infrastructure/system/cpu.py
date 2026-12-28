"""
CPU Cores
=========

How many cores this process may use, for tools that split work across them.
"""

import os

# samtools sort keeps up to 768 MB per thread in memory, so more threads
# would mostly add memory use: mapping output is sorted while minimap2 runs.
SORT_MAX_THREADS = 4


def usable_cores() -> int:
    """Cores this process may run on, not just the machine's total: respects CPU
    affinity limits such as taskset or a cluster job's allocation."""
    if hasattr(os, "process_cpu_count"):          # Python 3.13+
        count = os.process_cpu_count()
    elif hasattr(os, "sched_getaffinity"):        # Linux, older Python
        count = len(os.sched_getaffinity(0))
    else:
        count = os.cpu_count()
    return max(1, count or 1)


def minimap2_threads() -> list[str]:
    """minimap2 options to use every usable core (its default is 3 threads)."""
    return ["-t", str(usable_cores())]


def sort_threads() -> list[str]:
    """samtools sort options for extra compression threads, at most four in all."""
    return ["-@", str(min(usable_cores(), SORT_MAX_THREADS) - 1)]
