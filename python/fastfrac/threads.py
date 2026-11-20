# FastFrac, Copyright (c) 2026 Carsten Dominik. MIT License (see LICENSE).
"""Automatic thread count and memory limits.

Results of the builder do not depend on the number of threads, so "Auto" can
use whatever the machine offers:
  Linux:  the CPUs this process may run on (affinity, cgroup CPU quota),
          hyperthreads included.
  macOS:  performance cores only on Apple Silicon (efficiency cores are much
          slower and make the fast threads wait); all cores elsewhere.
Batch runs (one aggregate per thread) are further limited by memory.
"""
import math
import os
import subprocess
import sys

import sys as _sys
# measured peak resident size per monomer at N = 1e6..1e7 (tests/bench.py): Linux ~105-170,
# macOS reports ~300-390 for the same build; take the upper values with some margin.
BYTES_PER_MONOMER = 420 if _sys.platform == 'darwin' else 180
# Measuring in the viewer (measure.measure: copies of the positions, the contact search tree):
# about 750 bytes per monomer on macOS (N 1e8: 15 GB -> 90 GB, measured on an Apple Silicon laptop); Linux estimated
# in the same ratio as for building.
MEASURE_BYTES_PER_MONOMER = 750 if _sys.platform == 'darwin' else 320


def _sysctl(name):
    try:
        return int(subprocess.run(['sysctl', '-n', name], capture_output=True, text=True, timeout=2).stdout.strip())
    except Exception:
        return None


def _cgroup_cpus():
    try:
        q, p = open('/sys/fs/cgroup/cpu.max').read().split()
        if q != 'max':
            return max(1, math.floor(int(q) / int(p)))
    except Exception:
        pass
    return None


def auto_threads():
    """Number of threads 'Auto' uses on this machine, and a short reason."""
    if sys.platform == 'darwin':
        perf = _sysctl('hw.perflevel0.logicalcpu')
        if perf:
            return perf, 'performance cores'
        return os.cpu_count() or 1, 'all cores'
    try:
        n = len(os.sched_getaffinity(0))
    except AttributeError:
        n = os.cpu_count() or 1
    c = _cgroup_cpus()
    if c and c < n:
        return c, 'CPU quota'
    return n, 'available CPUs'


def available_memory():
    """Bytes of memory available for new work (best effort; None if unknown)."""
    try:
        for line in open('/proc/meminfo'):
            if line.startswith('MemAvailable:'):
                return int(line.split()[1]) * 1024
    except Exception:
        pass
    if sys.platform == 'darwin':
        total = _sysctl('hw.memsize')
        return int(total * 0.7) if total else None
    return None


def batch_parallel(n_monomers, threads):
    """Aggregates to build at once in a batch: at most `threads`, and as many as fit
    into 80 % of the available memory."""
    mem = available_memory()
    if not mem:
        return threads
    fit = int(0.8 * mem / (BYTES_PER_MONOMER * max(n_monomers, 1000)))
    return max(1, min(threads, fit))
