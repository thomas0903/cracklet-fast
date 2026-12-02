#!/usr/bin/env python3
"""Run a command with transparent huge pages disabled for it and its children.

    nothp.py <command> [args...]

prctl(PR_SET_THP_DISABLE) is inherited across fork and kept across execve, and
overrides madvise(MADV_HUGEPAGE), so the command runs on 4 KiB pages only. Used
to measure what the huge page hint of the convolution engine costs or gains.
"""
import ctypes
import os
import sys

PR_SET_THP_DISABLE = 41
if ctypes.CDLL(None, use_errno=True).prctl(PR_SET_THP_DISABLE, 1, 0, 0, 0) != 0:
    sys.exit(f"nothp.py: prctl failed: {os.strerror(ctypes.get_errno())}")
os.execvp(sys.argv[1], sys.argv[1:])
