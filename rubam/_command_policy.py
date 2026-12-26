"""Policy shared by the compatibility dispatchers and subprocess wrappers."""

import os


def native_only(requested=False):
    """An individual call can tighten a process-wide policy, never relax it."""
    if not isinstance(requested, bool):
        raise TypeError("native_only must be a bool")
    value = os.environ.get("RUBAM_NATIVE_ONLY", "").strip().lower()
    if value in ("1", "true", "on", "yes"):
        return True
    if value in ("", "0", "false", "off", "no"):
        return requested
    raise ValueError("RUBAM_NATIVE_ONLY must be 0 or 1")


def require_external_allowed(command):
    if native_only():
        raise NotImplementedError(
            f"{command} requires a subprocess. RUBAM_NATIVE_ONLY is active. "
            "Use rubam.compat.pysam for in-process commands."
        )
