"""Drop-in replacements for other libraries, without their C dependencies.

:mod:`rubam.compat.pysam` has the interface of pysam::

    from rubam.compat import pysam

It runs common samtools commands in process, including ``cat``, ``depth``, ``faidx``,
``flagstat``, ``fqidx``, ``head``, ``idxstats``, ``index``, ``merge``,
``mpileup``, ``quickcheck``, ``sort`` and ``view``. The extension also handles
local bcftools ``index``, ``query`` and simple ``view`` calls. Unsupported
options can invoke external tools. Set ``RUBAM_NATIVE_ONLY=1`` to prevent this.
"""

import importlib
import sys
from types import ModuleType

__all__ = ["install_as_pysam"]


class _Metadata:
    """Answers ``importlib.metadata.version("pysam")`` if pysam is not installed."""

    @staticmethod
    def find_spec(fullname, path=None, target=None):
        return None

    @staticmethod
    def find_distributions(context=None):
        from importlib.metadata import Distribution

        from .pysam.version import __version__

        class Pysam(Distribution):
            def read_text(self, filename):
                if filename != "METADATA":
                    return None
                return "Metadata-Version: 2.1\nName: pysam\nVersion: %s\n" % __version__

            def locate_file(self, path):
                raise FileNotFoundError(path)

        name = getattr(context, "name", None)
        return iter([Pysam()] if name is None or name.lower() == "pysam" else [])


def install_as_pysam() -> ModuleType:
    """Make ``import pysam`` load :mod:`rubam.compat.pysam` in this process.

    Call it before the packages that import pysam. Returns the module.
    """
    package = importlib.import_module("rubam.compat.pysam")
    loaded = sys.modules.get("pysam")
    if loaded is not None and loaded is not package and hasattr(loaded, "AlignmentFile"):
        raise RuntimeError("pysam is already imported: call install_as_pysam() first")
    prefix = package.__name__
    for name, module in list(sys.modules.items()):
        if name == prefix or name.startswith(prefix + "."):
            sys.modules["pysam" + name[len(prefix):]] = module
    if _Metadata not in sys.meta_path:
        sys.meta_path.append(_Metadata)
    return package
