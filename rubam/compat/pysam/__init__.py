"""pysam's interface, on a pure Rust backend.

``from rubam.compat import pysam`` replaces ``import pysam``. Names, arguments,
return values and messages follow pysam, whose sources these modules are based
on. See ``NOTICE`` for its license.
"""

import os
import sys
import sysconfig

from . import config
from .libchtslib import *
from . import libchtslib
from .libcsamtools import *
from .libcbcftools import *
from .libcutils import *
from . import libcutils
from . import libcfaidx
from .libcfaidx import *
from . import libctabix
from .libctabix import *
from . import libctabixproxies
from .libctabixproxies import *
from . import libcsamfile
from .libcsamfile import *
from . import libcalignmentfile
from .libcalignmentfile import *
from . import libcalignedsegment
from .libcalignedsegment import *
from . import libcvcf
from .libcvcf import *
from . import libcbcf
from .libcbcf import *
from . import libcbgzf
from .libcbgzf import *
from .utils import SamtoolsError
from . import Pileup
from .samtools import *
from . import samtools, bcftools
from .version import __version__, __samtools_version__, __htslib_version__

__all__ = (
    libchtslib.__all__  # type: ignore
    + libcutils.__all__  # type: ignore
    + libctabix.__all__  # type: ignore
    + libcvcf.__all__  # type: ignore
    + libcbcf.__all__  # type: ignore
    + libcbgzf.__all__  # type: ignore
    + libcfaidx.__all__  # type: ignore
    + libctabixproxies.__all__  # type: ignore
    + libcalignmentfile.__all__  # type: ignore
    + libcalignedsegment.__all__  # type: ignore
    + libcsamfile.__all__  # type: ignore
    + ["SamtoolsError"]
    + ["Pileup"]
)

# "import pysam" binds the package in itself too.
pysam = sys.modules[__name__]


def get_include():
    """return a list of include directories.

    The only one is that of the package: rubam has no header file, an extension
    written against the C interface of pysam needs pysam itself.
    """
    return [os.path.dirname(os.path.abspath(__file__))]


def get_defines():
    """return a list of defined compilation parameters."""
    return []


def get_libraries():
    """return a list of libraries to link against. There is none."""
    return []
