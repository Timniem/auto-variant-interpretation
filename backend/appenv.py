"""Environment variables of this app: VARIANT_INTERPRETER_<NAME>.

The older AVI_<NAME> spelling is still read, so existing setups keep working; it was dropped because
AVI is also the name of AlphaGenome's variant score.
"""

import os
from typing import Optional

PREFIX = "VARIANT_INTERPRETER_"
OLD_PREFIX = "AVI_"


def var(name: str) -> str:
    """The variable's full name, for messages and docs."""
    return PREFIX + name


def env(name: str, default: Optional[str] = None) -> Optional[str]:
    return os.environ.get(PREFIX + name) or os.environ.get(OLD_PREFIX + name) or default
