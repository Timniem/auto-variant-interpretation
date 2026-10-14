"""Tests answer from fakes: no response cache on disk and no waiting between requests."""

import os

os.environ["VARIANT_INTERPRETER_HTTP_CACHE_HOURS"] = "0"

from skills import _polite  # noqa: E402

_polite.real_reserve = _polite.reserve
_polite.reserve = lambda host, now=None: 0.0

from skills import ensembl_vep  # noqa: E402

ensembl_vep.PLUGIN_RETRY_PAUSE = 0.0
