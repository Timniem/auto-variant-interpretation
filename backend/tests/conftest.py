"""Tests answer from fakes: no response cache on disk and no waiting between requests."""

import os

os.environ["VARIANT_INTERPRETER_HTTP_CACHE_HOURS"] = "0"

from skills import _polite  # noqa: E402

_polite.real_reserve = _polite.reserve
_polite.reserve = lambda host, now=None: 0.0

from skills import ensembl_vep  # noqa: E402

ensembl_vep.PLUGIN_RETRY_PAUSE = 0.0

# Each test starts with an empty variant database (variant_db.py), so no test is answered from another's results.
import pytest  # noqa: E402

import variant_db  # noqa: E402

variant_db.real_import_history = variant_db.import_history
variant_db.import_history = lambda: 0  # not the developer's saved jobs (backend/.local/history) into the test database


@pytest.fixture(autouse=True)
def _empty_variant_db(monkeypatch, tmp_path):
    monkeypatch.setenv("VARIANT_INTERPRETER_VARIANT_DB", str(tmp_path / "variants.sqlite"))
    _polite.reset_down()  # a fake connection error in one test does not make a host unreachable in the next
    yield


# No HGNC requests for the pseudogene check (services/pseudogenes.py); the curated list still applies.
from services import pseudogenes  # noqa: E402


async def _no_hgnc(gene, http):
    return []


pseudogenes._real_hgnc_lookup = pseudogenes._hgnc_lookup
pseudogenes._hgnc_lookup = _no_hgnc
