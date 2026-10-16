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
    yield
