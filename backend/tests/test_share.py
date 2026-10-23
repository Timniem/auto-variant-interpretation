"""Sharing an analysis with colleagues (services/share.py, jobs.py GET /jobs/{id}/share and POST /jobs/import):
every tool result travels with it, so the colleague's instance shows it without running a tool."""

import io
import json
import zipfile
from unittest import mock

import pytest

import history
import jobs
import variant_db
from services import share
from skills import SkillResult
from skills.base import Evidence, View
from tests.test_variant_db import BRCA1, client, wait  # noqa: F401  (client is a fixture)

ALIGNMENT = View(kind="alignment", title="Sequences ESM3 designs for the backbone around 1667",
                 data={"start": 1660, "mark": 1667, "wildtype": "ACDEFGHIKL", "mutant": "ACDEFGHYKL",
                       "rows": [{"name": "Native", "seq": "ACDEFGHIKL", "identity": 100.0},
                                {"name": "design 1", "seq": "ACDEFGHWKL", "identity": 0.9}]})


@pytest.fixture(autouse=True)
def _own_history(monkeypatch, tmp_path):
    monkeypatch.setattr(history, "HISTORY_DIR", tmp_path / "history")


def _analysed(client):
    """A finished job with a curator's notes, HPO terms and one Toolbox run."""
    job_id = client.post("/jobs", json={"variant": "17-43045712-G-A", "hpo_terms": ["HP:0003002"]}).json()["job_id"]
    wait(client, job_id)
    client.put(f"/variants/{BRCA1.variant_id}/curation", json={
        "comment": "Proband II-1 of family 12", "evidence": [{"code": "PS4", "note": "4 unrelated probands", "reference": "lab cases"}],
        "override": {"classification": "Likely pathogenic", "reason": "segregates in family 12"}})
    tool = SkillResult(skill="esm_inverse_folding", ok=True,
                       evidence=[Evidence(source="ESM3", summary="The backbone fits the mutant less well.", views=[ALIGNMENT])])
    with mock.patch.object(jobs.registry, "run", mock.AsyncMock(return_value=tool)), \
            mock.patch.object(jobs.registry, "not_applicable", lambda skill, ctx: None):
        client.post(f"/jobs/{job_id}/tools/esm_inverse_folding", json={"variant_id": BRCA1.variant_id, "args": {"designs": "8"}})
    return job_id


def _zip(response):
    assert response.status_code == 200, response.text
    return zipfile.ZipFile(io.BytesIO(response.content))


def test_shared_analysis_leaves_notes_out_and_reads_without_the_app(client):
    job_id = _analysed(client)
    response = client.get(f"/jobs/{job_id}/share")
    assert response.headers["content-disposition"].endswith('.analysis.zip"')
    z = _zip(response)
    names = z.namelist()
    assert {"analysis.json", "README.txt", "index.html"} <= set(names)
    assert any(n.endswith("_report.html") for n in names) and any(n.endswith("_tools.html") for n in names)

    text = z.read("analysis.json").decode()
    for private in ("Proband II-1", "4 unrelated probands", "segregates in family 12", "HP:0003002"):
        assert private not in text
    data = json.loads(text)
    assert data["format"] == share.FORMAT and data["includes_notes"] is False
    acmg = data["results"][0]["acmg"]
    assert acmg["classification"] == "Likely pathogenic" and acmg["classified_by"] == "manual"  # still counted
    assert [c["code"] for c in acmg["criteria"] if c.get("manual")] == ["PS4"]
    assert "database" not in data["results"][0]
    assert any("|esm_inverse_folding|" in k for k in data["tools"])

    tools = z.read(next(n for n in names if n.endswith("_tools.html"))).decode()
    assert "Sequences ESM3 designs for the backbone" in tools and "design 1" in tools
    for page in (n for n in names if n.endswith(".html")):
        assert "Proband II-1" not in z.read(page).decode()


def test_notes_when_asked_for(client):
    job_id = _analysed(client)
    data = json.loads(_zip(client.get(f"/jobs/{job_id}/share?include_notes=true")).read("analysis.json"))
    assert data["includes_notes"] is True
    assert data["results"][0]["database"]["comment"] == "Proband II-1 of family 12"
    assert data["cases"][BRCA1.variant_id]["hpo_terms"] == ["HP:0003002"]


def test_colleague_opens_it_without_running_a_tool(client):
    job_id = _analysed(client)
    raw = client.get(f"/jobs/{job_id}/share").content
    variant_db.delete(BRCA1.variant_id)  # the colleague's instance never saw the variant
    calls = len(client.calls)

    run = mock.AsyncMock()
    with mock.patch.object(jobs.registry, "run", run):
        imported = client.post("/jobs/import", files={"file": ("BRCA1.analysis.zip", raw, "application/zip")})
        assert imported.status_code == 200, imported.text
        new_id = imported.json()["job_id"]
        job = client.get(f"/jobs/{new_id}").json()
        tools = client.get(f"/jobs/{new_id}/tools/results", params={"variant_id": BRCA1.variant_id}).json()
    assert run.await_count == 0 and len(client.calls) == calls  # nothing was run again

    assert job["status"] == "done" and job["shared"]["includes_notes"] is False
    assert job["results"][0]["acmg"]["classification"] == "Likely pathogenic"  # as exported
    types = [e["type"] for e in job["events"]]
    assert types[0] == "shared_analysis" and types[-1] == "job_finished" and "variant_result" in types
    run_ = next(t for t in tools if t["skill"] == "esm_inverse_folding")
    assert run_["args"] == {"designs": "8"} and run_["result"]["evidence"][0]["views"][0]["kind"] == "alignment"

    assert variant_db.get(BRCA1.variant_id) is None  # the colleague's variant database is not changed
    entry = next(e for e in client.get("/history").json() if e["id"] == new_id)
    assert entry["shared"] is True and entry["variants"][0]["classification"] == "Likely pathogenic"

    # analysis.json on its own opens too; it can be shared again.
    alone = zipfile.ZipFile(io.BytesIO(raw)).read("analysis.json")
    again = client.post("/jobs/import", files={"file": ("analysis.json", alone, "application/json")})
    assert again.status_code == 200
    reshared = json.loads(_zip(client.get(f"/jobs/{again.json()['job_id']}/share")).read("analysis.json"))
    assert reshared["shared"]["job_id"] == job_id


def test_shared_analysis_keeps_its_classes_beside_the_colleagues_curation(client):
    job_id = _analysed(client)
    raw = client.get(f"/jobs/{job_id}/share").content
    client.put(f"/variants/{BRCA1.variant_id}/curation", json={"evidence": [], "override": {"classification": None}})
    new_id = client.post("/jobs/import", files={"file": ("a.zip", raw, "application/zip")}).json()["job_id"]
    assert client.get(f"/jobs/{new_id}").json()["results"][0]["acmg"]["classification"] == "Likely pathogenic"
    assert client.get(f"/jobs/{job_id}").json()["results"][0]["acmg"]["classification"] == "Uncertain significance"


def test_files_that_are_not_a_shared_analysis(client):
    for name, raw, why in [("x.json", b"{}", "not an analysis"), ("x.txt", b"hello", "neither"),
                           ("x.json", json.dumps({"format": share.FORMAT, "version": 99, "results": [{}]}).encode(), "newer version")]:
        response = client.post("/jobs/import", files={"file": (name, raw, "application/octet-stream")})
        assert response.status_code == 422 and why in response.json()["detail"]
    empty = io.BytesIO()
    zipfile.ZipFile(empty, "w").writestr("other.txt", "x")
    response = client.post("/jobs/import", files={"file": ("x.zip", empty.getvalue(), "application/zip")})
    assert response.status_code == 422 and "no analysis.json" in response.json()["detail"]


def test_vcf_keeps_no_sample_columns():
    vcf = {"header": ["##fileformat=VCFv4.2", "##SAMPLE=<ID=proband>"],
           "columns": "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tproband",
           "records": ["17\t43045712\t.\tG\tA\t50\tPASS\tDP=30\tGT\t0/1"], "ids": {"1": ["x"]}}
    out = share._vcf(vcf)
    assert out["header"] == ["##fileformat=VCFv4.2"]
    assert out["columns"].split("\t")[-1] == "INFO" and out["records"] == ["17\t43045712\t.\tG\tA\t50\tPASS\tDP=30"]


def test_readable_pages_lay_tables_and_alignments_out_as_the_app():
    long = "Summary: a pattern the model tracks. " * 10
    view = {"kind": "table", "title": "SAE features", "data": {"columns": ["Feature", "Description", "Wildtype"],
                                                               "rows": [[10015, long, 0.594]]}}
    page = share.tools_page({"variant": {"variant_id": "x"}, "annotations": {}}, {}, {
        "x|esm_sae_features|{}": {"skill": "esm_sae_features", "ok": True, "evidence": [{"summary": "", "views": [view, ALIGNMENT.model_dump()]}]}})
    assert '<td class="long"><div class="clamp">' in page and "Show more" in page  # clamped like the app, not squeezing the rest
    assert '<td class="num short">0.594</td>' in page
    assert "overflow-wrap:anywhere" not in page
    spec = json.loads(__import__("html").unescape(page.split('data-aln="')[1].split('"><pre>')[0]))
    assert [r["identity"] for r in spec["rows"]] == ["", "0.9%"]  # identities are percentages already
    assert spec["rows"][0]["seq"] == ALIGNMENT.data["rows"][0]["seq"] and spec["mark"] == 1667
