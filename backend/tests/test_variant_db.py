"""The variant database (variant_db.py, variants.py): reuse instead of calling the services again, staleness,
reruns, and the curator's comment and clinical evidence (services/manual_evidence.py)."""

import json
import time
import unittest
from unittest import mock

import pytest

import variant_db
from normalization import NormalizedVariant
from services import manual_evidence

BRCA1 = NormalizedVariant(chrom="17", pos=43045712, ref="G", alt="A", build="GRCh38",
                          input="17-43045712-G-A", input_format="vcf", left_aligned=True)


def _assessment(framework):
    criteria = [{"code": "PM2", "strength": "supporting", "rationale": "rare", "source": "gnomAD v4", "ref": "", "sources": []},
                {"code": "PP3", "strength": "supporting", "rationale": "REVEL", "source": "VEP", "ref": "", "sources": []}]
    return {"criteria": criteria, "classification": "Uncertain significance", "classified_by": "rules",
            "rules_classification": "Uncertain significance", "framework": framework, "points": 2,
            "table5": "Uncertain significance", "clinvar": None, "lovd": [], "notes": [], "rationale": "",
            "categories": [{"name": "Population", "sources": [], "codes": ["PM2", "BA1", "BS1"], "criteria": ["PM2"]}]}


def fake_result(variant):
    by_fw = {fw: _assessment(fw) for fw in ("clingen", "clingen_table5", "acmg2015")}
    return {"variant": {**variant.model_dump(), "variant_id": variant.variant_id, "build_variant_id": variant.build_variant_id},
            "annotations": {"gene": "BRCA1", "hgvsc": "NM_007294.4:c.5000C>T", "consequence": ["missense_variant"]},
            "evidence": [], "scores": [], "failed_tools": [], "literature": [],
            "acmg": by_fw["clingen"], "acmg_by_framework": by_fw}


@pytest.fixture
def client():
    from fastapi.testclient import TestClient

    import jobs
    import main

    calls = []

    async def fake_chain(chain, ctx, emit, keep=None):
        calls.append(ctx.variant.variant_id)
        return fake_result(ctx.variant)

    with mock.patch.object(jobs, "normalize", lambda text, build=None, **kw: [BRCA1]), \
            mock.patch.object(jobs, "run_chain", fake_chain), TestClient(main.app) as c:
        c.calls = calls
        yield c


def wait(client, job_id):
    for _ in range(200):
        job = client.get(f"/jobs/{job_id}").json()
        if job["status"] != "running":
            return job
        time.sleep(0.02)
    raise AssertionError("job did not finish")


def test_second_request_is_answered_from_the_database(client):
    first = wait(client, client.post("/jobs", json={"variant": "17-43045712-G-A"}).json()["job_id"])
    assert first["status"] == "done" and client.calls == [BRCA1.variant_id]
    assert first["results"][0]["database"]["reused"] is False

    second = wait(client, client.post("/jobs", json={"variant": "NM_007294.4:c.5000C>T"}).json()["job_id"])
    assert client.calls == [BRCA1.variant_id]  # no new annotation
    assert "variant_from_database" in [e["type"] for e in second["events"]]
    assert second["results"][0]["database"]["reused"] is True
    assert second["results"][0]["annotations"]["gene"] == "BRCA1"

    forced = wait(client, client.post("/jobs", json={"variant": "17-43045712-G-A", "force": True}).json()["job_id"])
    assert forced["status"] == "done" and len(client.calls) == 2


def test_dashboard_listing_rerun_and_open(client):
    wait(client, client.post("/jobs", json={"variant": "17-43045712-G-A"}).json()["job_id"])
    listing = client.get("/variants").json()
    assert listing["stale_after_days"] == 90
    [row] = listing["variants"]
    assert (row["gene"], row["variant_type"], row["classification"], row["stale"]) == ("BRCA1", "SNV", "Uncertain significance", False)
    assert row["classifications"]["acmg2015"] == "Uncertain significance"

    opened = client.post(f"/variants/{BRCA1.variant_id}/open").json()["job_id"]
    job = client.get(f"/jobs/{opened}").json()
    assert job["status"] == "done" and job["results"][0]["database"]["reused"] is True
    assert opened not in [e["id"] for e in client.get("/history").json()]  # opening does not add to the history

    rerun = wait(client, client.post("/variants/rerun", json={"variant_ids": [BRCA1.variant_id]}).json()["job_id"])
    assert rerun["status"] == "done" and len(client.calls) == 2
    assert client.post("/variants/rerun", json={"variant_ids": ["1-1-A-G"]}).status_code == 404

    assert client.delete(f"/variants/{BRCA1.variant_id}").json() == {"deleted": True}
    assert client.get("/variants").json()["variants"] == []


def test_stale_after_the_chosen_term(client):
    wait(client, client.post("/jobs", json={"variant": "17-43045712-G-A"}).json()["job_id"])
    with variant_db._db() as con:
        con.execute("UPDATE variants SET updated_at = ?", (time.time() - 100 * variant_db.DAY,))
    with mock.patch.object(variant_db, "stale_after_days", lambda: 90):
        assert client.get("/variants").json()["variants"][0]["stale"] is True
    with mock.patch.object(variant_db, "stale_after_days", lambda: 365):
        assert client.get("/variants").json()["variants"][0]["stale"] is False
    with mock.patch.object(variant_db, "stale_after_days", lambda: 0):  # 0: never stale
        assert client.get("/variants").json()["variants"][0]["stale"] is False


def test_clinical_evidence_moves_the_class_and_survives_a_rerun(client):
    job_id = client.post("/jobs", json={"variant": "17-43045712-G-A"}).json()["job_id"]
    wait(client, job_id)
    url = f"/variants/{BRCA1.variant_id}/curation"
    bad = client.put(url, json={"evidence": [{"code": "PX9"}]})
    assert bad.status_code == 422 and "not an ACMG/AMP criterion" in bad.json()["detail"]

    out = client.put(url, json={"comment": "Seen in two families at our lab.",
                                "evidence": [{"code": "PS4", "note": "4 unrelated probands", "reference": "lab cases"},
                                             {"code": "PP1", "strength": "moderate"}]}).json()["result"]
    acmg = out["acmg"]
    assert acmg["points"] == 2 + 4 + 2 and acmg["classification"] == "Likely pathogenic"
    assert acmg["auto"]["classification"] == "Uncertain significance"
    assert [c["code"] for c in acmg["criteria"] if c.get("manual")] == ["PS4", "PP1"]
    assert acmg["notes"][0].startswith("Manual evidence: 2 items")
    assert out["database"]["comment"] == "Seen in two families at our lab."
    assert out["acmg_by_framework"]["acmg2015"]["classification"] == "Likely pathogenic"  # PS4 + PP1 at moderate: Table 5 likely pathogenic

    # The open job, the dashboard and the history show the curated class.
    assert client.get(f"/jobs/{job_id}").json()["results"][0]["acmg"]["classification"] == "Likely pathogenic"
    assert client.get("/variants").json()["variants"][0]["classification"] == "Likely pathogenic"
    assert next(e for e in client.get("/history").json() if e["id"] == job_id)["variants"][0]["classification"] == "Likely pathogenic"

    # A rerun annotates again; the curator's evidence and comment stay and are counted again.
    rerun = wait(client, client.post("/variants/rerun", json={"variant_ids": [BRCA1.variant_id]}).json()["job_id"])
    assert rerun["results"][0]["acmg"]["classification"] == "Likely pathogenic"
    assert rerun["results"][0]["database"]["comment"] == "Seen in two families at our lab."

    # Keeping the comment, removing the evidence: back to the rules' class.
    cleared = client.put(url, json={"evidence": []}).json()["result"]
    assert cleared["acmg"]["classification"] == "Uncertain significance" and "auto" not in cleared["acmg"]
    assert cleared["database"]["comment"] == "Seen in two families at our lab."
    assert client.put("/variants/1-1-A-G/curation", json={"comment": "x"}).status_code == 404


def test_manual_criterion_replaces_the_rules_one_and_is_idempotent():
    result = fake_result(BRCA1)
    evidence = [{"code": "PM2", "strength": "moderate", "points": None, "note": "absent in our 5000 controls"}]
    once = manual_evidence.apply(result, evidence)
    twice = manual_evidence.apply(once, evidence)
    assert once["acmg"] == twice["acmg"]
    pm2 = [c for c in twice["acmg"]["criteria"] if c["code"] == "PM2"]
    assert [c.get("manual") for c in pm2] == [True] and twice["acmg"]["points"] == 3
    assert [c["code"] for c in twice["acmg"]["replaced"]] == ["PM2"]
    assert manual_evidence.apply(twice, [])["acmg"] == result["acmg"]


def test_cnv_evidence_adds_points():
    cnv = fake_result(BRCA1)
    a = {**_assessment("cnv"), "criteria": [{"code": "1A", "points": 0, "rationale": "", "source": ""},
                                           {"code": "2A", "points": 0.9, "rationale": "", "source": ""}],
         "points": 0.9, "classification": "Likely pathogenic"}
    cnv["acmg"], cnv["acmg_by_framework"] = a, {"cnv": a}
    assert manual_evidence.kind(cnv) == "points"
    item = manual_evidence.check({"code": "4a", "points": "0.15"}, "points")
    out = manual_evidence.apply(cnv, [item])
    assert (out["acmg"]["points"], out["acmg"]["classification"]) == (1.05, "Pathogenic")
    with pytest.raises(ValueError):
        manual_evidence.check({"code": "PS4"}, "points")
    with pytest.raises(ValueError):
        manual_evidence.check({"code": "4A", "points": 5}, "points")


def test_import_from_saved_jobs(tmp_path, monkeypatch):
    import history

    monkeypatch.setattr(history, "HISTORY_DIR", tmp_path / "history")
    result = fake_result(BRCA1)
    from skills import CaseContext

    history.save({"id": "0123456789ab", "kind": "variant", "chain": "default", "status": "done", "created_at": 1_700_000_000,
                  "results": [result], "prefetch": {BRCA1.variant_id: {}},
                  "cases": {BRCA1.variant_id: CaseContext(variant=BRCA1).model_dump(mode="json")}})
    assert variant_db.real_import_history() == 1
    assert variant_db.real_import_history() == 0  # once
    stored = variant_db.lookup(BRCA1.variant_id, "default")
    assert stored["updated_at"] == 1_700_000_000 and stored["result"]["annotations"]["gene"] == "BRCA1"
    # The blob is encrypted; the columns the dashboard filters on are not.
    with variant_db._db() as con:
        row = con.execute("SELECT data, gene FROM variants").fetchone()
    assert row["gene"] == "BRCA1" and not row["data"].startswith("{")
    json.dumps(variant_db.listing())


if __name__ == "__main__":
    unittest.main()


from normalization.sv import NormalizedSV  # noqa: E402

HTT = NormalizedSV(chrom="4", pos=3074877, end=3074933, ref="N", alt="<CNV:TR>", build="GRCh38", input="HTT CAG 45",
                   input_format="vcf", left_aligned=True, kind="tr", sv_type="TR", motif="CAG", repeat_count=45, ref_count=19)


def tr_result(variant_id=None):
    r = fake_result(HTT)
    a = {**_assessment("tr"), "criteria": [], "classification": "Pathogenic"}
    r["acmg"], r["acmg_by_framework"] = a, {"tr": a}
    if variant_id:  # as saved by an older version, whose id for repeats had no motif or count
        r["variant"]["variant_id"] = variant_id
    return r


def test_rerun_of_a_repeat_keeps_one_row(client):
    from skills import CaseContext

    case = CaseContext(variant=HTT).model_dump(mode="json")
    variant_db.store(tr_result("4-3074877-3074933-TR"), case, {}, "tr", "0123456789ab")
    [row] = variant_db.listing()["variants"]
    assert row["variant_id"] == HTT.variant_id == "4-3074877-3074933-TR-CAG-45"  # stored under the current id

    import jobs
    with mock.patch.object(jobs, "run_chain", lambda chain, ctx, emit, keep=None: _async(tr_result())):
        job = wait(client, client.post("/variants/rerun", json={"variant_ids": [HTT.variant_id]}).json()["job_id"])
    assert job["status"] == "done"
    assert [r["variant_id"] for r in variant_db.listing()["variants"]] == [HTT.variant_id]


async def _async(value):
    return value


def test_rows_under_an_older_id_are_merged(client):
    from skills import CaseContext

    case = CaseContext(variant=HTT).model_dump(mode="json")
    variant_db.store(tr_result(), case, {}, "tr", "0123456789ab", updated_at=time.time() - 50)
    variant_db.set_curation(HTT.variant_id, "Newer comment", None)
    # A row written by the earlier version, under the old spelling, with its own comment.
    with variant_db._db() as con:
        con.execute("INSERT INTO variants (variant_id, build_variant_id, variant_type, created_at, updated_at, data, comment) "
                    "VALUES (?, ?, 'Repeat', ?, ?, ?, ?)",
                    ("4-3074877-3074933-TR", "GRCh38-4-3074877-3074933-TR", time.time() - 100, time.time() - 100,
                     variant_db._enc(json.dumps({"result": tr_result("4-3074877-3074933-TR"), "case": case, "prefetch": {}})),
                     variant_db._enc("Older comment")))
    assert len(variant_db.listing()["variants"]) == 2
    assert variant_db.merge_duplicates() == 1
    [row] = variant_db.listing()["variants"]
    assert row["variant_id"] == HTT.variant_id and row["comment"] == "Older comment\n\nNewer comment"
    assert variant_db.merge_duplicates() == 0


def test_cnv_row_lists_its_genes_and_size():
    from skills import CaseContext

    cnv = NormalizedSV(chrom="22", pos=18912231, end=21465672, ref="N", alt="<DEL>", build="GRCh38", input="chr22:18912231-21465672 del",
                       input_format="text", left_aligned=True, kind="cnv", sv_type="DEL")
    r = fake_result(cnv)
    r["annotations"] = {"cnv_genes": [{"symbol": s, "biotype": "protein_coding"} for s in ("TBX1", "COMT", "HIRA")]
                        + [{"symbol": "MIR185", "biotype": "miRNA"}]}
    variant_db.store(r, CaseContext(variant=cnv).model_dump(mode="json"), {}, "cnv", "0123456789ab")
    [row] = variant_db.listing()["variants"]
    assert (row["genes"], row["length"], row["variant_type"]) == (["TBX1", "COMT", "HIRA"], 2553442, "CNV")


def test_manual_class_overrides_and_survives_a_rerun(client):
    job_id = client.post("/jobs", json={"variant": "17-43045712-G-A"}).json()["job_id"]
    wait(client, job_id)
    url = f"/variants/{BRCA1.variant_id}/curation"
    assert client.put(url, json={"override": {"classification": "Likely benign", "reason": ""}}).status_code == 422
    assert client.put(url, json={"override": {"classification": "Benign-ish", "reason": "x"}}).status_code == 422

    out = client.put(url, json={"evidence": [{"code": "PS4"}],
                                "override": {"classification": "likely benign", "reason": "Segregation against in 3 families"}}).json()["result"]
    acmg = out["acmg"]
    assert (acmg["classification"], acmg["classified_by"]) == ("Likely benign", "manual")
    assert acmg["override"]["computed"] == "Likely pathogenic"  # the evidence's class stays visible
    assert acmg["notes"][0].startswith("Manual class: set to Likely benign")
    assert out["acmg_by_framework"]["acmg2015"]["classification"] == "Likely benign"
    assert out["database"]["override"]["reason"] == "Segregation against in 3 families"
    [row] = client.get("/variants").json()["variants"]
    assert (row["classification"], row["computed_classification"]) == ("Likely benign", "Likely pathogenic")
    assert client.get(f"/jobs/{job_id}").json()["results"][0]["acmg"]["classification"] == "Likely benign"

    # A comment-only save keeps the class; a rerun keeps it too.
    assert client.put(url, json={"comment": "ok"}).json()["result"]["acmg"]["classification"] == "Likely benign"
    rerun = wait(client, client.post("/variants/rerun", json={"variant_ids": [BRCA1.variant_id]}).json()["job_id"])
    assert rerun["results"][0]["acmg"]["classification"] == "Likely benign"
    assert rerun["results"][0]["acmg"]["override"]["computed"] == "Likely pathogenic"

    # Removing it: back to the computed class, evidence still counted.
    cleared = client.put(url, json={"override": None}).json()["result"]
    assert cleared["acmg"]["classification"] == "Likely pathogenic" and "override" not in cleared["acmg"]
    assert not any(n.startswith("Manual class") for n in cleared["acmg"]["notes"])
    assert client.get("/variants").json()["variants"][0]["classification"] == "Likely pathogenic"


def test_export_table_and_json_lines(client):
    import csv
    import io

    wait(client, client.post("/jobs", json={"variant": "17-43045712-G-A"}).json()["job_id"])
    vid = BRCA1.variant_id
    client.put(f"/variants/{vid}/curation", json={"comment": "proband 12", "evidence": [
        {"code": "PS4", "strength": "moderate", "note": "three families", "reference": "PMID:1"}]})

    out = client.post("/variants/export", json={"format": "csv"})
    assert out.status_code == 200 and out.headers["content-type"].startswith("text/csv")
    assert "attachment" in out.headers["content-disposition"] and out.headers["x-variant-count"] == "1"
    rows = list(csv.DictReader(io.StringIO(out.text)))
    assert len(rows) == 1
    r = rows[0]
    assert r["variant_id"] == vid and r["gene"] == "BRCA1" and r["hgvsc"] == "NM_007294.4:c.5000C>T"
    assert r["acmg_PM2"] == "1" and r["acmg_PP3"] == "1" and r["acmg_PS4"] == "2" and r["acmg_PVS1"] == "0"
    assert r["class_auto"] == "Uncertain significance"  # the automatically retrieved evidence alone: 2 points
    assert r["class_computed"] == r["class"] == "Uncertain significance" and r["acmg_points"] == "4" and r["acmg_points_auto"] == "2"
    assert r["curator_criteria"] == "PS4"
    assert "comment" not in r and "proband" not in out.text and "three families" not in out.text  # notes only when asked

    with_notes = client.post("/variants/export", json={"format": "tsv", "include_notes": True})
    header, line = with_notes.text.splitlines()
    assert dict(zip(header.split("\t"), line.split("\t")))["comment"] == "proband 12"

    lines = client.post("/variants/export", json={"format": "jsonl", "variant_ids": [vid, "unknown"]}).text.splitlines()
    assert len(lines) == 1
    record = json.loads(lines[0])
    assert record["row"]["acmg_PS4"] == 2 and record["result"]["acmg"]["auto"]["classification"] == "Uncertain significance"
    assert "proband" not in lines[0] and "three families" not in lines[0]

    assert client.post("/variants/export", json={"format": "csv", "variant_ids": []}).text.count("\n") == 1  # header only

    groups = {g["key"]: g["columns"] for g in client.post("/variants/export/columns", json={}).json()["groups"]}
    assert "revel" in groups["predictors"] and "gnomad_af" in groups["population"] and "acmg_PS4" in groups["criteria"]
    assert groups["notes"] == ["comment", "curator_notes"]
    picked = client.post("/variants/export", json={"format": "csv", "columns": ["gene", "class_auto", "acmg_PS4"]}).text
    assert picked.splitlines() == ["variant_id,gene,acmg_PS4,class_auto", f"{vid},BRCA1,2,Uncertain significance"]
    only_row = json.loads(client.post("/variants/export", json={"format": "jsonl", "columns": ["gene"], "full_record": False}).text)
    assert only_row == {"row": {"variant_id": vid, "gene": "BRCA1"}}


def test_export_puts_main_scores_under_short_names():
    import csv
    import io

    from services import export

    result = fake_result(BRCA1)
    result["scores"] = [{"tool": "REVEL", "name": "missense score", "value": 0.91, "display": "0.91"},
                        {"tool": "gnomAD v4", "name": "allele frequency", "value": 1.2e-6, "display": "1.2e-6"},
                        {"tool": "ESM2 650M", "name": "LLR mutant vs wildtype", "value": -7.5, "display": "-7.5"}]
    entry = {"variant_id": BRCA1.variant_id, "build_variant_id": BRCA1.build_variant_id, "variant_type": "SNV"}
    r = next(csv.DictReader(io.StringIO(export.table([{"entry": entry, "result": result}]))))
    assert r["revel"] == "0.91" and r["gnomad_af"] == "1.2e-06" and r["cadd_phred"] == ""
    assert r["score_esm2_650m_llr_mutant_vs_wildtype"] == "-7.5"
