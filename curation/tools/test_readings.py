"""Tests of the rule that two separate agents read every number."""
import readings


def det(**k):
    return dict(dict(used=True, source="a2000x", location="Table 1", reported="1 M", verification={"level": "primary"}), **k)


def test_same_agent_twice_is_an_error(monkeypatch):
    row = dict(id="1", source="a2000x", mobley_id="m", first_reader="A", second_reader="A", third_reader="", result="agrees", resolution="", date="")
    monkeypatch.setattr(readings, "LOG", [row])
    assert any("same agent" in e for e in readings.check_log())
    row["second_reader"] = "B"
    assert readings.check_log() == []


def test_new_number_is_missing_until_logged(monkeypatch):
    monkeypatch.setattr(readings, "DONE", set())
    monkeypatch.setattr(readings, "OPEN", set())
    monkeypatch.setattr(readings, "UNDOCUMENTED", set())
    assert readings.worst(det(), "m") == "missing"
    monkeypatch.setattr(readings, "DONE", {("a2000x", "m")})
    assert readings.worst(det(), "m") == "separate"


def test_the_paired_paper_counts(monkeypatch):
    monkeypatch.setattr(readings, "_KEYS", ["b1999y"])
    monkeypatch.setattr(readings, "DONE", {("a2000x", "m")})
    monkeypatch.setattr(readings, "OPEN", set())
    monkeypatch.setattr(readings, "UNDOCUMENTED", set())
    assert readings.worst(det(location="Table 1; vapor pressure from B 1999"), "m") == "separate"  # one letter is not a name
    monkeypatch.setattr(readings, "_KEYS", ["baker1999y"])
    assert readings.worst(det(location="Table 1; vapor pressure from Baker 1999"), "m") == "missing"


def test_scripted_values_need_no_reader():
    assert readings.needed(det(location="ThermoML v2020-09-30, Lepori 2017")) == []


def test_log_has_no_problems():
    assert readings.check_log() == []


def test_unread_papers_say_why():
    import explain
    first = {"source": "duchowicz2020henry", "reason": "Listed by Sander; we have that paper, but have not yet looked for this number in it."}
    once = explain._why_unread(first)
    assert "collected values from other works" in once["reason"] and explain._why_unread(once) == once
    assert "not read" not in explain.unread_why("bowman1979aqueous")
