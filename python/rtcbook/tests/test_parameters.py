import control as ct
import pytest
import rtcbook

def test_current_T1a():
    p = rtcbook.parameters("T1a")
    assert (p.J, p.B, p.Ka, p.Km, p.Vs) == (1.1e-05, 5.3368e-06, 0.06, 0.0698, 12.0)
    assert p.doc["J"] == "Total inertia in kg-m^2"

def test_example_T1a_is_the_set_7_6_was_computed_with():
    p = rtcbook.parameters("T1a", examples=True)
    assert p.J == 1.3274e-05 and p.Ka == 0.06 and p.B == 5.336838761194645e-06
    assert p.Vs == 12.0 and "e3e55c9" in p.source

def test_example_T1a_reproduces_7_6_proportional_gain():
    # 7.6 prints K1 = 0.062 for a closed-loop pole at -20
    p = rtcbook.parameters("T1a", examples=True)
    GP = ct.tf([p.Ka * p.Km], [p.J, p.B])
    pole = ct.poles(ct.feedback(0.062 * GP, 1))[0].real
    assert pole == pytest.approx(-20, abs=0.1)

def test_values_are_read_only():
    p = rtcbook.parameters()
    with pytest.raises(AttributeError):
        p.J = 1.0

def test_unknown_system():
    with pytest.raises(ValueError, match="T1a"):
        rtcbook.parameters("T9")


def test_copy():
    import copy
    assert copy.copy(rtcbook.parameters()).J == 1.1e-05


def test_example_T1a_matches_the_frozen_file_beside_the_mat_files():
    import json
    from pathlib import Path
    f = Path(__file__).resolve().parents[3] / "matlab" / "elmech_params" / "T1a-examples-parameters.json"
    if not f.exists():
        pytest.skip("not in the rtc-book/source repository")
    assert rtcbook.parameters("T1a", examples=True).as_dict() == json.loads(f.read_text())["p"]
