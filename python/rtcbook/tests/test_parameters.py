import control as ct
import pytest
import rtcbook

def test_current_T1a():
    p = rtcbook.parameters("T1a")
    assert (p.J, p.B, p.Ka, p.Km, p.Vs) == (1.1e-05, 5.3368e-06, 0.06, 0.0698, 12.0)
    assert p.doc["J"] == "Total inertia in kg-m^2"

def test_example_T1a_is_the_set_the_examples_were_computed_with():
    p = rtcbook.parameters("T1a", examples=True)
    assert p.J == 1.1e-05 and p.Ka == 0.06 and p.B == 5.336838761194645e-06
    assert p.Vs == 12.0 and "cf502ea" in p.source

def test_example_T1a_reproduces_7_6_gains():
    # 7.6's PI gains: KP = K1 * K2 = 0.062 * 1.67 = 0.10354 for closed-loop poles
    # at Re(s) = -20. A P controller alone needs K1 = 0.0513 for a pole at -20.
    p = rtcbook.parameters("T1a", examples=True)
    GP = ct.tf([p.Ka * p.Km], [p.J, p.B])
    K1 = (20 * p.J - p.B) / (p.Ka * p.Km)
    assert K1 == pytest.approx(0.0513, abs=5e-5)
    assert ct.poles(ct.feedback(K1 * GP, 1))[0].real == pytest.approx(-20)
    KP, KI = 0.062 * 1.67, 0.062 * 1.67 * 20
    poles = ct.poles(ct.feedback(ct.tf([KP, KI], [1, 0]) * GP, 1))
    assert max(poles.real) == pytest.approx(-20, abs=0.1)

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
