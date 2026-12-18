import numpy as np
import scipy.io as sio
import rtcbook

def test_struct_scalars_and_vectors(tmp_path):
    f = tmp_path / "Lab7.mat"
    sio.savemat(f, {"wJ": np.arange(5.0), "Kp": 0.2, "p": {"J": 1.1e-5, "B": 5.3e-6}})
    d = rtcbook.loadmat(f)
    assert d.Kp == 0.2 and isinstance(d.Kp, float)
    assert d.wJ.shape == (5,) and d["wJ"][4] == 4.0
    assert d.p.J == 1.1e-5 and "p" in d and set(d.keys()) == {"wJ", "Kp", "p"}

def test_reads_a_parameter_file(tmp_path):
    f = tmp_path / "params.mat"
    sio.savemat(f, {"p": {"Ka": 0.06}, "p_doc": {"Ka": "Amplifier gain in A/V"}})
    d = rtcbook.loadmat(f)
    assert d.p.Ka == 0.06 and d.p_doc.Ka == "Amplifier gain in A/V"
