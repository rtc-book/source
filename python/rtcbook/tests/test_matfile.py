import copy
import pickle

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


def test_copy_and_pickle(tmp_path):
    f = tmp_path / "x.mat"
    sio.savemat(f, {"Kp": 0.2, "p": {"J": 1.1e-5}})
    d = rtcbook.loadmat(f)
    assert copy.copy(d).Kp == 0.2
    assert pickle.loads(pickle.dumps(d)).p.J == 1.1e-5


def test_strings_cells_struct_arrays_and_empty(tmp_path):
    f = tmp_path / "types.mat"
    sio.savemat(f, {
        "name": "motor",
        "labels": np.array(["a", "bc"], dtype=object),
        "n": np.int32(7),
        "s": np.array([{"v": 1.0}, {"v": 2.0}], dtype=object).reshape(1, 2),
        "e": np.array([]),
    })
    d = rtcbook.loadmat(f)
    assert d.name == "motor" and isinstance(d.name, str)
    assert isinstance(d.labels, np.ndarray) and list(d.labels) == ["a", "bc"]
    assert d.n == 7 and isinstance(d.n, int)
    assert isinstance(d.s[0].v, float)
    assert isinstance(d.e, np.ndarray) and d.e.size == 0
    assert d.s.shape == (2,) and [x.v for x in d.s] == [1.0, 2.0]
    assert all(isinstance(x, rtcbook.MatData) for x in d.s)
