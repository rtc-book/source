import datetime as dt
import io

import control as ct
import numpy as np
import pytest

from rtcbook import sos2header, tf2sos

# The biquad MATLAB wrote for 8.5 (rtc-book/source cf502ea, myPIDF.h).
PIDF_8_5 = [14.27516, -28.19317, 13.91873, 1.0, -1.494424, 0.4944236]
WHEN = dt.datetime(2023, 7, 1, 19, 45, 39)


def test_header_has_the_lines_of_the_books_matlab_function():
    out = io.StringIO()
    sos2header(out, [PIDF_8_5], "PIDF", 0.005, "PIDF position control, wc = 50 r/s", now=WHEN)
    assert out.getvalue() == (
        "//---PIDF position control, wc = 50 r/s\n"
        "//---01-Jul-2023 19:45:39\n"
        "int PIDF_ns = 1; // number of sections\n"
        "uint32_t timeoutValue = 5000; // time interval - us; f_s = 200 Hz\n"
        "static\tstruct\tbiquad PIDF[]={ // define the array of floating point biquads\n"
        "        {1.427516e+01, -2.819317e+01, 1.391873e+01, 1.000000e+00, -1.494424e+00, 4.944236e-01, 0, 0, 0, 0, 0}\n"
        "        };\n"
    )


def test_two_sections_are_comma_separated_and_t_of_500_us(tmp_path):
    path = tmp_path / "myFilter.h"
    sos2header(path, np.ones((2, 6)), "myFilter", 0.0005, "x", now=WHEN)
    lines = path.read_text().splitlines()
    assert lines[2] == "int myFilter_ns = 2; // number of sections"
    assert lines[3] == "uint32_t timeoutValue = 500; // time interval - us; f_s = 2000 Hz"
    assert lines[5].endswith("0, 0, 0, 0, 0},") and lines[6].endswith("0, 0, 0, 0, 0}")
    assert lines[7] == "        };"


def test_tf2sos_of_a_biquad_is_the_biquad():
    Cd = ct.tf(PIDF_8_5[:3], PIDF_8_5[3:], 0.005)
    assert tf2sos(Cd) == pytest.approx(np.array([PIDF_8_5]))


def test_tf2sos_puts_poles_nearest_the_unit_circle_last():
    Cd = ct.tf([1.0], np.polymul([1, -1.8, 0.82], [1, -0.5, 0.06]), 0.001)
    sos = tf2sos(Cd)
    radii = [np.max(np.abs(np.roots(row[3:]))) for row in sos]
    assert radii == sorted(radii)
    assert np.allclose(np.polymul(sos[0, 3:], sos[1, 3:]), np.polymul([1, -1.8, 0.82], [1, -0.5, 0.06]))


def test_tf2sos_refuses_continuous():
    with pytest.raises(ValueError, match="discrete"):
        tf2sos(ct.tf([1], [1, 1]))


def test_bad_sos_shape():
    with pytest.raises(ValueError):
        sos2header(io.StringIO(), np.ones(5), "x", 0.005, "c")
