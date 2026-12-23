"""rtcbook's tuner is the package pidtuner, under the names the book uses."""

import importlib
from importlib.metadata import requires

import pidtuner
import pytest

import rtcbook
import rtcbook.tuning

NAMES_OF_0_8 = ["PID", "REFERENCES", "LoopCheck", "Model", "Reference", "TunedPID", "amigo", "check_loop", "half_rule",
                "least_error", "least_error_at", "load_error", "simc", "step_model"]
MODULES_OF_0_8 = ["controllers", "crossover", "designs", "margins", "models", "noise", "optimal", "references", "result",
                  "rules", "tune"]


def test_pidtune_is_pidtuners_pid_tune():
    assert rtcbook.pidtune is pidtuner.pid_tune


def test_pid_tune_is_exported_too():
    # pidtuner's messages name the function pid_tune, so that name must work here.
    assert rtcbook.pid_tune is pidtuner.pid_tune


@pytest.mark.parametrize("name", ["PID", "amigo", "simc"])
def test_the_other_names_are_pidtuners(name):
    assert getattr(rtcbook, name) is getattr(pidtuner, name)


@pytest.mark.parametrize("name", NAMES_OF_0_8)
def test_rtcbook_tuning_keeps_the_names_of_0_8(name):
    assert getattr(rtcbook.tuning, name) is getattr(pidtuner, name)


def test_rtcbook_tuning_keeps_pidtune():
    assert rtcbook.tuning.pidtune is pidtuner.pid_tune


@pytest.mark.parametrize("name", MODULES_OF_0_8)
def test_rtcbook_tuning_keeps_the_modules_of_0_8(name):
    theirs = importlib.import_module(f"pidtuner.{name}")
    assert importlib.import_module(f"rtcbook.tuning.{name}") is theirs
    assert getattr(rtcbook.tuning, name) is theirs


def test_installing_rtcbook_installs_pidtuner():
    assert any(r.lower().replace("_", "-").startswith("python-pidtuner") for r in requires("rtcbook"))
