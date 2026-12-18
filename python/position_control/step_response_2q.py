"""The Python version of the book's figure fig:2q-step-response (section 8.5,
"Automatic design of target motor control"): the closed-loop step response of
the PIDF position controller tuned with rtcbook.pidtune(), continuous and
discrete, and the discrete control effort I_S(t) and v_S(t).

The design follows the Python text of 8.5 line for line. Run:

    uv run --with "rtcbook>=0.3.0" --with matplotlib python step_response_2q.py OUTDIR

It writes, in OUTDIR, the two subfigures as PDF (typeset by LuaLaTeX with the
book's fonts, newpxtext and newpxmath) and as SVG (converted from the PDF
with pdftocairo, as the book's other figure SVGs are):

    automatic-design-of-target-motor-control-2q-step-response-python-2q-step-response-python.{pdf,svg}
    automatic-design-of-target-motor-control-2q-step-response-u-python-2q-step-response-u-python.{pdf,svg}

Without lualatex on the PATH it falls back to matplotlib's own fonts.
"""
import os
import shutil
import subprocess
import sys

import matplotlib

HAVE_TEX = shutil.which("lualatex") is not None
if HAVE_TEX:
    matplotlib.use("pgf")
    matplotlib.rcParams.update({
        "pgf.texsystem": "lualatex",
        "pgf.rcfonts": False,
        "pgf.preamble": r"\usepackage{newpxtext}\usepackage{newpxmath}",
        "font.family": "serif",
    })
else:
    matplotlib.use("Agg")
matplotlib.rcParams.update({"font.size": 8.5, "axes.linewidth": 0.6})

import control as ct  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import rtcbook  # noqa: E402

BLUE, ORANGE = "#149be0", "#f36420"  # continuous, discrete
TEAL, CRIMSON = "#0b8f99", "#c5115a"  # I_S, v_S
STEM = "automatic-design-of-target-motor-control-"


def design():
    """8.5's design, as the Python text has it."""
    p = rtcbook.parameters("T1a", examples=True)
    tau = p.J / p.B                                   # time constant
    G = ct.tf([p.Ka * p.Km / p.B], [tau, 1])          # electromech. system tf
    s = ct.tf("s")
    GP = G / s                                        # plant tf, Theta/I_S
    H = ct.tf([1], [1])                               # unity feedback
    Tr = 0.04                                         # s, design rise time
    wc = 2 / Tr                                       # rad/s, crossover
    pid = rtcbook.pidtune(GP * H, "PIDF", wc)
    GC = pid.tf
    GCL = ct.feedback(GC * GP, H)
    T = 5e-3                                          # s, sample period
    GCd = ct.sample_system(GC, T, method="tustin")
    GPd = ct.sample_system(GP, T, method="tustin")
    Hd = ct.sample_system(H, T, method="tustin")
    GCLd = ct.feedback(GCd * GPd, Hd)
    R_deg = 25                                        # deg, command
    R_rad = R_deg * np.pi / 180
    t = np.arange(0, 0.2 + T / 2, T)
    Theta = R_rad * ct.step_response(GCL, t).outputs
    ThetaT = R_rad * ct.step_response(GCLd, t).outputs
    U_R = ct.feedback(GCd, GPd * Hd)
    u = R_rad * ct.step_response(U_R, t).outputs
    u_c = u * p.Ka
    u_v = (p.R * u_c[:-1]
           + p.L * np.diff(u_c) / T
           + p.Km * np.diff(ThetaT) / T)
    # a fine time grid for the continuous curve
    tc = np.linspace(0, 0.2, 2001)
    Thetac = R_rad * ct.step_response(GCL, tc).outputs
    return dict(pid=pid, t=t, tc=tc, Thetac=Thetac, ThetaT=ThetaT,
                u_c=u_c, u_v=u_v)


def grid(ax):
    ax.set_xticks(np.arange(0, 0.2001, 0.02))
    ax.xaxis.set_major_formatter("{x:g}")
    ax.minorticks_on()
    ax.grid(True, which="major", color="0.75", lw=0.5)
    ax.grid(True, which="minor", color="0.9", lw=0.4)
    ax.set_axisbelow(True)


def save(fig, outdir, name):
    pdf = os.path.join(outdir, f"{STEM}{name}-{name}.pdf")
    fig.savefig(pdf)
    plt.close(fig)
    svg = pdf[:-4] + ".svg"
    if shutil.which("pdftocairo"):
        subprocess.run(["pdftocairo", "-svg", pdf, svg], check=True)
    else:
        print(f"pdftocairo not found; no {svg}", file=sys.stderr)
    return pdf


def main(outdir):
    d = design()
    print(d["pid"])
    # output angle, continuous and discrete
    fig, ax = plt.subplots(figsize=(5.0, 1.66), layout="constrained")
    ax.plot(d["tc"], np.rad2deg(d["Thetac"]), color=BLUE, lw=1.1,
            label="continuous")
    ax.plot(d["t"], np.rad2deg(d["ThetaT"]), "o", ms=3.2, mfc="none",
            mec=ORANGE, mew=1.0, label="discrete")
    ax.set_xlim(0, 0.2)
    ax.set_ylim(0, 30)
    ax.tick_params(labelbottom=False)
    ax.set_ylabel(r"output $\Theta_J(t)$ response, deg")
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.02), frameon=False)
    grid(ax)
    print(save(fig, outdir, "2q-step-response-python"))
    # control effort: current (left) and voltage (right)
    t = d["t"]
    fig, ax = plt.subplots(figsize=(4.5, 1.94), layout="constrained")
    ax.step(t, 1e3 * d["u_c"], where="post", color=TEAL, lw=1.1)
    ax.set_xlim(0, 0.2)
    ax.set_ylim(-100, 400)
    ax.set_xlabel("time, s")
    ax.set_ylabel(r"source $I_S(t)$ response, mA", color=TEAL)
    ax.tick_params(axis="y", colors=TEAL)
    ax.set_xticks(np.arange(0, 0.2001, 0.02))
    ax.xaxis.set_major_formatter("{x:g}")
    ax2 = ax.twinx()
    ax2.step(t[:-1], d["u_v"], where="post", color=CRIMSON, lw=1.1)
    ax2.set_ylim(-5, 10.5)
    ax2.set_ylabel(r"$v_S(t)$, V", color=CRIMSON)
    ax2.tick_params(axis="y", colors=CRIMSON)
    ax2.spines["left"].set_color(TEAL)
    ax2.spines["right"].set_color(CRIMSON)
    print(save(fig, outdir, "2q-step-response-u-python"))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
