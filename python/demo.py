#!/usr/bin/env python3
"""Drive the controllers on a simulated plant and show the step responses.

Plant: first-order lag (PT1)  ``G(s) = K / (1 + T*s)`` integrated with the
explicit Euler method - the exact same plant the C demo uses, so the two
implementations can be compared directly.

By default an ASCII plot is printed (no third-party packages needed). If
``matplotlib`` happens to be installed, ``--plot`` additionally writes
``step_responses.png``. Use ``--csv FILE`` to dump the raw trajectories.

Examples::

    python3 demo.py
    python3 demo.py --csv responses.csv
    python3 demo.py --plot
"""
from __future__ import annotations

import argparse
import math
from dataclasses import dataclass

from controllers import (
    P,
    PI,
    PID,
    TwoPositionController,
    ThreePositionController,
)


@dataclass
class PT1:
    """First-order lag plant ``T*y' + y = K*u``."""

    K: float = 1.0
    T: float = 2.0
    y: float = 0.0

    def step(self, u: float, dt: float) -> float:
        self.y += (dt / self.T) * (self.K * u - self.y)
        return self.y


def run_loop(controller, setpoint, dt, steps):
    """Simulate a closed loop and return the list of measured outputs."""
    plant = PT1()
    ys = []
    for _ in range(steps):
        u = controller.update(setpoint, plant.y, dt)
        ys.append(plant.step(u, dt))
    return ys


def run_onoff(controller, setpoint, dt, steps):
    plant = PT1()
    ys = []
    for _ in range(steps):
        u = controller.update(setpoint, plant.y)
        ys.append(plant.step(u, dt))
    return ys


def metrics(ys, setpoint, dt):
    """Return (overshoot_pct, steady_error, settling_time_2pct)."""
    peak = max(ys)
    overshoot = max((peak - setpoint) / setpoint * 100.0, 0.0) if setpoint else 0.0
    steady_error = abs(setpoint - ys[-1])
    settled_idx = len(ys) - 1
    for i, v in enumerate(ys):
        if abs(v - setpoint) > 0.02 * abs(setpoint):
            settled_idx = i
    return overshoot, steady_error, (settled_idx + 1) * dt


def ascii_plot(title, ys, dt, setpoint, rows=12, cols=60):
    n = len(ys)
    ymax = setpoint * 1.4
    print(f"\n{title}   (setpoint = {setpoint:.2f}, '*' = y, '-' = setpoint)")
    for r in range(rows, -1, -1):
        level = ymax * r / rows
        band = ymax / rows / 2.0
        line = []
        for c in range(cols):
            v = ys[int(c / cols * n)]
            if abs(v - level) <= band:
                line.append("*")
            elif abs(setpoint - level) <= band:
                line.append("-")
            else:
                line.append(" ")
        print(f"{level:5.2f} |" + "".join(line))
    print("      +" + "-" * cols)
    print(f"      0{(n * dt):>{cols - 1}.1f}s")


def maybe_matplotlib_plot(runs, dt, setpoint, filename):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("\n[--plot] matplotlib not installed; skipping PNG export.")
        return
    t = [i * dt for i in range(len(next(iter(runs.values()))))]
    plt.figure(figsize=(9, 5))
    for name, ys in runs.items():
        plt.plot(t, ys, label=name)
    plt.axhline(setpoint, color="k", ls="--", lw=0.8, label="setpoint")
    plt.xlabel("time [s]")
    plt.ylabel("y(t)")
    plt.title("Closed-loop step responses (PT1 plant)")
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(filename, dpi=120)
    print(f"\n[--plot] wrote {filename}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--csv", metavar="FILE", help="write trajectories to CSV")
    parser.add_argument("--plot", action="store_true",
                        help="also write step_responses.png (needs matplotlib)")
    args = parser.parse_args(argv)

    dt = 0.05
    w = 1.0
    steps = 600  # 30 s

    print("=====================================================")
    print(" Regelung / Control demo - PT1 plant  G(s)=1/(1+2s)")
    print("=====================================================")

    runs = {}
    continuous = {
        "P  (Kp=2)": P(2.0),
        "PI (Kp=2, Ki=1)": PI(2.0, 1.0),
        "PID (Kp=2, Ki=1, Kd=0.8)": PID(2.0, 1.0, 0.8, tau_d=0.1),
    }
    pi_sat = PI(2.0, 1.0)
    pi_sat.set_output_limits(0.0, 1.5)
    continuous["PI limited 0..1.5 (anti-windup)"] = pi_sat

    for name, ctrl in continuous.items():
        ys = run_loop(ctrl, w, dt, steps)
        runs[name] = ys
        ascii_plot(name, ys, dt, w)
        os, se, st = metrics(ys, w, dt)
        print(f"      overshoot = {os:5.1f} %   steady-state error = {se:.4f}"
              f"   settling(2%) = {st:.2f} s")

    onoff = {
        "Zweipunktregler (0/2, hyst=0.1)":
            TwoPositionController(0.0, 2.0, 0.1),
        "Dreipunktregler (-2/0/2, dead=0.1, hyst=0.04)":
            ThreePositionController(-2.0, 2.0, 0.1, 0.04),
    }
    for name, ctrl in onoff.items():
        ys = run_onoff(ctrl, w, dt, steps)
        runs[name] = ys
        ascii_plot(name, ys, dt, w)

    if args.csv:
        write_csv(args.csv, runs, dt)
        print(f"\nwrote {args.csv}")
    if args.plot:
        maybe_matplotlib_plot(runs, dt, w, "step_responses.png")

    print("\nDone.")


def write_csv(filename, runs, dt):
    import csv
    names = list(runs)
    n = len(next(iter(runs.values())))
    with open(filename, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["t"] + names)
        for i in range(n):
            writer.writerow([f"{i * dt:.4f}"] + [f"{runs[name][i]:.6f}"
                                                 for name in names])


if __name__ == "__main__":
    main()
