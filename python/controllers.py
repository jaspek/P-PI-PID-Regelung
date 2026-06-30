"""Klassische Regler / Classical controllers.

A small, dependency-free Python library of the classic feedback controllers
used in control engineering (Regelungstechnik). It mirrors the companion C
library in ``../c`` one-to-one:

    * :class:`PIDController`          - one configurable parallel-form core
      with the :func:`P`, :func:`I`, :func:`PI`, :func:`PD`, :func:`PID`
      factory helpers for the classic special cases.
    * :class:`TwoPositionController`  - Zweipunktregler (on/off + hysteresis)
    * :class:`ThreePositionController`- Dreipunktregler (dead zone + hysteresis)

Notation (German / English)::

    w  Fuehrungsgroesse / setpoint
    y  Regelgroesse     / process variable (measurement)
    e  Regeldifferenz   / error            (e = w - y)
    u  Stellgroesse     / control output

Everything is discrete-time and works on an explicit time step ``dt`` (in
seconds), so the same controller can be driven at any sample rate.

The library only uses the standard library, so it runs anywhere Python does.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from enum import Enum

__all__ = [
    "AntiWindup",
    "PIDController",
    "P",
    "I",
    "PI",
    "PD",
    "PID",
    "pid_std",
    "TwoPositionController",
    "ThreePositionController",
]


def _clamp(value: float, lo: float, hi: float) -> float:
    """Return *value* limited to the closed interval ``[lo, hi]``."""
    if value < lo:
        return lo
    if value > hi:
        return hi
    return value


class AntiWindup(Enum):
    """Strategy that stops the integrator winding up under saturation."""

    NONE = "none"          #: no protection
    CLAMP = "clamp"        #: conditional integration (freeze while saturated)
    BACK_CALC = "back_calc"  #: back-calculation, needs ``kaw = 1/Tt``


@dataclass
class PIDController:
    """Configurable P / I / PI / PD / PID controller (parallel form).

    The control law is ``u = kp*e + ki * integral(e) + kd * de/dt`` followed by
    optional output saturation and anti-windup. Set the unused gains to ``0``
    to obtain the simpler controllers, or use the :func:`P`/:func:`PI`/...
    factory helpers below.

    Args:
        kp: Proportional gain.
        ki: Integral gain.
        kd: Derivative gain.
        tau_d: Derivative low-pass time constant in seconds (``0`` disables
            the filter).
        out_min: Lower output saturation bound.
        out_max: Upper output saturation bound.
        bias: Constant feed-forward added to the output.
        antiwindup: Anti-windup strategy, see :class:`AntiWindup`.
        kaw: Back-calculation gain (``1/Tt``); only used for
            :attr:`AntiWindup.BACK_CALC`.
        derivative_on_measurement: If ``True`` differentiate ``-y`` instead of
            ``e`` to avoid the derivative kick on set-point changes.
    """

    kp: float = 0.0
    ki: float = 0.0
    kd: float = 0.0
    tau_d: float = 0.0
    out_min: float = -math.inf
    out_max: float = math.inf
    bias: float = 0.0
    antiwindup: AntiWindup = AntiWindup.CLAMP
    kaw: float = 0.0
    derivative_on_measurement: bool = False

    # --- internal state (not part of the public constructor surface) ---
    _integral: float = field(default=0.0, init=False, repr=False)
    _prev_error: float = field(default=0.0, init=False, repr=False)
    _prev_measurement: float = field(default=0.0, init=False, repr=False)
    _d_filt: float = field(default=0.0, init=False, repr=False)
    _initialized: bool = field(default=False, init=False, repr=False)

    # convenient read-only views of the internal state -------------------
    @property
    def integral(self) -> float:
        """Current value of the running integral of the error."""
        return self._integral

    def set_output_limits(self, out_min: float, out_max: float) -> None:
        """Configure output saturation (and thereby the anti-windup effect).

        Precondition: ``out_min <= out_max``. Raises :class:`ValueError` on an
        inverted range (the C port ignores the call for the same misuse).
        """
        if out_min > out_max:
            raise ValueError("out_min must not exceed out_max")
        self.out_min = out_min
        self.out_max = out_max

    def reset(self) -> None:
        """Clear the integrator, derivative filter and history."""
        self._integral = 0.0
        self._prev_error = 0.0
        self._prev_measurement = 0.0
        self._d_filt = 0.0
        self._initialized = False

    def update(self, setpoint: float, measurement: float, dt: float) -> float:
        """Advance one time step and return the (saturated) control output.

        Args:
            setpoint: Desired value ``w``.
            measurement: Current process value ``y``.
            dt: Time step in seconds; must be ``> 0`` for the I/D terms to act.

        Returns:
            The control output ``u`` after saturation.
        """
        if dt <= 0.0:
            return _clamp(self.kp * (setpoint - measurement) + self.bias,
                          self.out_min, self.out_max)

        e = setpoint - measurement
        proportional = self.kp * e

        # --- derivative term (on error or on measurement) ---------------
        if self._initialized:
            if self.derivative_on_measurement:
                # d/dt of (w - y) for constant w is -dy/dt -> no set-point kick
                d_input = -measurement
                d_prev = -self._prev_measurement
            else:
                d_input = e
                d_prev = self._prev_error
            raw_d = (d_input - d_prev) / dt
        else:
            raw_d = 0.0
        # first-order low-pass on the derivative (tau_d == 0 -> no filter)
        alpha = dt / (self.tau_d + dt) if self.tau_d > 0.0 else 1.0
        self._d_filt += alpha * (raw_d - self._d_filt)
        derivative = self.kd * self._d_filt

        # --- integral term + anti-windup --------------------------------
        # Only run the integrator when it actually contributes, so P/PD
        # controllers never accumulate a meaningless (and unbounded) state.
        if self.ki != 0.0:
            new_integral = self._integral + e * dt
            integral_term = self.ki * new_integral
        else:
            new_integral = self._integral
            integral_term = 0.0

        u = proportional + integral_term + derivative + self.bias
        u_sat = _clamp(u, self.out_min, self.out_max)

        if self.ki != 0.0:
            if self.antiwindup is AntiWindup.CLAMP:
                # Freeze the integrator only when it would push deeper into
                # the active saturation limit; otherwise commit the update.
                pushing_out = (u > self.out_max and e > 0.0) or \
                              (u < self.out_min and e < 0.0)
                if not pushing_out:
                    self._integral = new_integral
            elif self.antiwindup is AntiWindup.BACK_CALC:
                # Bleed the integrator back toward the realisable output.
                self._integral = new_integral + self.kaw * (u_sat - u) * dt
            else:  # AntiWindup.NONE
                self._integral = new_integral

        # --- store state for next step ----------------------------------
        self._prev_error = e
        self._prev_measurement = measurement
        self._initialized = True

        return u_sat


# --------------------------------------------------------------------------
# Factory helpers for the classic special cases.
# --------------------------------------------------------------------------

def P(kp: float, **kw) -> PIDController:
    """Pure proportional controller."""
    return PIDController(kp=kp, **kw)


def I(ki: float, **kw) -> PIDController:  # noqa: E743 - name matches theory
    """Pure integral controller."""
    return PIDController(ki=ki, **kw)


def PI(kp: float, ki: float, **kw) -> PIDController:
    """Proportional-integral controller."""
    return PIDController(kp=kp, ki=ki, **kw)


def PD(kp: float, kd: float, **kw) -> PIDController:
    """Proportional-derivative controller."""
    return PIDController(kp=kp, kd=kd, **kw)


def PID(kp: float, ki: float, kd: float, **kw) -> PIDController:
    """Full proportional-integral-derivative controller."""
    return PIDController(kp=kp, ki=ki, kd=kd, **kw)


def pid_std(kp: float, ti: float = 0.0, td: float = 0.0, **kw) -> PIDController:
    """Build a PID from the standard ("time-constant") form.

    ``u = kp * (e + 1/Ti * integral(e) + Td * de/dt)``. Pass ``ti <= 0`` to
    drop the I part and ``td <= 0`` to drop the D part.
    """
    ki = kp / ti if ti > 0.0 else 0.0
    kd = kp * td if td > 0.0 else 0.0
    return PIDController(kp=kp, ki=ki, kd=kd, **kw)


# --------------------------------------------------------------------------
# Zweipunktregler - two-position (bang-bang) controller.
# --------------------------------------------------------------------------

@dataclass
class TwoPositionController:
    """On/off controller with switching hysteresis (Schaltdifferenz).

    Args:
        out_low: Output while "off".
        out_high: Output while "on".
        hysteresis: Total width of the switching band.
        invert: ``False`` for heating (turn on when ``y < w``), ``True`` for
            cooling (turn on when ``y > w``).
    """

    out_low: float
    out_high: float
    hysteresis: float
    invert: bool = False
    _state: int = field(default=0, init=False, repr=False)  # 0 low, 1 high

    @property
    def state(self) -> int:
        """Current switch state: ``0`` = low/off, ``1`` = high/on."""
        return self._state

    def reset(self) -> None:
        self._state = 0

    def update(self, setpoint: float, measurement: float) -> float:
        """Return ``out_high`` or ``out_low`` for the current measurement."""
        e = setpoint - measurement
        if self.invert:
            e = -e
        half = self.hysteresis / 2.0

        if self._state:
            if e < -half:        # clearly above set-point -> switch off
                self._state = 0
        else:
            if e > half:         # clearly below set-point -> switch on
                self._state = 1
        return self.out_high if self._state else self.out_low


# --------------------------------------------------------------------------
# Dreipunktregler - three-position controller.
# --------------------------------------------------------------------------

@dataclass
class ThreePositionController:
    """Three-position controller with a dead zone and hysteresis.

    Output is one of three levels (e.g. reverse / stop / forward). A central
    dead zone (Totzone) keeps the actuator idle for small errors, and the
    hysteresis prevents chattering at each switching edge.

    Args:
        out_low: Output for the negative branch (e.g. cool / reverse).
        out_high: Output for the positive branch (e.g. heat / forward).
        dead_zone: Total width of the neutral band.
        hysteresis: Total switching hysteresis at each edge.
        out_neutral: Output inside the dead zone (default ``0``).
    """

    out_low: float
    out_high: float
    dead_zone: float
    hysteresis: float = 0.0
    out_neutral: float = 0.0
    _state: int = field(default=0, init=False, repr=False)  # -1, 0, +1

    @property
    def state(self) -> int:
        """Current branch: ``-1`` low, ``0`` neutral, ``+1`` high."""
        return self._state

    def reset(self) -> None:
        self._state = 0

    def update(self, setpoint: float, measurement: float) -> float:
        """Return the low/neutral/high output for the current measurement."""
        e = setpoint - measurement
        half_dead = self.dead_zone / 2.0
        half_hyst = self.hysteresis / 2.0
        on = half_dead + half_hyst    # edge to leave the neutral zone
        off = max(half_dead - half_hyst, 0.0)  # edge to return to neutral

        # Phase 1: relax the active branch back toward neutral.
        if self._state > 0:
            if e < off:
                self._state = 0
        elif self._state < 0:
            if e > -off:
                self._state = 0

        # Phase 2: engage a branch from neutral. Running this after phase 1
        # lets a hard swing flip +1 -> -1 (or back) in a single update.
        if self._state == 0:
            if e > on:
                self._state = 1
            elif e < -on:
                self._state = -1

        if self._state > 0:
            return self.out_high
        if self._state < 0:
            return self.out_low
        return self.out_neutral
