"""Unit tests for the Python controller library (standard-library only).

Run with::

    python3 -m unittest -v
    # or simply
    python3 test_controllers.py
"""
import unittest

from controllers import (
    AntiWindup,
    P,
    I,
    PI,
    PD,
    PID,
    pid_std,
    PIDController,
    TwoPositionController,
    ThreePositionController,
)


def simulate_pt1(controller, *, setpoint=1.0, K=1.0, T=2.0, dt=0.02, steps=4000):
    """Run a closed loop on a first-order plant and return the final output."""
    y = 0.0
    for _ in range(steps):
        u = controller.update(setpoint, y, dt)
        y += (dt / T) * (K * u - y)
    return y


class TestPIDCore(unittest.TestCase):
    def test_p_output_is_kp_times_error(self):
        c = P(3.0)
        self.assertAlmostEqual(c.update(1.0, 0.0, 0.1), 3.0)

    def test_i_accumulates_linearly(self):
        c = I(2.0)
        u = 0.0
        for _ in range(5):  # 5 steps of e=1, dt=0.1 -> integral 0.5 -> u 1.0
            u = c.update(1.0, 0.0, 0.1)
        self.assertAlmostEqual(u, 1.0)

    def test_pd_leaves_steady_state_error(self):
        # A PD controller has no integral action, so - like pure P - it leaves
        # the residual error Kp*K / (1 + Kp*K) = 2/3 on a PT1 plant.
        c = PD(2.0, 0.5)
        y = simulate_pt1(c)
        self.assertAlmostEqual(y, 2.0 / 3.0, places=2)
        self.assertEqual(c.integral, 0.0)  # integrator never accumulates

    def test_pi_removes_steady_state_error(self):
        y = simulate_pt1(PI(2.0, 1.5))
        self.assertAlmostEqual(y, 1.0, places=3)

    def test_p_leaves_steady_state_error(self):
        # y_inf = Kp*K / (1 + Kp*K) = 2/3 for Kp=2, K=1
        y = simulate_pt1(P(2.0))
        self.assertAlmostEqual(y, 2.0 / 3.0, places=2)

    def test_standard_form_matches_parallel(self):
        # kp=2, Ti=2 -> ki=1 ; Td=0.5 -> kd=1
        std = pid_std(2.0, ti=2.0, td=0.5)
        self.assertAlmostEqual(std.ki, 1.0)
        self.assertAlmostEqual(std.kd, 1.0)


class TestSaturationAndWindup(unittest.TestCase):
    def test_output_respects_limits(self):
        c = PI(10.0, 5.0)
        c.set_output_limits(-1.0, 1.0)
        u = c.update(100.0, 0.0, 0.1)
        self.assertLessEqual(u, 1.0)
        self.assertGreaterEqual(u, -1.0)

    def test_inverted_limits_raise(self):
        c = PI(1.0, 1.0)
        with self.assertRaises(ValueError):
            c.set_output_limits(1.0, -1.0)

    def test_clamp_bounds_integrator(self):
        with_aw = PI(1.0, 5.0)
        with_aw.set_output_limits(-1.0, 1.0)
        with_aw.antiwindup = AntiWindup.CLAMP

        no_aw = PI(1.0, 5.0)
        no_aw.set_output_limits(-1.0, 1.0)
        no_aw.antiwindup = AntiWindup.NONE

        for _ in range(200):
            with_aw.update(10.0, 0.0, 0.1)
            no_aw.update(10.0, 0.0, 0.1)
        self.assertLess(abs(with_aw.integral), abs(no_aw.integral))

    def test_back_calculation_bounds_integrator(self):
        c = PI(1.0, 5.0, antiwindup=AntiWindup.BACK_CALC, kaw=1.0)
        c.set_output_limits(-1.0, 1.0)
        for _ in range(200):
            c.update(10.0, 0.0, 0.1)
        # integrator should not run away beyond what the limit needs
        self.assertLess(abs(c.integral), 5.0)


class TestDerivative(unittest.TestCase):
    def test_derivative_on_measurement_avoids_kick(self):
        kick = PID(1.0, 0.0, 1.0)
        nokick = PID(1.0, 0.0, 1.0, derivative_on_measurement=True)
        kick.update(0.0, 0.0, 0.1)
        nokick.update(0.0, 0.0, 0.1)
        u_kick = kick.update(1.0, 0.0, 0.1)      # set-point jump
        u_nokick = nokick.update(1.0, 0.0, 0.1)
        self.assertGreater(u_kick, u_nokick)

    def test_derivative_filter_attenuates(self):
        unf = PID(0.0, 0.0, 1.0)
        filt = PID(0.0, 0.0, 1.0, tau_d=1.0)
        unf.update(0.0, 0.0, 0.1)
        filt.update(0.0, 0.0, 0.1)
        u_unf = unf.update(1.0, 0.0, 0.1)
        u_filt = filt.update(1.0, 0.0, 0.1)
        self.assertLess(abs(u_filt), abs(u_unf))


class TestTwoPosition(unittest.TestCase):
    def test_switching_with_hysteresis(self):
        c = TwoPositionController(out_low=0.0, out_high=1.0, hysteresis=0.2)
        self.assertEqual(c.update(1.0, 0.0), 1.0)   # below -> on
        self.assertEqual(c.update(1.0, 1.05), 1.0)  # inside band -> hold on
        self.assertEqual(c.update(1.0, 1.2), 0.0)   # clearly above -> off
        self.assertEqual(c.update(1.0, 0.95), 0.0)  # inside band -> hold off
        self.assertEqual(c.update(1.0, 0.8), 1.0)   # clearly below -> on

    def test_invert_for_cooling(self):
        c = TwoPositionController(0.0, 1.0, 0.2, invert=True)
        self.assertEqual(c.update(1.0, 2.0), 1.0)   # too hot -> cool on
        self.assertEqual(c.update(1.0, 0.0), 0.0)   # cold -> cool off


class TestThreePosition(unittest.TestCase):
    def test_dead_zone_and_branches(self):
        c = ThreePositionController(out_low=-1.0, out_high=1.0,
                                    dead_zone=0.4, hysteresis=0.0)
        self.assertEqual(c.update(1.0, 0.95), 0.0)  # small error -> neutral
        self.assertEqual(c.update(1.0, 0.0), 1.0)   # large +error -> high
        self.assertEqual(c.update(1.0, 2.0), -1.0)  # large -error -> low (flip)

    def test_hysteresis_holds_branch(self):
        c = ThreePositionController(out_low=-1.0, out_high=1.0,
                                    dead_zone=0.1, hysteresis=0.04)
        # on=0.07, off=0.03
        self.assertEqual(c.update(1.0, 0.0), 1.0)    # e=1 -> high
        self.assertEqual(c.update(1.0, 0.95), 1.0)   # e=0.05 in band -> hold
        self.assertEqual(c.update(1.0, 0.98), 0.0)   # e=0.02 < off -> neutral


class TestMirrorsC(unittest.TestCase):
    """Sanity checks that the dataclass wiring matches the documented API."""

    def test_factories_set_expected_gains(self):
        self.assertEqual((P(1).kp, P(1).ki, P(1).kd), (1, 0, 0))
        self.assertEqual((I(1).kp, I(1).ki, I(1).kd), (0, 1, 0))
        self.assertEqual((PI(1, 2).kp, PI(1, 2).ki), (1, 2))
        self.assertEqual((PD(1, 2).kp, PD(1, 2).kd), (1, 2))
        self.assertEqual((PID(1, 2, 3).kp, PID(1, 2, 3).ki, PID(1, 2, 3).kd),
                         (1, 2, 3))

    def test_reset_clears_state(self):
        c = PI(1.0, 1.0)
        for _ in range(10):
            c.update(1.0, 0.0, 0.1)
        self.assertNotEqual(c.integral, 0.0)
        c.reset()
        self.assertEqual(c.integral, 0.0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
