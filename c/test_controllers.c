/*
 * test_controllers.c - lightweight assertion tests for the C library.
 * Exit code 0 = all good.  Build & run:  make test
 */
#include "controllers.h"

#include <stdio.h>
#include <math.h>

static int failures = 0;

#define CHECK(cond, msg)                                                \
    do {                                                                \
        if (!(cond)) {                                                  \
            printf("  FAIL: %s  (%s:%d)\n", msg, __FILE__, __LINE__);   \
            ++failures;                                                 \
        } else {                                                        \
            printf("  ok  : %s\n", msg);                               \
        }                                                               \
    } while (0)

#define CLOSE(a, b, tol) (fabs((a) - (b)) <= (tol))

/* P controller output is exactly Kp*e on the first step */
static void test_p(void)
{
    PIDController p = p_make(3.0);
    double u = pid_update(&p, 1.0, 0.0, 0.1);   /* e = 1 */
    printf("[P]\n");
    CHECK(CLOSE(u, 3.0, 1e-9), "u == Kp*e");
}

/* I controller integrates: after n equal steps u = Ki*e*n*dt */
static void test_i(void)
{
    PIDController c = i_make(2.0);
    double dt = 0.1, u = 0.0;
    int k;
    printf("[I]\n");
    for (k = 0; k < 5; ++k) u = pid_update(&c, 1.0, 0.0, dt);
    /* 5 steps of e=1, dt=0.1 -> integral=0.5 -> u = 2*0.5 = 1.0 */
    CHECK(CLOSE(u, 1.0, 1e-9), "integral accumulates linearly");
}

/* A PI loop on a PT1 plant must remove the steady-state error */
static void test_pi_no_steady_state_error(void)
{
    PIDController c = pi_make(2.0, 1.5);
    double K = 1.0, T = 2.0, y = 0.0, dt = 0.02, w = 1.0;
    int k;
    printf("[PI steady state]\n");
    for (k = 0; k < 4000; ++k) {
        double u = pid_update(&c, w, y, dt);
        y += (dt / T) * (K * u - y);
    }
    CHECK(CLOSE(y, w, 1e-3), "PI removes steady-state error");
}

/* A pure P loop on a PT1 plant keeps a non-zero steady-state error */
static void test_p_has_steady_state_error(void)
{
    PIDController c = p_make(2.0);
    double K = 1.0, T = 2.0, y = 0.0, dt = 0.02, w = 1.0;
    int k;
    printf("[P steady state]\n");
    for (k = 0; k < 4000; ++k) {
        double u = pid_update(&c, w, y, dt);
        y += (dt / T) * (K * u - y);
    }
    /* y_inf = Kp*K/(1+Kp*K) = 2/3 */
    CHECK(CLOSE(y, 2.0 / 3.0, 1e-2), "P leaves residual error ~ 2/3");
}

/* Output saturation must be honoured */
static void test_saturation(void)
{
    PIDController c = pi_make(10.0, 5.0);
    double u;
    pid_set_output_limits(&c, -1.0, 1.0);
    printf("[saturation]\n");
    u = pid_update(&c, 100.0, 0.0, 0.1);
    CHECK(u <= 1.0 + 1e-12 && u >= -1.0 - 1e-12, "output stays within limits");
}

/* Anti-windup (clamp) must keep the integrator bounded under saturation */
static void test_anti_windup(void)
{
    PIDController withaw = pi_make(1.0, 5.0);
    PIDController noaw   = pi_make(1.0, 5.0);
    int k;
    pid_set_output_limits(&withaw, -1.0, 1.0);
    withaw.antiwindup = PID_AW_CLAMP;
    pid_set_output_limits(&noaw, -1.0, 1.0);
    noaw.antiwindup = PID_AW_NONE;

    printf("[anti-windup]\n");
    /* hammer a large constant error so the output saturates hard */
    for (k = 0; k < 200; ++k) {
        pid_update(&withaw, 10.0, 0.0, 0.1);
        pid_update(&noaw,   10.0, 0.0, 0.1);
    }
    CHECK(fabs(withaw.integral) < fabs(noaw.integral),
          "clamping bounds the integrator vs. none");
}

/* Two-position controller switches with hysteresis */
static void test_two_position(void)
{
    TwoPositionController c = two_pos_make(0.0, 1.0, 0.2);  /* +-0.1 band */
    printf("[two-position]\n");
    /* far below setpoint -> ON */
    CHECK(CLOSE(two_pos_update(&c, 1.0, 0.0), 1.0, 1e-12), "below -> high");
    /* slightly above setpoint but inside band -> hold ON */
    CHECK(CLOSE(two_pos_update(&c, 1.0, 1.05), 1.0, 1e-12), "in band holds");
    /* clearly above setpoint -> OFF */
    CHECK(CLOSE(two_pos_update(&c, 1.0, 1.2), 0.0, 1e-12), "above -> low");
}

/* Three-position controller respects dead zone */
static void test_three_position(void)
{
    ThreePositionController c = three_pos_make(-1.0, 1.0, 0.4, 0.0);
    printf("[three-position]\n");
    CHECK(CLOSE(three_pos_update(&c, 1.0, 0.95), 0.0, 1e-12),
          "inside dead zone -> neutral");
    CHECK(CLOSE(three_pos_update(&c, 1.0, 0.0), 1.0, 1e-12),
          "large positive error -> high");
    CHECK(CLOSE(three_pos_update(&c, 1.0, 2.0), -1.0, 1e-12),
          "large negative error -> low");
}

/* Derivative-on-measurement must not produce a set-point kick */
static void test_derivative_kick(void)
{
    PIDController kick   = pid_make(1.0, 0.0, 1.0);
    PIDController nokick = pid_make(1.0, 0.0, 1.0);
    double u_kick, u_nokick;
    nokick.derivative_on_measurement = 1;
    printf("[derivative kick]\n");
    /* warm both up at e=0 */
    pid_update(&kick,   0.0, 0.0, 0.1);
    pid_update(&nokick, 0.0, 0.0, 0.1);
    /* sudden set-point jump, measurement unchanged */
    u_kick   = pid_update(&kick,   1.0, 0.0, 0.1);
    u_nokick = pid_update(&nokick, 1.0, 0.0, 0.1);
    CHECK(u_kick > u_nokick, "derivative-on-error kicks, on-measurement does not");
}

/* A pure PD loop, like P, keeps a non-zero steady-state error */
static void test_pd_steady_state_error(void)
{
    PIDController c = pd_make(2.0, 0.5);
    double K = 1.0, T = 2.0, y = 0.0, dt = 0.02, w = 1.0;
    int k;
    printf("[PD steady state]\n");
    for (k = 0; k < 4000; ++k) {
        double u = pid_update(&c, w, y, dt);
        y += (dt / T) * (K * u - y);
    }
    /* no integral action -> same residual as P: 2/3 */
    CHECK(CLOSE(y, 2.0 / 3.0, 1e-2), "PD leaves residual error ~ 2/3");
    CHECK(c.integral == 0.0, "PD never accumulates the integrator");
}

/* Back-calculation also bounds the integrator under saturation */
static void test_back_calculation(void)
{
    PIDController c = pi_make(1.0, 5.0);
    int k;
    pid_set_output_limits(&c, -1.0, 1.0);
    c.antiwindup = PID_AW_BACK_CALC;
    c.kaw = 1.0;
    printf("[back-calculation]\n");
    for (k = 0; k < 200; ++k) pid_update(&c, 10.0, 0.0, 0.1);
    CHECK(fabs(c.integral) < 5.0, "back-calculation keeps integrator bounded");
}

/* The derivative low-pass attenuates the D action on a step */
static void test_derivative_filter(void)
{
    PIDController raw  = pid_make(0.0, 0.0, 1.0);
    PIDController filt = pid_make(0.0, 0.0, 1.0);
    double u_raw, u_filt;
    filt.tau_d = 1.0;
    printf("[derivative filter]\n");
    pid_update(&raw,  0.0, 0.0, 0.1);
    pid_update(&filt, 0.0, 0.0, 0.1);
    u_raw  = pid_update(&raw,  1.0, 0.0, 0.1);
    u_filt = pid_update(&filt, 1.0, 0.0, 0.1);
    CHECK(fabs(u_filt) < fabs(u_raw), "tau_d filter attenuates the derivative");
}

/* Two-position inverted mode (cooling) reacts to overshoot */
static void test_two_position_invert(void)
{
    TwoPositionController c = two_pos_make(0.0, 1.0, 0.2);
    c.invert = 1;
    printf("[two-position cooling]\n");
    CHECK(CLOSE(two_pos_update(&c, 1.0, 2.0), 1.0, 1e-12), "too hot -> cool on");
    CHECK(CLOSE(two_pos_update(&c, 1.0, 0.0), 0.0, 1e-12), "cold -> cool off");
}

/* reset() clears the integrator and history */
static void test_reset(void)
{
    PIDController c = pi_make(1.0, 1.0);
    int k;
    printf("[reset]\n");
    for (k = 0; k < 10; ++k) pid_update(&c, 1.0, 0.0, 0.1);
    CHECK(c.integral != 0.0, "integrator accumulates before reset");
    pid_reset(&c);
    CHECK(c.integral == 0.0, "reset clears the integrator");
}

/* Factory helpers wire the gains as documented */
static void test_factories(void)
{
    PIDController p   = p_make(1.0);
    PIDController i   = i_make(2.0);
    PIDController pi  = pi_make(1.0, 2.0);
    PIDController pd  = pd_make(1.0, 3.0);
    PIDController pid = pid_make(1.0, 2.0, 3.0);
    PIDController std = pid_make_std(2.0, 2.0, 0.5);  /* -> ki=1, kd=1 */
    printf("[factories]\n");
    CHECK(p.kp == 1.0 && p.ki == 0.0 && p.kd == 0.0, "p_make");
    CHECK(i.kp == 0.0 && i.ki == 2.0 && i.kd == 0.0, "i_make");
    CHECK(pi.kp == 1.0 && pi.ki == 2.0, "pi_make");
    CHECK(pd.kp == 1.0 && pd.kd == 3.0, "pd_make");
    CHECK(pid.kp == 1.0 && pid.ki == 2.0 && pid.kd == 3.0, "pid_make");
    CHECK(CLOSE(std.ki, 1.0, 1e-12) && CLOSE(std.kd, 1.0, 1e-12),
          "pid_make_std converts standard form");
}

/* An inverted output range is rejected, leaving the limits unchanged */
static void test_output_limit_validation(void)
{
    PIDController c = pi_make(1.0, 1.0);
    printf("[limit validation]\n");
    pid_set_output_limits(&c, 1.0, -1.0);  /* invalid: ignored */
    CHECK(c.out_min == -INFINITY && c.out_max == INFINITY,
          "inverted limits are ignored");
}

int main(void)
{
    printf("Running C controller tests...\n");
    test_p();
    test_i();
    test_pi_no_steady_state_error();
    test_p_has_steady_state_error();
    test_pd_steady_state_error();
    test_saturation();
    test_anti_windup();
    test_back_calculation();
    test_derivative_filter();
    test_derivative_kick();
    test_two_position();
    test_two_position_invert();
    test_three_position();
    test_reset();
    test_factories();
    test_output_limit_validation();

    printf("\n%s\n", failures == 0 ? "ALL TESTS PASSED" : "SOME TESTS FAILED");
    return failures == 0 ? 0 : 1;
}
