/*
 * controllers.c - implementation of the classic controllers.
 * See controllers.h for the API and notation.
 */
#include "controllers.h"

#include <math.h>   /* INFINITY, fabs */

/* ------------------------------------------------------------------ */
/* small helpers                                                       */
/* ------------------------------------------------------------------ */

static double clamp(double v, double lo, double hi)
{
    if (v < lo) return lo;
    if (v > hi) return hi;
    return v;
}

/* ------------------------------------------------------------------ */
/* PID family                                                          */
/* ------------------------------------------------------------------ */

PIDController pid_make(double kp, double ki, double kd)
{
    PIDController c;
    c.kp = kp;
    c.ki = ki;
    c.kd = kd;
    c.tau_d = 0.0;
    c.out_min = -INFINITY;
    c.out_max =  INFINITY;
    c.bias = 0.0;
    c.antiwindup = PID_AW_CLAMP;
    c.kaw = 0.0;
    c.derivative_on_measurement = 0;

    c.integral = 0.0;
    c.prev_error = 0.0;
    c.prev_measurement = 0.0;
    c.d_filt = 0.0;
    c.initialized = 0;
    return c;
}

PIDController p_make(double kp)              { return pid_make(kp, 0.0, 0.0); }
PIDController i_make(double ki)              { return pid_make(0.0, ki, 0.0); }
PIDController pi_make(double kp, double ki)  { return pid_make(kp, ki, 0.0); }
PIDController pd_make(double kp, double kd)  { return pid_make(kp, 0.0, kd); }

PIDController pid_make_std(double kp, double ti, double td)
{
    /* standard form -> parallel gains */
    double ki = (ti > 0.0) ? kp / ti : 0.0;
    double kd = (td > 0.0) ? kp * td : 0.0;
    return pid_make(kp, ki, kd);
}

void pid_set_output_limits(PIDController *c, double out_min, double out_max)
{
    /* Reject an inverted range (a programming error) and leave the existing
     * limits untouched, mirroring the precondition the Python port enforces
     * with a ValueError. */
    if (out_min > out_max)
        return;
    c->out_min = out_min;
    c->out_max = out_max;
}

void pid_reset(PIDController *c)
{
    c->integral = 0.0;
    c->prev_error = 0.0;
    c->prev_measurement = 0.0;
    c->d_filt = 0.0;
    c->initialized = 0;
}

double pid_update(PIDController *c, double setpoint, double measurement,
                  double dt)
{
    double e, proportional, derivative, raw_d, alpha;
    double new_integral, integral_term, u, u_sat;
    double d_input, d_prev;

    if (dt <= 0.0)
        return clamp(c->kp * (setpoint - measurement) + c->bias,
                     c->out_min, c->out_max);

    e = setpoint - measurement;
    proportional = c->kp * e;

    /* ---- derivative term (on error or on measurement) ------------- */
    if (c->initialized) {
        if (c->derivative_on_measurement) {
            /* d/dt of (w - y) with w const = -dy/dt -> avoids set-point kick */
            d_input = -measurement;
            d_prev  = -c->prev_measurement;
        } else {
            d_input = e;
            d_prev  = c->prev_error;
        }
        raw_d = (d_input - d_prev) / dt;
    } else {
        raw_d = 0.0;
    }
    /* first-order low-pass on the derivative (tau_d == 0 -> no filter) */
    alpha = (c->tau_d > 0.0) ? dt / (c->tau_d + dt) : 1.0;
    c->d_filt += alpha * (raw_d - c->d_filt);
    derivative = c->kd * c->d_filt;

    /* ---- integral term + anti-windup ------------------------------ */
    /* Only run the integrator when it actually contributes, so P/PD
     * controllers never accumulate a meaningless (and unbounded) state. */
    if (c->ki != 0.0) {
        new_integral = c->integral + e * dt;
        integral_term = c->ki * new_integral;
    } else {
        new_integral = c->integral;
        integral_term = 0.0;
    }

    u = proportional + integral_term + derivative + c->bias;
    u_sat = clamp(u, c->out_min, c->out_max);

    if (c->ki != 0.0) {
        switch (c->antiwindup) {
        case PID_AW_CLAMP:
            /* Freeze the integrator only when it would push deeper into the
             * active saturation limit; otherwise commit the update. */
            if ((u > c->out_max && e > 0.0) || (u < c->out_min && e < 0.0)) {
                /* keep old integral */
            } else {
                c->integral = new_integral;
            }
            break;
        case PID_AW_BACK_CALC:
            /* Bleed the integrator back toward the realisable output. */
            c->integral = new_integral + c->kaw * (u_sat - u) * dt;
            break;
        case PID_AW_NONE:
        default:
            c->integral = new_integral;
            break;
        }
    }

    /* ---- store state for next step -------------------------------- */
    c->prev_error = e;
    c->prev_measurement = measurement;
    c->initialized = 1;

    return u_sat;
}

/* ------------------------------------------------------------------ */
/* Zweipunktregler                                                     */
/* ------------------------------------------------------------------ */

TwoPositionController two_pos_make(double out_low, double out_high,
                                   double hysteresis)
{
    TwoPositionController c;
    c.out_low = out_low;
    c.out_high = out_high;
    c.hysteresis = hysteresis;
    c.invert = 0;
    c.state = 0;
    return c;
}

double two_pos_update(TwoPositionController *c, double setpoint,
                      double measurement)
{
    double e = setpoint - measurement;
    double half = c->hysteresis / 2.0;

    if (c->invert) e = -e;   /* cooling: react to overshoot instead */

    if (c->state) {
        /* currently ON -> switch off once we are clearly above set-point */
        if (e < -half) c->state = 0;
    } else {
        /* currently OFF -> switch on once we drop clearly below set-point */
        if (e > half) c->state = 1;
    }
    return c->state ? c->out_high : c->out_low;
}

/* ------------------------------------------------------------------ */
/* Dreipunktregler                                                     */
/* ------------------------------------------------------------------ */

ThreePositionController three_pos_make(double out_low, double out_high,
                                       double dead_zone, double hysteresis)
{
    ThreePositionController c;
    c.out_low = out_low;
    c.out_neutral = 0.0;
    c.out_high = out_high;
    c.dead_zone = dead_zone;
    c.hysteresis = hysteresis;
    c.state = 0;
    return c;
}

double three_pos_update(ThreePositionController *c, double setpoint,
                        double measurement)
{
    double e = setpoint - measurement;
    double half_dead = c->dead_zone / 2.0;
    double half_hyst = c->hysteresis / 2.0;
    double on  = half_dead + half_hyst;   /* edge to leave the neutral zone */
    double off = half_dead - half_hyst;   /* edge to return to neutral      */

    if (off < 0.0) off = 0.0;

    /* Phase 1: relax the active branch back toward neutral if the error
     * has fallen inside that branch's turn-off threshold. */
    if (c->state > 0) {
        if (e < off)  c->state = 0;
    } else if (c->state < 0) {
        if (e > -off) c->state = 0;
    }

    /* Phase 2: engage a branch from neutral. Running this after phase 1
     * lets a hard swing flip +1 -> -1 (or back) in a single update. */
    if (c->state == 0) {
        if      (e >  on) c->state =  1;
        else if (e < -on) c->state = -1;
    }

    if (c->state > 0) return c->out_high;
    if (c->state < 0) return c->out_low;
    return c->out_neutral;
}
