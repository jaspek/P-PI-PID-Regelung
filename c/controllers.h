/*
 * controllers.h - Klassische Regler / Classical controllers
 *
 * A small, dependency-free C library of the classic feedback controllers
 * used in control engineering (Regelungstechnik):
 *
 *   - P, I, PI, PD, PID   : one configurable, parallel-form PID core
 *   - Zweipunktregler     : two-position (on/off) controller with hysteresis
 *   - Dreipunktregler     : three-position controller with dead zone + hysteresis
 *
 * Notation (German / English):
 *   w  Fuehrungsgroesse / setpoint
 *   y  Regelgroesse     / process variable (measurement)
 *   e  Regeldifferenz   / error            (e = w - y)
 *   u  Stellgroesse     / control output
 *
 * Everything is discrete-time and works on an explicit time step `dt`
 * (in seconds), so the same controller can be driven at any sample rate.
 */
#ifndef CONTROLLERS_H
#define CONTROLLERS_H

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------ */
/* PID family (P / I / PI / PD / PID)                                   */
/* ------------------------------------------------------------------ */

/* Strategy used to stop the integrator from "winding up" while the
 * output is saturated. */
typedef enum {
    PID_AW_NONE = 0,   /* no protection                                   */
    PID_AW_CLAMP,      /* conditional integration (freeze while saturated)*/
    PID_AW_BACK_CALC   /* back-calculation, needs kaw = 1/Tt              */
} pid_antiwindup_t;

typedef struct {
    /* --- tuning (parallel form: u = kp*e + ki*Integral e + kd*de/dt) - */
    double kp;          /* proportional gain                              */
    double ki;          /* integral gain                                  */
    double kd;          /* derivative gain                                */

    /* --- options ---------------------------------------------------- */
    double tau_d;       /* derivative low-pass time constant [s], 0=off   */
    double out_min;     /* output saturation, lower bound                 */
    double out_max;     /* output saturation, upper bound                 */
    double bias;        /* constant feed-forward added to the output      */
    pid_antiwindup_t antiwindup;
    double kaw;         /* back-calculation gain (1/Tt)                   */
    int derivative_on_measurement; /* 1: differentiate -y (no kick), 0: e */

    /* --- internal state (do not touch) ------------------------------ */
    double integral;        /* running integral of the error             */
    double prev_error;      /* e[k-1]                                     */
    double prev_measurement;/* y[k-1]                                     */
    double d_filt;          /* filtered derivative state                 */
    int    initialized;     /* 0 until the first update()                 */
} PIDController;

/* Generic constructor (parallel gains). Output is unbounded, anti-windup
 * defaults to clamping, derivative acts on the error. */
PIDController pid_make(double kp, double ki, double kd);

/* Convenience factories for the classic special cases. */
PIDController p_make(double kp);                 /* pure P  */
PIDController i_make(double ki);                 /* pure I  */
PIDController pi_make(double kp, double ki);     /* PI      */
PIDController pd_make(double kp, double kd);     /* PD      */

/* Standard ("time-constant") form: u = kp * (e + 1/Ti integral + Td de/dt).
 * Pass ti <= 0 to drop the I part, td <= 0 to drop the D part. */
PIDController pid_make_std(double kp, double ti, double td);

/* Configure output saturation (and thereby enable the anti-windup effect).
 * Precondition: out_min <= out_max; an inverted range is ignored (the Python
 * port raises ValueError for the same misuse). */
void pid_set_output_limits(PIDController *c, double out_min, double out_max);

/* Clear all internal state (integrator, derivative, history). */
void pid_reset(PIDController *c);

/* Advance one time step and return the (saturated) control output u.
 * `dt` must be > 0. */
double pid_update(PIDController *c, double setpoint, double measurement, double dt);

/* ------------------------------------------------------------------ */
/* Zweipunktregler - two-position (bang-bang) controller               */
/* ------------------------------------------------------------------ */

typedef struct {
    double out_low;     /* output while "off"                            */
    double out_high;    /* output while "on"                             */
    double hysteresis;  /* total switching band width (Schaltdifferenz)  */
    int    invert;      /* 0: heating (y<w -> on), 1: cooling             */
    int    state;       /* internal: 0 = low, 1 = high                   */
} TwoPositionController;

TwoPositionController two_pos_make(double out_low, double out_high,
                                   double hysteresis);
double two_pos_update(TwoPositionController *c, double setpoint,
                      double measurement);

/* ------------------------------------------------------------------ */
/* Dreipunktregler - three-position controller                         */
/* ------------------------------------------------------------------ */

typedef struct {
    double out_low;     /* output for the negative branch (e.g. cool)    */
    double out_neutral; /* output inside the dead zone                   */
    double out_high;    /* output for the positive branch (e.g. heat)    */
    double dead_zone;   /* total width of the neutral band (Totzone)     */
    double hysteresis;  /* total switching hysteresis at each edge       */
    int    state;       /* internal: -1, 0, +1                           */
} ThreePositionController;

ThreePositionController three_pos_make(double out_low, double out_high,
                                       double dead_zone, double hysteresis);
double three_pos_update(ThreePositionController *c, double setpoint,
                        double measurement);

#ifdef __cplusplus
}
#endif

#endif /* CONTROLLERS_H */
