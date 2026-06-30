/*
 * demo.c - drive the controllers on a simulated plant and print the
 * closed-loop step responses as ASCII plots plus a few quality metrics.
 *
 * Plant: first-order lag (PT1)   G(s) = K / (1 + T*s)
 * simulated with the explicit Euler method.
 *
 * Build & run:  make run     (or)   ./demo
 */
#include "controllers.h"

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* ---- simulated first-order plant (PT1) --------------------------- */
typedef struct { double K, T, y; } PT1;

static double pt1_step(PT1 *p, double u, double dt)
{
    /* T*y' + y = K*u  ->  y += dt/T*(K*u - y) */
    p->y += (dt / p->T) * (p->K * u - p->y);
    return p->y;
}

/* ---- one closed-loop run, stored into caller buffers ------------- */
typedef struct {
    double overshoot_pct;   /* peak overshoot relative to setpoint   */
    double steady_error;    /* |w - y| at the end of the run         */
    double settle_time;     /* time to stay within 2% band (s)       */
} Metrics;

/* print a compact ASCII plot of y[] (0..1.x range) over time */
static void ascii_plot(const char *title, const double *y, int n,
                       double dt, double setpoint)
{
    const int rows = 12;
    const int cols = 60;
    double ymax = setpoint * 1.4;
    int r, c;

    printf("\n%s   (setpoint = %.2f, '*' = y, '-' = setpoint)\n", title,
           setpoint);
    for (r = rows; r >= 0; --r) {
        double level = ymax * (double)r / rows;
        printf("%5.2f |", level);
        for (c = 0; c < cols; ++c) {
            int idx = (int)((double)c / cols * n);
            double v = y[idx];
            double band = ymax / rows / 2.0;
            if (fabs(v - level) <= band)               putchar('*');
            else if (fabs(setpoint - level) <= band)   putchar('-');
            else                                        putchar(' ');
        }
        putchar('\n');
    }
    printf("      +");
    for (c = 0; c < cols; ++c) putchar('-');
    printf("\n      0%*.1fs\n", cols - 1, n * dt);
}

static Metrics run_loop(const char *title, PIDController *ctrl,
                        double setpoint, double dt, int steps)
{
    PT1 plant = { 1.0, 2.0, 0.0 };  /* K=1, T=2s */
    double *y = (double *)calloc((size_t)steps, sizeof(double));
    Metrics m = { 0.0, 0.0, 0.0 };
    double peak = 0.0;
    int settled_idx = steps - 1;
    int k;

    if (!y) {
        fprintf(stderr, "run_loop: out of memory\n");
        return m;
    }

    for (k = 0; k < steps; ++k) {
        double meas = plant.y;
        double u = pid_update(ctrl, setpoint, meas, dt);
        double out = pt1_step(&plant, u, dt);
        y[k] = out;
        if (out > peak) peak = out;
    }

    /* settling time: last time the response left the +-2% band */
    for (k = 0; k < steps; ++k) {
        if (fabs(y[k] - setpoint) > 0.02 * setpoint)
            settled_idx = k;
    }

    m.overshoot_pct = setpoint > 0.0 ? (peak - setpoint) / setpoint * 100.0
                                     : 0.0;
    if (m.overshoot_pct < 0.0) m.overshoot_pct = 0.0;
    m.steady_error = fabs(setpoint - y[steps - 1]);
    m.settle_time  = (settled_idx + 1) * dt;

    ascii_plot(title, y, steps, dt, setpoint);
    printf("      overshoot = %5.1f %%   steady-state error = %.4f   "
           "settling(2%%) = %.2f s\n",
           m.overshoot_pct, m.steady_error, m.settle_time);

    free(y);
    return m;
}

/* on/off controllers share this little driver */
static void run_onoff(const char *title,
                      double (*law)(void *, double, double), void *ctrl,
                      double setpoint, double dt, int steps)
{
    PT1 plant = { 1.0, 2.0, 0.0 };
    double *y = (double *)calloc((size_t)steps, sizeof(double));
    int k;
    if (!y) {
        fprintf(stderr, "run_onoff: out of memory\n");
        return;
    }
    for (k = 0; k < steps; ++k) {
        double u = law(ctrl, setpoint, plant.y);
        y[k] = pt1_step(&plant, u, dt);
    }
    ascii_plot(title, y, steps, dt, setpoint);
    free(y);
}

static double two_pos_law(void *c, double w, double y)
{ return two_pos_update((TwoPositionController *)c, w, y); }
static double three_pos_law(void *c, double w, double y)
{ return three_pos_update((ThreePositionController *)c, w, y); }

int main(void)
{
    const double dt = 0.05;
    const double w  = 1.0;     /* unit step set-point */
    const int steps = 600;     /* 30 s */

    printf("=====================================================\n");
    printf(" Regelung / Control demo - PT1 plant  G(s)=1/(1+2s)\n");
    printf("=====================================================\n");

    /* --- continuous controllers --- */
    PIDController p   = p_make(2.0);
    PIDController pi  = pi_make(2.0, 1.0);
    PIDController pid = pid_make(2.0, 1.0, 0.8);
    pid.tau_d = 0.1;  /* filter the derivative a little */

    /* a saturated PI to show anti-windup keeps things sane */
    PIDController pi_sat = pi_make(2.0, 1.0);
    pid_set_output_limits(&pi_sat, 0.0, 1.5);

    run_loop("P-Regler  Kp=2",                 &p,      w, dt, steps);
    run_loop("PI-Regler Kp=2, Ki=1",           &pi,     w, dt, steps);
    run_loop("PID-Regler Kp=2, Ki=1, Kd=0.8",  &pid,    w, dt, steps);
    run_loop("PI-Regler (output limited 0..1.5, anti-windup)",
             &pi_sat, w, dt, steps);

    /* --- on/off controllers --- */
    TwoPositionController two = two_pos_make(0.0, 2.0, 0.1);
    ThreePositionController three = three_pos_make(-2.0, 2.0, 0.1, 0.04);
    run_onoff("Zweipunktregler (0/2, hyst=0.1)", two_pos_law, &two,
              w, dt, steps);
    run_onoff("Dreipunktregler (-2/0/2, dead=0.1, hyst=0.04)",
              three_pos_law, &three, w, dt, steps);

    printf("\nDone.\n");
    return 0;
}
