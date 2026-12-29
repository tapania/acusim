"""High-drive checks and two-channel accelerometer calibration."""
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares


@dataclass(frozen=True)
class Motor:
    re: float
    le: float
    bl: float
    cms: float
    rms: float
    mms: float
    sd: float
    xmax: float
    bl_drop: float = 0.
    stiffness_rise: float = 0.
    rise_c: float = 0.


def tone(motor, volume_l, hz, volts, *, count=1, vent=None, cycles=40, samples=96):
    """Matched drivers. Vent = (m², effective m, linear Pa s/m, dimensionless K).
    Lumped box, outward cone/vent velocities. Fixed copper temperature per run.
    """
    m = motor
    if (min(m.re, m.le, m.bl, m.cms, m.mms, m.sd, m.xmax, hz, volume_l, volts, count) <= 0
            or min(m.rms, m.stiffness_rise, m.rise_c) < 0 or not 0 <= m.bl_drop < 1
            or cycles < 8 or samples < 24):
        raise ValueError("invalid driver, stimulus or record")
    if vent is not None and (min(vent[:2]) <= 0 or min(vent[2:]) < 0):
        raise ValueError("invalid vent")
    area, length, resistance, k = vent if vent is not None else (0., 1., 0., 0.)
    rho, omega = 1.204, 2*np.pi*hz
    re = m.re*(1+.00393*m.rise_c)
    compliance = .001*volume_l/(rho*343**2)
    amplitude = volts*np.sqrt(2.)

    def rates(t, state):
        x, v, i, p, u = state
        ratio = (x/m.xmax)**2
        bl = m.bl / (1 + ratio*m.bl_drop/(1-m.bl_drop))
        restoring = x*(1+m.stiffness_rise*ratio)/m.cms
        a = (bl*i + p*m.sd - restoring - m.rms*v)/m.mms
        di = (amplitude*np.cos(omega*t)-re*i-bl*v)/m.le
        dp = -(count*m.sd*v+area*u)/compliance
        du = (p-resistance*u-.5*rho*k*u*abs(u))/(rho*length) if area else 0
        return v, a, di, dp, du

    time = np.arange(cycles*samples)/(hz*samples)
    sol = solve_ivp(rates, (0, cycles/hz), np.zeros(5), t_eval=time,
                    method='LSODA', rtol=2e-7, atol=1e-10, max_step=1/(24*hz))
    if not sol.success:
        raise ArithmeticError(sol.message)
    x, v, i, _, u = sol.y[:, -4*samples:]
    flow = count*m.sd*v+area*u
    harmonics = np.arange(1, 11)
    spectrum = np.fft.rfft(flow)[4*harmonics] / len(flow)
    pressure = abs(spectrum)*harmonics*omega*rho*np.sqrt(2)/(4*np.pi)
    drift = np.linalg.norm(flow[:samples]-flow[-samples:])/max(np.linalg.norm(flow[-samples:]), 1e-18)
    return dict(spl_db=float(20*np.log10(pressure[0]/2e-5)),
                thd_percent=float(100*np.linalg.norm(pressure[1:])/pressure[0]),
                peak_mm=float(abs(x).max()*1000), port_peak_m_s=float(abs(u).max()),
                coil_w_each=float(re*np.mean(i*i)), period_residual=float(drift),
                beyond_xmax=bool(abs(x).max() > m.xmax))


def onset_model(flare_ratio, frequency, onset_velocity):
    """Fit log peak speed vs log frequency and flare expansion using measured onsets.
    A fixed bore and family of profiles is assumed. No extrapolation.
    """
    def matrix(r, f):
        if not np.isfinite([r, f]).all() or min(r) < 1 or min(f) <= 0:
            raise ValueError("invalid flare ratio or frequency")
        x = np.asarray(r)-1
        return np.column_stack((np.ones(len(r)), x, x*x, np.log(np.asarray(f)/40)))

    a = matrix(flare_ratio, frequency)
    speed = np.asarray(onset_velocity)
    if (speed.shape != (len(a),) or not np.isfinite(speed).all() or min(speed) <= 0
            or len(a) < 5 or np.linalg.matrix_rank(a) < a.shape[1]):
        raise ValueError("need independent measured noise onsets")
    coeff = np.linalg.lstsq(a, np.log(speed), rcond=None)[0]

    def predict(r, f):
        r, f = np.broadcast_arrays(r, f)
        if (r.min() < min(flare_ratio) or r.max() > max(flare_ratio)
                or f.min() < min(frequency) or f.max() > max(frequency)):
            raise ValueError("outside measured axis ranges")
        return np.exp(matrix(r.ravel(), f.ravel()) @ coeff).reshape(r.shape)
    return predict


def balance(hz, acceleration, pressure, *, max_db=1., max_us=100., weight=5.):
    """Two single-channel complex transfer sweeps. Preserve acoustic sum.
    A negative relative delay means delay channel A. Apply a common latency.
    """
    f = np.asarray(hz)
    a, p = np.asarray(acceleration), np.asarray(pressure)
    if (a.shape != (2, len(f)) or p.shape != a.shape or np.any(f <= 0)
            or not np.isfinite(f).all() or not np.isfinite([a, p]).all()
            or np.linalg.norm(a) == 0 or np.linalg.norm(p.sum(axis=0)) == 0):
        raise ValueError("invalid calibration data")

    def trims(x):
        ratio = 10**(x[0]/20)
        return np.array([1/np.sqrt(ratio)*np.ones(len(f)),
                         np.sqrt(ratio)*np.exp(-2j*np.pi*f*x[1]*1e-6)])

    def residual(x):
        t = trims(x)
        vibration = (a*t).sum(axis=0)/np.linalg.norm(a)
        delta = (abs((p*t).sum(axis=0))-abs(p.sum(axis=0)))/np.linalg.norm(p.sum(axis=0))
        return np.r_[vibration.real, vibration.imag, weight*delta]

    fit = least_squares(residual, [0., 0.], bounds=([-max_db,-max_us], [max_db,max_us]))
    initial, final = residual([0., 0.]), residual(fit.x)
    return dict(relative_db=float(fit.x[0]), relative_us=float(fit.x[1]),
                vibration_before=float(np.linalg.norm(initial[:2*len(f)])),
                vibration_after=float(np.linalg.norm(final[:2*len(f)])),
                acoustic_rms_change=float(np.linalg.norm(final[2*len(f):])/weight))
