import numpy as np

# Physical constants (SI)
G = 6.67430e-11
M_earth = 5.9722e24
c = 299792458.0
R_earth = 6_371_000.0

def sqrtK_earth_surface():
    # sqrt(K) ~ sqrt(48) * GM / (c^2 r^3)
    return (48.0)**0.5 * G*M_earth / (c**2 * R_earth**3)

def sqrtK_at_radius(r_m):
    return (48.0)**0.5 * G*M_earth / (c**2 * r_m**3)

def sigma2_from_kernel(t, lam, sqrtK, psd_fun=None):
    """Return sigma^2(t) = integral ( lam * sqrtK + PSD(t) ) dt
    for constant sqrtK and optional PSD model.
    """
    t = np.asarray(t, float)
    if psd_fun is None:
        ds2_dt = lam*sqrtK*np.ones_like(t)
        return ds2_dt * t
    else:
        # simple rectangular rule
        dt = t[1]-t[0] if len(t)>1 else 0.0
        ds2_dt = lam*sqrtK + psd_fun(t)
        return np.cumsum(ds2_dt)*dt

def psd_saturating_A_T(t, A=0.02, Tr=5.0):
    t = np.asarray(t, float)
    return A*(1.0 - np.exp(-t/Tr))
