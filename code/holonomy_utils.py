import numpy as np

I2 = np.eye(2, dtype=complex)
sx = np.array([[0,1],[1,0]], dtype=complex)
sy = np.array([[0,-1j],[1j,0]], dtype=complex)
sz = np.array([[1,0],[0,-1]], dtype=complex)

def rz(theta):
    c = np.cos(theta/2.0); s = np.sin(theta/2.0)
    return np.array([[c - 1j*s, 0.0],
                     [0.0,       c + 1j*s]], dtype=complex)

def state_from_bloch(rx, ry, rz_):
    return 0.5*(I2 + rx*sx + ry*sy + rz_*sz)

def bloch_from_state(rho):
    rx = float(np.real(np.trace(rho @ sx)))
    ry = float(np.real(np.trace(rho @ sy)))
    rz_ = float(np.real(np.trace(rho @ sz)))
    return np.array([rx, ry, rz_])

def kraus_dephasing_eta(eta):
    p0 = 0.5*(1.0 + eta); p1 = 0.5*(1.0 - eta)
    return [np.sqrt(p0)*I2, np.sqrt(p1)*sz]

def apply_kraus(rho, Ks):
    acc = np.zeros_like(rho, dtype=complex)
    for K in Ks:
        acc += K @ rho @ K.conj().T
    return acc

def random_rz_channel_on_rho(rho, sigma, N=5000, rng=None):
    if rng is None:
        rng = np.random.default_rng(123)
    thetas = rng.normal(0.0, sigma, size=N)
    rho01 = rho[0,1]
    phases = np.exp(-1j*thetas)
    rho01_avg = rho01 * np.mean(phases)
    return np.array([[rho[0,0], rho01_avg],
                     [np.conj(rho01_avg), rho[1,1]]], dtype=complex)

def rotate_z(vec, theta):
    R = np.array([[np.cos(theta), -np.sin(theta), 0],
                  [np.sin(theta),  np.cos(theta), 0],
                  [0,              0,             1]], dtype=float)
    return R @ vec

def E_phi_plus(a, b):
    # Correlation tensor diag(1,-1,1) for |Phi+>
    return a[0]*b[0] - a[1]*b[1] + a[2]*b[2]

def chsh_S_axis_locked_sigma(sigma, alpha_det=1.0):
    return np.sqrt(2.0)*(1.0 + np.exp(-np.asarray(sigma)**2)) * alpha_det

def chsh_S_axis_locked_sigma_mc(sigma, N=5000, alpha_det=1.0, rng=None):
    if rng is None:
        rng = np.random.default_rng(2025)
    a0 = np.array([0,0,1], float); a1 = np.array([1,0,0], float)
    b0 = (1/np.sqrt(2))*np.array([1,0,1], float)
    b1 = (1/np.sqrt(2))*np.array([1,0,-1], float)
    thA = rng.normal(0.0, sigma, size=N)
    thB = rng.normal(0.0, sigma, size=N)
    E11=E12=E21=E22=0.0
    for tA, tB in zip(thA, thB):
        a0r = rotate_z(a0, tA); a1r = rotate_z(a1, tA)
        b0r = rotate_z(b0, tB); b1r = rotate_z(b1, tB)
        E11 += E_phi_plus(a0r,b0r)/N
        E12 += E_phi_plus(a0r,b1r)/N
        E21 += E_phi_plus(a1r,b0r)/N
        E22 += E_phi_plus(a1r,b1r)/N
    return alpha_det*(E11+E12+E21-E22)

def lindblad_step_dephasing_z(rho, gamma, dt):
    comm1 = sz @ rho - rho @ sz
    comm2 = sz @ comm1 - comm1 @ sz
    return rho - 0.5*gamma*comm2*dt

def U_axis_angle(axis, theta):
    ax = np.array(axis, dtype=float)
    n = np.linalg.norm(ax)
    if n < 1e-15:
        return I2.copy()
    nx, ny, nz = ax/n
    c = np.cos(theta/2.0); s = np.sin(theta/2.0)
    return c*I2 - 1j*s*(nx*sx + ny*sy + nz*sz)
