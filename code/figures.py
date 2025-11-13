import os, json, math
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from holonomy_utils import (state_from_bloch, bloch_from_state, kraus_dephasing_eta,
                             random_rz_channel_on_rho, chsh_S_axis_locked_sigma,
                             chsh_S_axis_locked_sigma_mc, U_axis_angle,
                             lindblad_step_dephasing_z)
from kernel_models import (sqrtK_earth_surface)

def ensure_dirs(figdir, tabdir):
    os.makedirs(figdir, exist_ok=True)
    os.makedirs(tabdir, exist_ok=True)

def fig1_channel(figdir, tabdir):
    sigmas = np.linspace(0.0, 2.0, 21)
    rho_x = state_from_bloch(1.0, 0.0, 0.0)
    rng = np.random.default_rng(44)
    rows = []
    mc_vals = []
    for s in sigmas:
        rho_mc = random_rz_channel_on_rho(rho_x, s, N=5000, rng=rng)
        rx_mc = bloch_from_state(rho_mc)[0]
        eta = np.exp(-s**2/2.0)
        Ks = kraus_dephasing_eta(eta)
        rho_ana = Ks[0] @ rho_x @ Ks[0].conj().T + Ks[1] @ rho_x @ Ks[1].conj().T
        rx_ana = bloch_from_state(rho_ana)[0]
        rows.append((s, eta, rx_ana, rx_mc, abs(rx_ana-rx_mc)))
        mc_vals.append(rx_mc)
    pd.DataFrame(rows, columns=["sigma","eta_analytic","rx_after_analytic",
                                "rx_after_monte_carlo","abs_diff"]).to_csv(
        os.path.join(tabdir,"fig1_channel_verification.csv"), index=False
    )
    plt.figure()
    plt.plot(sigmas, np.exp(-sigmas**2/2.0), label="analytic eta = e^{-sigma^2/2}")
    plt.plot(sigmas, mc_vals, marker="o", linestyle="--", label="Monte Carlo")
    plt.xlabel("sigma (radians)"); plt.ylabel("attenuation of r_x")
    plt.title("Random Rz(theta) channel: analytic vs Monte Carlo"); plt.legend()
    plt.savefig(os.path.join(figdir,"fig1_channel.png"), dpi=150, bbox_inches="tight"); plt.close()

def fig2_sigma_gamma_ramsey(figdir, tabdir):
    T = 20.0; Nt = 2001
    t = np.linspace(0.0, T, Nt)
    sqrtK = sqrtK_earth_surface()
    lam = 1.0e19
    ds2_dt = lam*sqrtK + 0.02
    sigma2 = ds2_dt * t
    gamma = 0.25*ds2_dt
    V = np.exp(-sigma2/2.0)
    pd.DataFrame({"t":t, "sigma2":sigma2, "gamma":np.full_like(t, gamma), "V":V}).to_csv(
        os.path.join(tabdir,"fig2_sigma_gamma_ramsey.csv"), index=False
    )
    plt.figure(); plt.plot(t, sigma2, label="sigma^2(t)")
    plt.plot(t, np.full_like(t, gamma), label="gamma(t)=1/4 d sigma^2/dt")
    plt.xlabel("t (s)"); plt.ylabel("value")
    plt.title("Kernel-derived sigma^2(t) and Lindblad rate gamma(t)"); plt.legend()
    plt.savefig(os.path.join(figdir,"fig2a_sigma_gamma.png"), dpi=150, bbox_inches="tight"); plt.close()
    plt.figure(); plt.plot(t, V)
    plt.xlabel("t (s)"); plt.ylabel("Ramsey visibility V(t)")
    plt.title("Ramsey visibility from sigma^2(t): V=exp[-sigma^2/2]")
    plt.savefig(os.path.join(figdir,"fig2b_ramsey_visibility.png"), dpi=150, bbox_inches="tight"); plt.close()

def fig3_chsh(figdir, tabdir):
    sigmas = np.linspace(0.0, 2.0, 201)
    S_th = chsh_S_axis_locked_sigma(sigmas, alpha_det=1.0)
    pd.DataFrame({"sigma":sigmas, "S_theory_alpha1":S_th}).to_csv(
        os.path.join(tabdir,"fig3_chsh_theory.csv"), index=False
    )
    sig_check = [0.0, 0.5, 1.0, 1.5, 2.0]
    S_mc = [chsh_S_axis_locked_sigma_mc(s, N=4000) for s in sig_check]
    pd.DataFrame({"sigma":sig_check, "S_mc":S_mc,
                  "S_theory":[float(chsh_S_axis_locked_sigma(s)) for s in sig_check]}).to_csv(
        os.path.join(tabdir,"fig3_chsh_mc_check.csv"), index=False
    )
    plt.figure()
    plt.plot(sigmas, S_th, label="theory: sqrt(2)*(1+e^{-sigma^2})")
    plt.scatter(sig_check, S_mc, label="Monte Carlo (check)")
    plt.xlabel("sigma (radians)"); plt.ylabel("CHSH S"); plt.title("CHSH vs holonomy jitter sigma")
    plt.legend(); plt.savefig(os.path.join(figdir,"fig3_chsh_vs_sigma.png"), dpi=150, bbox_inches="tight"); plt.close()

def fig4_curvature_bounds(figdir, tabdir):
    sqrtK = sqrtK_earth_surface()
    Vmin = 0.98; T = 20.0
    sigma2_max = -2.0*np.log(Vmin)
    lam_max = sigma2_max/(sqrtK*T)
    Ts = np.array([1,2,5,10,20,50,100], float)
    lam_demo = 1.0e19
    sigma2_curv = lam_demo*sqrtK*Ts
    V = np.exp(-sigma2_curv/2.0)
    pd.DataFrame({
        "T_s":Ts,
        "sqrtK_surface_m^-2":np.full_like(Ts, sqrtK),
        "lambda_bound_surface_m2_per_s":np.full_like(Ts, lam_max),
        "sigma2_curv_surface":sigma2_curv,
        "V_surface":V
    }).to_csv(os.path.join(tabdir,"fig4_curvature_bounds.csv"), index=False)
    plt.figure()
    plt.plot(Ts, V, marker="o", label="Earth surface (lambda=1e19 m^2/s)")
    plt.xlabel("Interrogation time T (s)"); plt.ylabel("Curvature-only visibility V")
    plt.title("Curvature-only Ramsey visibility and lambda-bound (V>=0.98 at 20 s)")
    plt.legend(); plt.savefig(os.path.join(figdir,"fig4_curvature_visibility.png"), dpi=150, bbox_inches="tight"); plt.close()

def fig5_out_demo(figdir, tabdir):
    sqrtK = sqrtK_earth_surface()
    lambda_true = 5.0e18
    def psd_fun(t): return 0.02*(1.0 - np.exp(-np.asarray(t)/5.0))
    Ts_fit = np.array([2,5,10,15,20], float)
    sigma2_true = lambda_true*sqrtK*Ts_fit + psd_fun(Ts_fit)
    V_true = np.exp(-sigma2_true/2.0)
    rng = np.random.default_rng(777)
    V_obs = np.clip(V_true + rng.normal(0.0, 0.002, size=len(Ts_fit)), 0.0, 1.0)
    grid = np.linspace(0.0, 1.0e19, 2001)
    l2 = []
    for lam in grid:
        V_model = np.exp(-(lam*sqrtK*Ts_fit + psd_fun(Ts_fit))/2.0)
        l2.append(np.sum((V_model - V_obs)**2))
    lam_fit = float(grid[int(np.argmin(l2))])
    T_star = 12.0
    sigma2_fit_T = lam_fit*sqrtK*T_star + psd_fun(T_star)
    S_pred = np.sqrt(2.0)*(1.0 + np.exp(-sigma2_fit_T))
    S_true = np.sqrt(2.0)*(1.0 + np.exp(-(lambda_true*sqrtK*T_star + psd_fun(T_star))))
    pd.DataFrame({"T_s":Ts_fit, "V_obs":V_obs, "V_true":V_true,
                  "sigma2_true":sigma2_true, "sigma2_psd":psd_fun(Ts_fit)}).to_csv(
        os.path.join(tabdir,"fig5_out_fit_data.csv"), index=False
    )
    with open(os.path.join(tabdir,"fig5_out_summary.json"), "w") as f:
        json.dump({"lambda_true":lambda_true, "lambda_fit":lam_fit,
                   "sqrtK_surface":sqrtK, "T_star":T_star,
                   "S_pred_alpha1":float(S_pred), "S_true_alpha1":float(S_true)}, f, indent=2)
    V_model_fit = np.exp(-(lam_fit*sqrtK*Ts_fit + psd_fun(Ts_fit))/2.0)
    plt.figure()
    plt.plot(Ts_fit, V_obs, marker="o", linestyle="", label="Observed V(T)")
    plt.plot(Ts_fit, V_model_fit, label="Model with fitted lambda")
    plt.xlabel("T (s)"); plt.ylabel("Visibility V")
    plt.title("OUT: Fit lambda on Ramsey, predict CHSH (see JSON)")
    plt.legend(); plt.savefig(os.path.join(figdir,"fig5_out_fit.png"), dpi=150, bbox_inches="tight"); plt.close()

def generate_all(figdir, tabdir):
    ensure_dirs(figdir, tabdir)
    fig1_channel(figdir, tabdir)
    fig2_sigma_gamma_ramsey(figdir, tabdir)
    fig3_chsh(figdir, tabdir)
    fig4_curvature_bounds(figdir, tabdir)
    fig5_out_demo(figdir, tabdir)
