#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Regenerate fluid/tank figures, animations and HTML FROM SAVED SOLUTIONS.

No GetFEM, SCRIMP, MPI or PETSc run is needed. The numerical source files
(fields.npz, native_states.npz, wall_energy_native.csv, report.json) are
read-only. Existing outputs from the old unified pilot are also supported.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import html
import json
from dataclasses import asdict
from pathlib import Path
from typing import Any
import numpy as np
from swe_moving_tank_scrimp import *  # Physical definitions, no native solver import at module load

def plot_report_figures(data: dict[str, np.ndarray], cfg: Physics,
                        folder: Path, equilibrium: bool,
                        budget: ReportBudget, plt: Any) -> None:
    """Draw the three historical PNGs using already computed measurements."""
    t, E, work, loss = budget.time, budget.energy, budget.work, budget.loss
    ledger, dmass = budget.ledger, budget.dmass
    scaleE, scaleM = budget.scale_energy, budget.scale_mass
    # Figure 1: a human sees the liquid profile AND the effects of spin.
    fig, axs = plt.subplots(2, 1, figsize=(10, 7.2), sharex=True,
                            constrained_layout=True)
    axs[0].plot(data["xi"], data["h"][0], label="Initial water depth")
    axs[0].plot(data["xi"], data["h"][-1], label="Final water depth")
    if equilibrium:
        axs[0].plot(data["xi"], physical_section(data["xi"], cfg, True),
                    linestyle="--", label="Exact centrifugal parabola")
    axs[0].set_ylabel("Depth h [m]")
    axs[0].set_title("Free surface in the rotating tank (tank coordinates)")
    axs[0].legend()
    axs[1].plot(data["xi"], data["relative_u"][0], label="Initial u")
    axs[1].plot(data["xi"], data["relative_u"][-1], label="Final u")
    axs[1].set(xlabel="Centred tank coordinate xi [m]",
               ylabel="Relative speed u [m/s]")
    axs[1].legend()
    for ax in axs:
        ax.grid(alpha=0.3)
    fig.savefig(folder / "01_fluid_profiles.png", dpi=160)
    plt.close(fig)

    # Figure 2: centre translation and rotation are separate mechanical DOFs.
    fig, axs = plt.subplots(2, 2, figsize=(11, 6.5), sharex=True,
                            constrained_layout=True)
    for ax, name, ylabel in zip(axs.ravel(), ("D", "V", "theta", "omega"),
                                 ("D [m]", "V [m/s]", "theta [rad]", "omega [rad/s]")):
        ax.plot(t, data[name])
        ax.set(ylabel=ylabel, xlabel="Time [s]")
        ax.grid(alpha=0.3)
    fig.suptitle("Rigid tank: translation and rotation")
    fig.savefig(folder / "02_tank_motion.png", dpi=160)
    plt.close(fig)

    # Figure 3: finite-step CN/BDF does NOT guarantee exact H conservation;
    # the measured residual and its normalization are shown explicitly.
    fig, axs = plt.subplots(2, 1, figsize=(11, 7), sharex=True,
                            constrained_layout=True)
    axs[0].plot(t, E - E[0], label="Energy change H(t)-H(0)")
    axs[0].plot(t, work - loss, linestyle="--", linewidth=1.8,
                label="Mechanical work - viscous loss")
    axs[0].set(ylabel="Energy [J]", title="Physical energy budget")
    axs[0].legend()
    axs[1].plot(t, ledger / scaleE, label="Energy ledger defect / |H(0)|")
    axs[1].plot(t, dmass / scaleM, label="Mass drift / initial mass")
    axs[1].set(xlabel="Time [s]", ylabel="Relative diagnostic")
    axs[1].legend()
    for ax in axs:
        ax.grid(alpha=0.3)
    fig.savefig(folder / "03_energy_and_mass.png", dpi=160)
    plt.close(fig)


def plot_hydrostatic_wall_magnitudes(ax, t, left_N, right_N):
    """Plot two large, potentially coincident wall forces visibly.

    Left/right positive pressure-force MAGNITUDES are NOT the net
    signed tank force. When the liquid is symmetric they overlap,
    so the right-hand series is drawn last with visible hollow markers.
    """
    t=np.asarray(t,dtype=float)
    left=np.asarray(left_N,dtype=float)
    right=np.asarray(right_N,dtype=float)
    if (t.ndim!=1 or left.shape!=t.shape or right.shape!=t.shape
            or not np.isfinite(t).all() or not np.isfinite(left).all()
            or not np.isfinite(right).all()):
        raise ValueError("Invalid native hydrostatic wall-pressure histories")
    marks=max(1,len(t)//12)
    l,=ax.plot(t,left/1000.,color="C0",lw=2,zorder=2,
               label="Left wall: hydrostatic pressure magnitude")
    r,=ax.plot(t,right/1000.,color="C1",ls="--",lw=1.6,zorder=5,
               marker="o",markevery=marks,markersize=4.5,
               markerfacecolor="white",markeredgecolor="C1",
               label="Right wall: hydrostatic pressure magnitude")
    ax.set(title="Individual hydrostatic wall forces (opposite directions)",
           ylabel="Amplitude [kN]")
    ax.legend(fontsize=8,loc="best")
    ax.grid(alpha=0.25)
    return l,r


def viscous_power_identity_series(rows: list[dict]) -> dict:
    """Compare native GetFEM viscous-power identities without altering data.

    Use *signed absolute* errors in W, relative only to the common MAXIMUM
    power over the entire run (never divide by P(t) near the initial zero).
    The result is a visualization diagnostic, NOT a new acceptance gate.
    """
    if not rows:
        raise ValueError("Empty viscous-power history")
    def values(name):
        try:
            result=np.asarray([float(row[name]) for row in rows],dtype=float)
        except (KeyError,ValueError,TypeError) as exc:
            raise ValueError(f"Missing/non-numeric viscous identity {name}") from exc
        if not np.all(np.isfinite(result)):
            raise ValueError(f"Nonfinite viscous-power identity {name}")
        return result

    t=values("t")
    if t.size>1 and not np.all(np.diff(t)>0):
        raise ValueError("Non-increasing native viscous-power timestamps")
    reference=values("P_diss_gradient_W")
    names=(
        ("P_diss_port_W", "Resistive port: ∫eᵣfᵣ"),
        ("P_diss_constitutive_W", "Constitutive law: ∫4ρναfᵣ²"),
        ("P_diss_weak_gradient_W", "Weak form: ∫eᵣ∂ξeᵤ"),
    )
    has_port="P_diss_port_W" in rows[0]
    if not has_port and any(
            key in row for row in rows for key,_ in names):
        raise ValueError("Incomplete recorded resistive-port identity")
    compared={key:values(key) for key,_ in names} if has_port else {}
    differences={key:curve-reference for key,curve in compared.items()}
    # max(single_numpy_scalar) tries to iterate the scalar when the
    # direct-only realization has no explicit resistive-port comparisons.
    # Always pass a nonempty collection, including that case.
    scales=[float(np.max(np.abs(reference)))]
    scales.extend(float(np.max(np.abs(curve))) for curve in compared.values())
    norm=max(scales)
    max_abs={key:float(np.max(np.abs(delta)))
             for key,delta in differences.items()}
    return {
        "time":t, "reference":reference,
        "compared":compared, "differences_W":differences,
        "max_abs_errors_W":max_abs, "reference_power_scale_W":norm,
        "relative_max_errors":{
            key:(error/norm if norm else 0.)
            for key,error in max_abs.items()},
    }


def visualize_wall_and_power(rows: list[dict], folder: Path, label: str) -> list[str]:
    """Four annotated native-history PNGs for team review."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    t = np.asarray([r["t"] for r in rows])
    def col(k):
        # CSV roundtrips encode unavailable t=0 BDF derivatives as empty text.
        # Preserve these as NaN rather than silently converting them to zero.
        values = [r.get(k, np.nan) for r in rows]
        return np.asarray([float(v) if v not in (None, "") else np.nan
                           for v in values], dtype=float)
    names = []

    # Four FE evaluations nearly coincide: drawing all as opaque lines
    # hides three of them. Separate the physical power from the *signed*
    # numerical identity defects, with their TRUE values and units.
    identity=viscous_power_identity_series(rows)
    port_labels=(
        ("P_diss_port_W", r"Resistive port $\int e_r f_r$", "C1", "o"),
        ("P_diss_constitutive_W", r"Constitutive $\int 4\rho\nu\alpha f_r^2$", "C2", "s"),
        ("P_diss_weak_gradient_W", r"Weak form $\int e_r\,\partial_\xi e_u$", "C3", "^"),
    )
    if identity["compared"]:
        fig,axs=plt.subplots(2,1,figsize=(12,8),sharex=True,
                             constrained_layout=True,
                             gridspec_kw={"height_ratios":[1.35,1]})
    else:
        fig,main_ax=plt.subplots(figsize=(11,5),constrained_layout=True)
        axs=[main_ax]
    axs[0].plot(t,1e3*identity["reference"],color="C0",lw=2.2,
                label=r"Gradient $\int 4\rho\nu\alpha(\partial_\xi e_u)^2$")
    for idx,(key,display,color,marker) in enumerate(port_labels):
        if key not in identity["compared"]:
            continue
        # Sparse markers WITHOUT vertical offsets: the actual equality is
        # visible as markers on the single reference trajectory.
        vals=identity["compared"][key]
        mark_idx=np.arange(idx,len(t),max(1,len(t)//16))
        axs[0].plot(t,1e3*vals,color=color,ls="None",
                    marker=marker,markevery=mark_idx,
                    markersize=4.2,markerfacecolor="white",zorder=4+idx,
                    label=display+" (markers)")
    axs[0].set(title=f"{label}: native GetFEM dissipation (four evaluations)",
               ylabel="Dissipated power [mW]")
    axs[0].grid(alpha=0.25)
    axs[0].legend(loc="best",fontsize=8,ncol=1)
    if identity["compared"]:
        ax=axs[1]
        for idx,(key,display,color,marker) in enumerate(port_labels):
            delta=identity["differences_W"][key]
            # No artificial vertical shifts. Sparse marker indices differ
            # so exact coincidences can still be noticed.
            mark_idx=np.arange(idx,len(t),max(1,len(t)//16))
            ax.plot(t,delta,color=color,lw=1.1,ls=("--","-.",":")[idx],
                    marker=marker,markevery=mark_idx,markersize=4,
                    markerfacecolor="white",label=display+" − gradient reference")
        ax.axhline(0,color="black",ls=":",lw=1,alpha=0.5)
        ax.ticklabel_format(axis="y",style="sci",scilimits=(-2,2))
        summary="Maximum |ΔP| [W]: "+ "  |  ".join(
            f"{name.split('_')[2]}={identity['max_abs_errors_W'][name]:.2e}"
            for name,_,_,_ in port_labels)
        ax.text(.01,.03,summary,transform=ax.transAxes,
                ha="left",va="bottom",fontsize=8,
                bbox={"facecolor":"white","edgecolor":"none","alpha":0.86})
        ax.set(title="Signed differences from the gradient evaluation (no visual offsets)",
               ylabel="Δ power [W]")
        ax.legend(loc="best",fontsize=8)
        ax.grid(alpha=.25)
    axs[-1].set_xlabel("Time [s]")
    name = "04_resistive_port_power.png"
    fig.savefig(folder/name, dpi=170); plt.close(fig); names.append(name)

    fig, axs = plt.subplots(2, 1, figsize=(11, 7.5), sharex=True, constrained_layout=True)
    h = col("H_native_J")
    rhs = h[0] + col("cumulative_external_work_J") - col("cumulative_dissipation_J")
    axs[0].plot(t, h-h[0], label=r"$H_h(t)-H_h(0)$")
    axs[0].plot(t, rhs-h[0], linestyle="--", label="Accepted-state work - loss")
    axs[0].set(ylabel="Energy change [J]", title="Total energy vs. ACCEPTED-STATE trapezoids")
    axs[0].legend()
    axs[1].plot(t, 1e3*col("energy_accepted_trap_defect_J"), label="Energy ledger defect")
    axs[1].set(xlabel="Time [s]", ylabel="Ledger defect [mJ]")
    axs[1].legend()
    for ax in axs: ax.grid(alpha=0.25)
    fig.text(0.5, 0.005, "NOT a PETSc internal-stage power identity", ha="center", fontsize=9)
    name="05_accepted_state_energy_ledger.png"
    fig.savefig(folder/name,dpi=160);plt.close(fig);names.append(name)

    # Do NOT hide two ~11 kN opposing pressure forces by plotting
    # only their ~1e-10 N numerical resultant on a +/-0.7 N axis.
    # Magnitudes and signed resultant are different physical objects.
    pL=col("p_hydro_L_N")
    pR=col("p_hydro_R_N")
    hydro_net=col("F_hydro_on_tank_N")
    if not np.allclose(hydro_net,pR-pL,rtol=0.,atol=1e-9):
        raise ValueError("Hydrostatic resultant inconsistent with two wall pressures")
    fig,axs=plt.subplots(3,1,figsize=(12,11),sharex=True,
                         constrained_layout=True)
    plot_hydrostatic_wall_magnitudes(axs[0],t,pL,pR)
    viscL=col("n_tau_grad_L_N")
    viscR=col("n_tau_grad_R_N")
    multipliers=col("Y_weak_sum_N")
    marks=max(1,len(t)//12)
    axs[1].plot(t,viscL,color="C2",lw=1.9,
                label="Left normal viscous contribution")
    axs[1].plot(t,viscR,color="C3",lw=1.9,
                label="Right normal viscous contribution")
    axs[1].plot(t,multipliers,color="C1",ls="--",lw=1.5,
                marker="s",markevery=marks,markersize=3.5,
                markerfacecolor="white",zorder=4,
                label="Sum of weak boundary multipliers")
    axs[1].plot(t,hydro_net,color="C0",ls=":",lw=1.8,zorder=5,
                marker="o",markevery=marks,markersize=4,
                markerfacecolor="white",
                label="Hydrostatic resultant p_R - p_L")
    axs[1].set(ylabel="Signed contributions [N]",
               title="Resultant and viscous terms: DO NOT sum as a total force")
    axs[1].legend(fontsize=8,loc="best")
    cancellation=f"max |p_R - p_L| = {np.max(np.abs(hydro_net)):.3g} N"
    axs[1].text(.02,.04,cancellation,transform=axs[1].transAxes,
                fontsize=9,ha="left",va="bottom",
                bbox={"facecolor":"white","alpha":.85,"edgecolor":"none"})
    axs[2].plot(t,col("P_Y_relative_W"),
                label="Boundary multiplier × relative wall speed")
    axs[2].plot(t,col("P_visc_grad_relative_W"),
                label="Viscous gradient × relative wall speed")
    if "P_er_relative_W" in rows[0]:
        axs[2].plot(t,col("P_er_relative_W"),ls="--",
                    label="Resistive port e_r × relative wall speed")
    axs[2].set(xlabel="Time [s]",ylabel="Relative power [W]",
               title="Wall power contributions (without assuming a total force)")
    axs[2].legend(fontsize=8,loc="best")
    for ax in axs:ax.grid(alpha=0.25)
    name="06_wall_terms_not_total_force.png"
    fig.savefig(folder/name,dpi=160);plt.close(fig);names.append(name)

    fig,axs=plt.subplots(2,1,figsize=(11,7.5),sharex=True,constrained_layout=True)
    axs[0].plot(t,col("mass_kg")-col("mass_kg")[0],label="Mass - initial mass")
    axs[0].set(ylabel="Mass difference [kg]",title="Conservation and BDF reconstruction diagnostics")
    axs[0].legend()
    axs[1].plot(t,col("q_const_reconstructed_residual_N"),marker=".",
                label="Reconstructed constant-test residual")
    axs[1].set(ylabel="Candidate residual [N]",xlabel="Time [s]")
    axs[1].legend()
    for ax in axs:ax.grid(alpha=0.25)
    fig.text(0.5,0.005,"BDF rates reconstructed from saved states; NOT PETSc stage residuals",
             ha="center",fontsize=9)
    name="07_mass_and_candidate_momentum.png"
    fig.savefig(folder/name,dpi=160);plt.close(fig);names.append(name)

    # Scientific question: is the energy-ledger defect due to the weak
    # spatial power identity, or to the time discretization/energy chain rule?
    # The two quantities plotted here must never be conflated.
    if 'P_Hdot_BDF_candidate_W' in rows[-1]:
        fig, axs=plt.subplots(2,1,figsize=(11,7.5),sharex=True,
                             constrained_layout=True)
        axs[0].plot(t,col('P_Hdot_BDF_candidate_W'),
                    label='FE Hamiltonian pairing with candidate BDF rates')
        axs[0].plot(t,col('P_port_balance_target_W'),ls='--',
                    label=r'External power - $\mathcal{D}$ + wall port power')
        axs[0].set(title=f'{label}: power reconstructed from NATIVE FE coefficients',
                   ylabel='Instantaneous power [W]')
        axs[0].legend(fontsize=9)
        axs[1].plot(t,col('P_port_balance_BDF_candidate_residual_W'),marker='.',
                    label='Candidate semi-discrete power residual')
        axs[1].plot(t,col('P_chain_rule_BDF_candidate_defect_W'),marker='x',
                    label='Discrete energy chain-rule defect')
        axs[1].set(xlabel='Saved time [s]',ylabel='Power discrepancy [W]')
        axs[1].legend(fontsize=9)
        for ax in axs:ax.grid(alpha=0.25)
        fig.text(0.5,0.004,
          'First point = endpoint chord (NOT PETSc restart stage); later = variable-step BDF2 from saved states',
          ha='center',fontsize=8)
        name='10_BDF_candidate_power_and_chain_rule.png'
        fig.savefig(folder/name,dpi=160);plt.close(fig);names.append(name)
    return names


def available_weak_momentum_rows(rows: list[dict]) -> list[dict]:
    """Skip startup states with no saved-node BDF weak-moment diagnostic.

    In-memory solver rows omit unavailable keys; on CSV roundtrip, the
    same keys are present with an empty value decoded as None.
    """
    return [row for row in rows
            if row.get('q_linear_BDF_weak_residual_Nm') is not None]


def visualize_weak_momentum_tests(rows: list[dict], folder: Path, label: str) -> str | None:
    """Plot the two signed native weak-moment checks, not local wall loads.

    One CG test phi=1 probes net longitudinal balance (N).
    The other phi=xi probes its centred spatial moment (N*m).
    The viscous term occurs only in the second test, because phi'=1.
    Present bulk vs wall contributions AND their residual: this prevents
    a small residual from hiding cancellation of large physical terms.
    """
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    tested=available_weak_momentum_rows(rows)
    if not tested:
        return None
    t=np.asarray([r['t'] for r in tested])
    fig,axs=plt.subplots(2,2,figsize=(13,8),sharex=True,
                         constrained_layout=True)
    for j,(test,unit) in enumerate((('const','N'),('linear','N m'))):
        if test=='const':
            bulk='q_const_BDF_weak_bulk_N';wall='q_const_BDF_weak_wall_N'
            residual='q_const_reconstructed_residual_N';title='Weak test phi=1'
        else:
            bulk='q_linear_BDF_weak_bulk_Nm';wall='q_linear_BDF_weak_wall_Nm'
            residual='q_linear_BDF_weak_residual_Nm';title='Weak test phi=xi'
        b=np.asarray([r[bulk] for r in tested]);w=np.asarray([r[wall] for r in tested])
        r=np.asarray([r[residual] for r in tested]);
        axs[j,0].plot(t,b,label='Volume terms (inertia + effort + weak resistance)')
        axs[j,0].plot(t,w,ls='--',label='Weak Lagrange multiplier moments')
        axs[j,0].set(title=title+': volume vs boundary',ylabel=f'Balance [{unit}]')
        axs[j,0].legend(fontsize=8);axs[j,0].grid(alpha=.3)
        axs[j,1].plot(t,r,label='volume - weak boundary')
        axs[j,1].axhline(0,color='gray',ls=':',lw=.8)
        axs[j,1].set(title=title+': signed residual',ylabel=f'Residual [{unit}]')
        axs[j,1].grid(alpha=.3)
        if len(t)>1:
            axs[j,1].axvline(t[0],color='tab:orange',lw=1,ls=':',
                             label='first endpoint chord (not PETSc startup)')
            axs[j,1].legend(fontsize=8)
        for ax in axs[j]:ax.set_xlabel('Accepted-state time [s]')
    fig.suptitle(label+': two CG weak longitudinal tests; reconstructed saved-state BDF, NOT PETSc TS stages',fontsize=12)
    name='11_weak_momentum_constant_and_linear.png'
    fig.savefig(folder/name,dpi=160);plt.close(fig)
    return name


def visualize_space_time(data: dict[str, np.ndarray], folder: Path, label: str) -> list[str]:
    """Space-time images: each pixel is an interpolation of a TRUE saved FE state."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t=np.asarray(data["time"]); x=np.asarray(data["xi"])
    if t.size<2 or x.size<2:return []
    fig,axs=plt.subplots(2,1,figsize=(11,7.5),sharex=True,constrained_layout=True)
    for ax,key,title,unit in [(axs[0],"h","Free-surface depth","m"),
                               (axs[1],"relative_u","Relative fluid velocity","m/s")]:
        z=np.asarray(data[key]);assert z.shape==(t.size,x.size)
        art=ax.pcolormesh(x,t,z,shading="auto")
        fig.colorbar(art,ax=ax,label=unit)
        ax.set(title=title,ylabel="Time [s]")
    axs[1].set_xlabel("Tank-fixed coordinate ξ [m]")
    path="08_fluid_space_time_native_samples.png"
    fig.suptitle(label+": actual accepted FE states")
    fig.savefig(folder/path,dpi=160);plt.close(fig)
    return [path]


def write_gifs_from_native_data(data: dict[str,np.ndarray], folder: Path,
                                *, max_frames: int=48, fps: int=8) -> list[str]:
    """Two explanatory GIFs generated from accepted PETSc states.

    GIF 1 is the liquid h(ξ,t),u(ξ,t) in tank coordinates.
    GIF 2 shows the *unamplified* geometric tank orientation/translation and
    an indicator moving along the D(t), θ(t) time histories.
    A sub-sample of accepted states is chosen if there are many time steps;
    interpolation in time is NEVER introduced, nor synthetic trajectories.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.animation as animation
    from matplotlib.patches import Polygon

    t=np.asarray(data["time"]);xi=np.asarray(data["xi"])
    h=np.asarray(data["h"]);u=np.asarray(data["relative_u"])
    D=np.asarray(data["D"]);th=np.asarray(data["theta"])
    if len(t)<2 or max_frames<2 or fps<=0:return []
    frames=np.unique(np.linspace(0,len(t)-1,num=min(len(t),max_frames),dtype=int))
    def padded(v):
        lo=float(np.min(v));hi=float(np.max(v));delta=max(1e-9,0.08*(hi-lo))
        return lo-delta,hi+delta
    images=[]
    fig,axs=plt.subplots(2,1,figsize=(10,6.5),sharex=True,constrained_layout=True)
    line_h,=axs[0].plot(xi,h[0]);line_u,=axs[1].plot(xi,u[0])
    axs[0].set_ylim(*padded(h));axs[1].set_ylim(*padded(u))
    axs[0].set_ylabel("Depth h [m]");axs[1].set_ylabel("Relative speed u [m/s]")
    axs[1].set_xlabel("Tank-fixed ξ [m]")
    for ax in axs:ax.grid(alpha=0.25)
    title=fig.suptitle("")
    def update_fluid(k):
        line_h.set_ydata(h[k]);line_u.set_ydata(u[k]);
        title.set_text(f"Native FEM sloshing  •  t = {t[k]:.5g} s  •  saved step {k}")
        return [line_h,line_u,title]
    movie=animation.FuncAnimation(fig,update_fluid,frames=frames,interval=1000/fps,
                                  blit=False,repeat=True)
    fn="01_fluid_surface_and_velocity.gif"
    movie.save(folder/fn,writer=animation.PillowWriter(fps=fps))
    plt.close(fig);images.append(fn)

    fig,axs=plt.subplots(2,1,figsize=(10,7),constrained_layout=True)
    ax=axs[0];hx=0.5*float(xi[-1]-xi[0]);wy=hx*0.20
    extrema=max(hx*1.35,float(np.max(np.abs(D)))+hx*1.1)
    ax.set(xlim=(-extrema,extrema),ylim=(-extrema*0.45,extrema*0.45),
           aspect="equal",xlabel="Laboratory X [m]",ylabel="Laboratory Y [m]")
    ax.grid(alpha=0.2)
    shape=Polygon(np.zeros((4,2)),fill=False,linewidth=2)
    ax.add_patch(shape)
    trace_ax=axs[1];trace_ax.plot(t,1000*D,label="Tank centre D [mm]")
    angle_ax=trace_ax.twinx();angle_ax.plot(t,np.degrees(th),linestyle="--",
                                          label="Tank yaw θ [deg]")
    trace_ax.set(xlabel="Time [s]",ylabel="D [mm]")
    angle_ax.set_ylabel("θ [deg]")
    trace_ax.grid(alpha=0.25)
    d_dot,=trace_ax.plot([t[0]],[1000*D[0]],marker="o",linestyle="None")
    th_dot,=angle_ax.plot([t[0]],[np.degrees(th[0])],marker="o",linestyle="None")
    title=fig.suptitle("")
    def update_body(k):
        verts=np.array([[-hx,-wy],[hx,-wy],[hx,wy],[-hx,wy]])
        R=np.array([[np.cos(th[k]),-np.sin(th[k])],
                    [np.sin(th[k]),np.cos(th[k])]])
        shape.set_xy(verts@R.T+np.array([D[k],0]))
        d_dot.set_data([t[k]],[1000*D[k]])
        th_dot.set_data([t[k]],[np.degrees(th[k])])
        title.set_text(f"Rigid tank — actual scale, no amplified motion  •  t = {t[k]:.5g} s")
        return [shape,d_dot,th_dot,title]
    movie=animation.FuncAnimation(fig,update_body,frames=frames,interval=1000/fps,
                                  blit=False,repeat=True)
    fn="02_rigid_tank_translation_and_yaw.gif"
    movie.save(folder/fn,writer=animation.PillowWriter(fps=fps))
    plt.close(fig);images.append(fn)
    return images


def write_wall_history_gif(rows: list[dict], folder: Path, *, max_frames: int=48,
                           fps: int=8) -> str:
    """Animate REAL native wall contributions with a moving accepted-time cursor.

    This is especially helpful during talks: pressure-resultant, weak multiplier
    and viscous normal stresses are displayed INDEPENDENTLY. A moving marker
    follows the actual saved data; it does not interpolate physical states.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.animation as animation

    t = np.asarray([float(r['t']) for r in rows])
    def c(k): return np.asarray([float(r[k]) for r in rows])
    # Use different axes for the ~11 kN left/right pressure amplitudes
    # and their ~0 N signed resultant; do not animate a "missing"
    # hydrostatic line buried at zero under a +/-1 N viscous scale.
    fig,axs=plt.subplots(2,1,figsize=(11,8),sharex=True,
                         constrained_layout=True)
    pL,pR=c("p_hydro_L_N"),c("p_hydro_R_N")
    l,r=plot_hydrostatic_wall_magnitudes(axs[0],t,pL,pR)
    artists=[]
    for line,values in ((l,pL/1000.),(r,pR/1000.)):
        marker,=axs[0].plot([t[0]],[values[0]],marker='o',
                            ls='None',markersize=7,zorder=6,
                            markerfacecolor='white',
                            markeredgecolor=line.get_color())
        artists.append((marker,values))
    columns = [
        ('n_tau_grad_L_N', 'Normal viscous L', 'C2', '-'),
        ('n_tau_grad_R_N', 'Normal viscous R', 'C3', '-'),
        ('Y_weak_sum_N', 'Weak multiplier sum', 'C1', '--'),
        ('F_hydro_on_tank_N', 'Net hydrostatic p_R - p_L', 'C0', ':'),
    ]
    for key,label,color,style in columns:
        y=c(key)
        line,=axs[1].plot(t,y,label=label,color=color,ls=style)
        marker,=axs[1].plot([t[0]],[y[0]],marker='o',ls='None',
                             markerfacecolor='white',
                             markeredgecolor=line.get_color(),zorder=5)
        artists.append((marker,y))
    cursors=[ax.axvline(t[0],ls=':',color='gray') for ax in axs]
    axs[1].set(title='Signed wall terms — NOT a certified total load',
               xlabel='Time [s]', ylabel='Separate contributions [N]')
    axs[1].legend(loc='best',fontsize=8);axs[1].grid(alpha=0.25)
    ttl=fig.suptitle('')
    frames=np.unique(np.linspace(0,len(t)-1,num=min(len(t),max_frames),dtype=int))
    def update(i):
        for cursor in cursors:cursor.set_xdata([t[i],t[i]])
        for marker,y in artists:marker.set_data([t[i]],[y[i]])
        ttl.set_text(f'Accepted native state {i} • t={t[i]:.5g} s')
        return cursors+[ttl]+[m for m,_ in artists]
    movie=animation.FuncAnimation(fig,update,frames=frames,interval=1000/fps,
                                  blit=False,repeat=True)
    name='03_wall_contributions_native.gif'
    movie.save(folder/name,writer=animation.PillowWriter(fps=fps))
    plt.close(fig)
    return name


def render_html_overview(report: dict, graphics: list[str], gifs: list[str]) -> str:
    """Render the existing evidence page without touching the filesystem.

    Keep the HTML structure, escaping, ordering and file references stable.
    Human-readable labels are English. HTML is presentational, not a power
    balance or a numerical acceptance gate.
    """
    from html import escape
    def e(v): return escape(str(v))
    titles={
        "01_fluid_profiles.png":"Calculated initial and final free-surface profiles",
        "02_tank_motion.png":"Observed rigid-body translation and yaw",
        "03_energy_and_mass.png":"Hamiltonian ledger and mass drift",
        "12_spinup_profiles_and_parabola.png":"Flat to parabolic free surface: calculated profiles versus theory",
        "13_spinup_physical_dashboard.png":"Spin-up controller, profile RMS, energy and velocity checks",
        "18_spinup_tracking_reference.png":"Tracking diagnostic: command, idealized constant-inertia response and actual PFEM angular speed",
        "17_spinup_angular_momentum_ledger.png":"Canonical angular momentum: actual change versus integrated torque minus effort",
        "14_spinup_towards_parabola.gif":"Actual accepted-state fluid profile approaching the predicted parabola",
        "15_spinup_direct_resistive_port_parity.png":"Equivalent viscous representations within PFEM during spin-up",
        "04_resistive_port_power.png":"Native dissipative power and explicit resistive-port identity",
        "05_accepted_state_energy_ledger.png":"Hamiltonian/work/dissipation: accepted-state diagnostic",
        "06_wall_terms_not_total_force.png":"Left/right hydrostatic pressure forces, near-zero resultant, viscous terms and wall powers (not total force)",
        "07_mass_and_candidate_momentum.png":"Mass conservation and reconstructed BDF candidate",
        "08_fluid_space_time_native_samples.png":"Depth and relative velocity, accepted FE samples",
        "09_direct_vs_resistive_port.png":"Direct versus resistive-port energy, dissipation and reactions",
        "01_fluid_surface_and_velocity.gif":"Genuine fluid free-surface and velocity animation",
        "02_rigid_tank_translation_and_yaw.gif":"Rigid-body response; geometry displayed at true scale",
        "03_wall_contributions_native.gif":"Time evolution of separate wall contributions (not a total force)",
        "10_BDF_candidate_power_and_chain_rule.png":"Native FE Hamiltonian pairing vs reconstructed BE/BDF2 power and chain-rule defect",
        "11_weak_momentum_constant_and_linear.png":"Two exact CG weak tests: phi=1 (net force) and phi=xi (spatial moment). Saved-node BDF residuals, not physical local wall forces.",
    }
    def title_for(path):
        base=Path(path).name
        name=titles.get(base,base)
        parent=Path(path).parent
        return f"{parent.name} — {name}" if parent!=Path(".") else name
    media='\n'.join('<section><h2>'+e(title_for(p))+'</h2><img src="'+e(p)+
                    '" loading="lazy" style="width:100%;max-width:980px"></section>'
                    for p in (graphics+gifs))
    state=e(report.get('status','UNKNOWN'))
    limitations=report.get('scientific_limitations',[])
    notes=''.join('<li>'+e(x)+'</li>' for x in limitations)
    html=f'''<!doctype html><html lang="en"><head><meta charset="utf-8">
<title>SCRIMP tank: mixed pH PFEM with two viscous representations</title><style>
body{{max-width:1080px;margin:2em auto;padding:0 1.2em;font:16px/1.5 system-ui,sans-serif;background:#fafafa;color:#151c27}}
h1{{font-size:2em}}section{{background:#fff;margin:2em 0;padding:1.2em;border-radius:12px;border:1px solid #ddd}}
img{{height:auto;object-fit:contain}}code{{background:#edf1f6;padding:2px 6px}}
</style></head><body><h1>Moving/rotating tank — mixed PFEM discretization</h1>
<p><b>Status:</b> <code>{state}</code></p>
<p>Both viscous realizations use the Partitioned Finite Element Method (PFEM). The comparison concerns the <b>direct weak viscous term versus an explicit resistive port</b>; it is not a comparison of PFEM against another discretization. All graphics show <b>actual accepted finite-element states or GetFEM integrals</b>.</p>
<section><h2>Scientific limits</h2><ul>{notes}</ul></section>{media}
<section><h2>Data and reproduction</h2><p>Read <code>report.json</code>,
<code>direct/</code>, <code>resistive_port/</code> (historical archives: <code>pfem/</code>), <code>*.csv</code> and
<code>*.npz</code> for exact evidence. The research source and SHA-256 are in the report.</p></section>
</body></html>'''
    return html


def create_html_overview(folder: Path, report: dict, graphics: list[str], gifs: list[str]):
    """Write the historical index.html schema using the pure renderer."""
    (folder/'index.html').write_text(
        render_html_overview(report, graphics, gifs), encoding='utf-8')


def comparison_figure(direct: list[dict], resistive: list[dict], folder: Path) -> str:
    """Single figure makes differences small/large in physical units, not normalized by H(0)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    t=np.asarray([r['t'] for r in direct])
    def a(rows,k):return np.array([r[k] for r in rows])
    fig,axs=plt.subplots(3,2,figsize=(13,10),sharex=True,constrained_layout=True)
    for (ax,diff_ax),key,unit,title in zip(axs,
                     ['H_native_J','P_diss_gradient_W','Y_weak_sum_N'],
                     ['J','W','N'],
                     ['Total Hamiltonian','Dissipation power','Weak wall multipliers (sum)']):
        y0=a(direct,key); y1=a(resistive,key)
        ax.plot(t,y0,label='Eliminated viscosity')
        ax.plot(t,y1,linestyle='--',label='Explicit resistive port')
        ax.set(ylabel=unit,title=title)
        ax.grid(alpha=0.25);ax.legend(fontsize=8)
        # Plot the DIFFERENCE too: two almost identical curves can look
        # convincing while hiding a small but scientifically meaningful drift.
        difference=y1-y0
        diff_ax.plot(t,difference,label='Resistive port - direct')
        diff_ax.axhline(0,linestyle=':',linewidth=1)
        diff_ax.set(ylabel=f'Difference [{unit}]',
                    title=f'Max |difference| = {np.max(np.abs(difference)):.3e} {unit}')
        diff_ax.grid(alpha=0.25)
    axs[-1,0].set_xlabel('Time [s]')
    axs[-1,1].set_xlabel('Time [s]')
    fig.suptitle('Two viscous representations within mixed PFEM: values and signed discrepancies')
    fig.savefig(folder/'09_direct_vs_resistive_port.png',dpi=160);plt.close(fig)
    return '09_direct_vs_resistive_port.png'


def generate_media(case,folder,*,no_gifs: bool, gif_frames: int, gif_fps: int,compare_partner=None):
    files=[];gifs=[];warnings=[]
    try:
        if case['rows'] is not None:
            files+=visualize_wall_and_power(case['rows'],folder,case['viscosity_form'])
            weak_moment_figure=visualize_weak_momentum_tests(
                case['rows'],folder,case['viscosity_form'])
            if weak_moment_figure is not None:
                files.append(weak_moment_figure)
        files+=visualize_space_time(case['data'],folder,case['viscosity_form'])
        if compare_partner is not None and case['rows'] is not None and compare_partner['rows'] is not None:
            files.append(comparison_figure(compare_partner['rows'],case['rows'],folder))
    except Exception as exc:
        warnings.append('PNG research plots: '+repr(exc))
    if not no_gifs:
        try:
            gifs=write_gifs_from_native_data(case['data'],folder,
                                             max_frames=gif_frames,fps=gif_fps)
            if case['rows'] is not None:
                gifs.append(write_wall_history_gif(case['rows'],folder,
                            max_frames=gif_frames,fps=gif_fps))
        except Exception as exc:
            warnings.append('GIF media (does NOT invalidate numerical simulation): '+repr(exc))
    return files,gifs,warnings



def render_time_study_report(directory: Path) -> None:
    """Rebuild the time-study figure/HTML from an immutable time_study.json."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    with (directory/'time_study.json').open(encoding='utf-8') as f:
        meta=json.load(f)
    if meta.get('status')!='PASS_THREE_LEVEL_NATIVE_TIME_STUDY':
        raise ValueError('Cannot render an incomplete time-study')
    rows=meta['results']; orders=meta['observed_ledger_halving_slopes']; details=meta['cases']
    fig,ax=plt.subplots(1,1,figsize=(10,5.5),constrained_layout=True)
    for form in ('direct','resistive_port'):
        these=sorted([r for r in rows if canonical_viscosity_form(r['formulation'])==form],
                     key=lambda x:x['dt_s'])
        x=np.array([r['dt_s'] for r in these])
        y=np.array([abs(r['final_energy_accepted_trap_defect_J']) for r in these])
        ax.plot(x,y,marker='o',label=form)
    ax.set(xscale='log',yscale='log',xlabel='Accepted BDF time step [s]',
           ylabel='Absolute accepted-state energy ledger at common final time [J]',
           title='Temporal refinement: full energy ledger (fixed spatial mesh)')
    ax.grid(which='both',alpha=.3);ax.legend()
    fig.text(.5,.015,'Observed halving trends, NOT a PETSc TS-stage power identity or formal temporal order',
             ha='center',fontsize=8)
    fig.savefig(directory/'time_study_ledger.png',dpi=150)
    plt.close(fig)
    body=['<!doctype html><html lang="en"><head><meta charset="utf-8">',
          '<meta name="viewport" content="width=device-width, initial-scale=1">',
          '<title>SCRIMP tank: viscous-form BDF temporal refinement</title>',
          '<style>body{max-width:1000px;margin:2rem auto;font:16px sans-serif;'
          'line-height:1.55;padding:0 1rem}table{border-collapse:collapse}'
          'td,th{border:1px solid #bbb;padding:.4rem}th{background:#eee}'
          'img{max-width:100%}code{white-space:pre-wrap}</style></head><body>',
          '<h1>Native time-refinement study: direct weak viscosity versus explicit resistive port</h1>']
    # Keep HTML construction plain; no JS or external data needed for reading.
    body.append('<p><strong>Native pass:</strong> two independent viscosity forms, three nested BDF step sizes. '
                'Both share the same FE mesh and physical parameters.</p>')
    body.append('<p><strong>Interpretation:</strong> saved-state energy ledgers and BDF power candidates, '
                'not native PETSc TS-stage power. The first-step candidate is only an endpoint chord: '
                'PETSc internally restarts BDF2 with a half-stage, not a full BE step. '
                'The complete physical wall reaction remains open.</p>')
    body.append('<img src="time_study_ledger.png" alt="Accepted-state energy ledger vs time step">')
    body.append('<h2>Numerical table</h2><table><tr><th>dt (s)</th><th>Form</th>'
                '<th>Final ledger (mJ)</th><th>Post-start BDF power residual (W)</th>'
                '<th>First-step candidate residual bound (W)</th></tr>')
    for r in sorted(rows,key=lambda a:(-a['dt_s'],a['formulation'])):
        body.append(f'<tr><td>{r["dt_s"]:.6g}</td><td>{html.escape(canonical_viscosity_form(r["formulation"]))}</td>'
                    f'<td>{1e3*r["final_energy_accepted_trap_defect_J"]:.8g}</td>'
                    f'<td>{r["max_abs_BDF_candidate_power_residual_after_startup_W"]:.5g}</td>'
                    f'<td>{r["max_abs_BDF_candidate_power_residual_W"]:.5g}</td></tr>')
    body.append('</table><h2>Observed slopes</h2><p>These are only two ratios per formulation; '
                'spatial error and BDF startup are held fixed, not eliminated.</p><ul>')
    for item in orders:
        exponent=item['ledger_halving_slope_observed_not_exact_order']
        slope=f'{exponent:.3f}' if exponent is not None else 'undefined (zero ledger)'
        body.append(f'<li>{html.escape(item["formulation"])}: '
                    f'{item["dt_coarse_s"]:g} to {item["dt_fine_s"]:g} s: '
                    f'log-halving slope {slope}</li>')
    body.append('</ul><h2>Full native diagnostics</h2><ul>')
    for item in details:
        sub=html.escape(item['level'],quote=True)
        body.append(f'<li><a href="{sub}/index.html">{sub}: native report and plots</a></li>')
    body.append('</ul><p><a href="time_study.csv">Numerical CSV</a> | '
                '<a href="time_study.json">Provenance JSON</a></p>'
                '</body></html>')
    (directory/'index.html').write_text('\n'.join(body),encoding='utf-8')



def time_study_field_pair_error(coarse: dict, fine: dict, name: str) -> tuple[float,float]:
    """Final and maximum-in-time discrepancy at EXACT shared saved times.

    This is a POST-PROCESS diagnostic of one pair of already stored trajectories.
    Only spatial fields receive plotting-grid L2 integration. Scalars receive
    absolute discrepancies. The returned quantities retain their physical units.
    """
    tc=np.asarray(coarse['time'],dtype=float).reshape(-1)
    tf=np.asarray(fine['time'],dtype=float).reshape(-1)
    xc=np.asarray(coarse['xi'],dtype=float).reshape(-1)
    xf=np.asarray(fine['xi'],dtype=float).reshape(-1)
    if tc.size<3 or tf.size!=2*(tc.size-1)+1 or np.any(np.diff(tc)<=0) or np.any(np.diff(tf)<=0):
        raise ValueError('Stored temporal grids must be nested, uniform and strictly increasing')
    if not np.allclose(tc,tf[::2],rtol=0,atol=5e-13):
        raise ValueError('Saved times do not coincide; interpolation is intentionally forbidden')
    if xc.shape!=xf.shape or not np.allclose(xc,xf,rtol=0,atol=1e-12):
        raise ValueError('Spatial plotting grids differ: comparison is invalid')
    a=np.asarray(coarse[name],dtype=float)
    b=np.asarray(fine[name],dtype=float)[::2]
    if a.shape!=b.shape or a.shape[0]!=tc.size or not np.all(np.isfinite(a-b)):
        raise ValueError(f'Bad stored state arrays for {name}: {a.shape} versus {b.shape}')
    d=a-b
    if name in ('h','relative_u'):
        if a.ndim!=2 or a.shape[1]!=xc.size:
            raise ValueError(f'Expected sampled spatial profile for {name}')
        # Spatial plotting-grid trapezoid, NOT native FE quadrature.
        values=np.sqrt(np.maximum(0.,np.trapezoid(d*d,xc,axis=1)))
    else:
        if a.ndim!=1:
            raise ValueError(f'Expected scalar time series for {name}')
        values=np.abs(d)
    return float(values[-1]),float(np.max(values))


def analyze_existing_time_study(directory: Path) -> int:
    """Enrich an EXISTING native study with field-difference evidence.

    Run with --analyze-time-study --output-dir EXISTING_DIR. Never launches
    SCRIMP/GetFEM/PETSc; thus it can be tested offline with an extracted ZIP.
    The previously qualified time_study.json is read but never rewritten.
    """
    import csv
    import hashlib
    import html
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    directory=Path(directory)
    master=directory/'time_study.json'
    if not master.is_file():
        raise ValueError(f'No qualified native time_study.json at {master}')
    meta=json.loads(master.read_text(encoding='utf-8'))
    if meta.get('status')!='PASS_THREE_LEVEL_NATIVE_TIME_STUDY':
        raise ValueError('Stored time study did not PASS native qualification')
    cases=sorted(meta.get('cases',[]),key=lambda c:c['dt_s'],reverse=True)
    if len(cases)!=3:
        raise ValueError('Exactly three native time levels are required')
    if len({c.get('source_sha256') for c in cases})!=1:
        raise ValueError('Native child sources differ; cannot treat as a controlled study')
    all_states={}
    for case in cases:
        label=case['level']
        n=case['number_of_steps']
        for form in ('direct','resistive_port'):
            case_root=directory/label
            sub=(case_root/'direct' if form=='direct'
                 else resistive_port_output_folder(case_root))
            result_path=sub/'fields.npz'
            if not result_path.is_file():
                raise ValueError(f'Native stored fields missing: {result_path}')
            with np.load(result_path,allow_pickle=False) as dat:
                state={k:np.asarray(dat[k]).copy() for k in dat.files}
            case_report=json.loads((directory/label/'report.json').read_text(encoding='utf-8'))
            startup=int(case_report.get('configuration',{}).get('bdf_startup_substeps',1))
            expected=n+{1:1,2:2,4:5}[startup]
            if state['time'].size!=expected:
                raise ValueError(f'Saved time count mismatch in {label}/{form}')
            all_states[label,form]=state
    field_labels={
        'h':('Depth h','sampled spatial L2','m sqrt(m)'),
        'relative_u':('Relative speed u','sampled spatial L2','m/s sqrt(m)'),
        'D':('Translation D','absolute value','m'),
        'V':('Tank speed V','absolute value','m/s'),
        'theta':('Yaw theta','absolute value','rad'),
        'omega':('Yaw rate omega','absolute value','rad/s'),
        'Ptheta':('Angular momentum Ptheta','absolute value','kg m2/s'),
        'energy':('Hamiltonian H','absolute value','J'),
    }
    rows=[]
    for form in ('direct','resistive_port'):
        c,m,f=[all_states[case['level'],form] for case in cases]
        for key,(label,kind,unit) in field_labels.items():
            coarse_final,coarse_max=time_study_field_pair_error(c,m,key)
            fine_final,fine_max=time_study_field_pair_error(m,f,key)
            # A zero difference does not prove an infinite observed order.
            # Roundoff can dominate tiny differences; do not make a claim.
            slope=(float(np.log2(coarse_final/fine_final))
                   if coarse_final>0 and fine_final>0 else None)
            max_slope=(float(np.log2(coarse_max/fine_max))
                       if coarse_max>0 and fine_max>0 else None)
            rows.append(dict(formulation=form,field=key,label=label,
                norm=kind,unit=unit,
                difference_dt2_dt1_final=coarse_final,
                difference_dt1_dt05_final=fine_final,
                observed_final_difference_slope_not_order=slope,
                difference_dt2_dt1_max_shared_times=coarse_max,
                difference_dt1_dt05_max_shared_times=fine_max,
                observed_max_difference_slope_not_order=max_slope))
    if len(rows)!=16:
        raise RuntimeError('Expected exactly eight observables and two formulations')
    # Provenance and all limits are carried into every machine-readable table.
    result={'status':'PASS_OFFLINE_SAMPLED_FIELD_DIFFERENCE_AUDIT',
        'source':'EXISTING NATIVE time_study_v052; this pass did NOT solve PETSc',
        'native_case_source_sha256':cases[0]['source_sha256'],
        'postprocessor_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'norm_caveat':'Sampled xi-grid trapezoidal L2 for h,u; NOT FE-native norms',
        'order_caveat':'Ratios of differences between three fixed-mesh approximations; NOT proven time-convergence orders',
        'time_caveat':'Compared exactly coinciding saved time nodes; NO time interpolation',
        'rows':rows}
    (directory/'time_study_fields.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    with (directory/'time_study_fields.csv').open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    # One readable figure: final shared-time differences for each variable.
    # Depth/relative speed and mechanical variables have different units, so
    # plotting dimensionless observed slopes (rather than mixing magnitudes)
    # is intentionally easier to interpret.
    fig,ax=plt.subplots(figsize=(11,6),constrained_layout=True)
    labels=[field_labels[k][0] for k in field_labels]
    xpos=np.arange(len(labels))
    for shift,form in ((-0.09,'direct'),(0.09,'resistive_port')):
        vals=[next(r for r in rows if r['field']==k and r['formulation']==form)
              ['observed_final_difference_slope_not_order'] for k in field_labels]
        ax.scatter(xpos+shift,vals,label=form,s=40)
    ax.axhline(2.,linestyle='--',linewidth=1,label='Reference slope 2')
    ax.set_xticks(xpos,labels,rotation=25,ha='right')
    ax.set(ylabel='Observed final-time difference ratio (log2); NOT a proven order',
           title='Temporal differences of saved trajectories (fixed spatial mesh)')
    ax.grid(axis='y',alpha=.3);ax.legend()
    fig.savefig(directory/'time_study_fields.png',dpi=170)
    plt.close(fig)
    # Update the existing one-file viewer, idempotently; keep links to all
    # qualified native subcases and source provenance intact.
    page=directory/'index.html'
    if page.is_file():
        body=page.read_text(encoding='utf-8')
        mark='<!-- SAMPLED_FIELD_STUDY_V053 -->'
        if mark not in body:
            fragment=(mark+'<section><h2>Temporal differences of stored trajectories</h2>'
                '<p>Already-qualified native outputs; no additional solver runs. '
                'Fields h and u use sampled-grid L2, NOT native FE mass norms. '
                'These are differences of approximations, NOT exact errors.</p>'
                '<p><a href="time_study_fields.csv">Field comparison CSV</a> | '
                '<a href="time_study_fields.json">Machine-readable caveats and data</a></p>'
                '<img src="time_study_fields.png" alt="Observed time-difference slopes by field">'
                '</section>')
            if '</body>' not in body:
                raise ValueError('Cannot safely extend time-study index.html')
            page.write_text(body.replace('</body>',fragment+'</body>',1),encoding='utf-8')
    print('FIELD STUDY STATUS: PASS_OFFLINE_SAMPLED_FIELD_DIFFERENCE_AUDIT')
    for row in rows:
        if row['formulation']=='direct':
            print('FIELD ROW:',row['field'],
                  f'coarse-medium={row["difference_dt2_dt1_final"]:.8g}',
                  f'medium-fine={row["difference_dt1_dt05_final"]:.8g}',
                  f'observed slope={row["observed_final_difference_slope_not_order"]:.5g}')
    print('Review:',directory/'index.html')
    print('IMPORTANT: no new GetFEM/PETSc run; h/u norms use a plotting grid.')
    return 0


def mechanical_exchange_from_saved_native(fields: dict, wall_rows: list[dict], cfg: Physics):
    """Independent accepted-state checks of inferred shell actions.

    In laboratory X, for the empty rigid tank with only prescribed external
    force and fluid contact,
        F_liquid->tank^X = M_T * dV/dt - F_external.
    Independently, total canonical P = M_T V + P_liquid^X, so
        F_liquid->tank^X = -d(P_liquid^X)/dt
    when the TOTAL P equation satisfies P_dot=F_external.

    The latter is action/reaction bookkeeping, not a local wall-traction
    derivation. For the yaw equation, Ptheta=J_T*omega+L_liquid(Z about
    moving centre), Ptheta_dot=-e_theta+M_external, which gives
        M_liquid->tank^Z = -dL_liquid/dt - e_theta.
    The -e_theta term is essential because Ptheta is a CANONICAL moment,
    and cannot be omitted when the centre moves/rotates.

    Integrated physical quantities are independently reconstructed from
    native FE moments saved in fields.npz:
        P_liquid^X = M_fluid*V + cos(theta)*int(rho*a*u)
                     - sin(theta)*omega*int(rho*a*xi),
        L_liquid^Z = omega*int(rho*a*xi^2)
                     - V*sin(theta)*int(rho*a*xi).

    End-face longitudinal stress proxy under the chosen 1-D closure is
        F_end^X = cos(theta) * [ (p_R-p_L) - (tau_R-tau_L) ].
    This is NOT the full wetted tank reaction: lateral and geometric
    terms are unresolved in this 1-D shallow/narrow model. A discrepancy
    F_shell-F_end is recorded, never interpreted as an identified load.
    """
    names=('time','V','omega','theta','P','Ptheta','theta_effort',
           'mass','fluid_first_moment','fluid_yaw_inertia',
           'fluid_relative_momentum')
    for key in names:
        if key not in fields:
            raise ValueError(f'Native mechanical audit needs stored field {key!r}')
    t=np.asarray(fields['time'],dtype=float).reshape(-1)
    if len(t)<3 or len(wall_rows)!=len(t) or np.any(np.diff(t)<=0):
        raise ValueError('Mechanical audit requires >=3 increasing native time nodes')
    h=np.diff(t)
    if not np.allclose(h,h[0],rtol=1e-10,atol=1e-12):
        raise ValueError('Mechanical audit assumes constant time step for BE/BDF2 candidates')
    for i,r in enumerate(wall_rows):
        if not np.isclose(float(r['t']),t[i],atol=1e-12,rtol=0):
            raise ValueError('Wall traces and native FE states are not time-aligned')
    d={k:np.asarray(fields[k],dtype=float).reshape(-1) for k in names if k!='time'}
    if any(v.shape!=t.shape or not np.all(np.isfinite(v)) for v in d.values()):
        raise ValueError('Nonfinite or shape-inconsistent native physical series')
    V,omega,theta=(d[k] for k in ('V','omega','theta'))
    force=cfg.force_amplitude*np.sin(2*np.pi*t)
    torque=cfg.torque_amplitude*np.sin(2*np.pi*t)
    # Two INDEPENDENT ways to construct water momentum, using full-precision
    # GetFEM scalar integrals, not the 12-significant-digit timeseries.csv.
    px_can=d['P']-cfg.tank_mass*V
    px_fe=(d['mass']*V+np.cos(theta)*d['fluid_relative_momentum']
           -np.sin(theta)*omega*d['fluid_first_moment'])
    lz_can=d['Ptheta']-cfg.tank_inertia*omega
    lz_fe=(omega*d['fluid_yaw_inertia']
           -V*np.sin(theta)*d['fluid_first_moment'])
    # Independent algebraic state-gate: otherwise time derivatives of two
    # momenta could agree spuriously despite inconsistent DAE endpoints.
    px_error=np.max(np.abs(px_can-px_fe))
    lz_error=np.max(np.abs(lz_can-lz_fe))
    px_scale=max(1.,np.max(np.abs(px_can)))
    lz_scale=max(1.,np.max(np.abs(lz_can)))
    if px_error>1e-8*px_scale or lz_error>1e-8*lz_scale:
        raise ValueError(f'Native FE/canonical momentum mismatch: {px_error}, {lz_error}')
    def bdf(a):
        out=np.full(a.shape,np.nan)
        for i in range(1,len(a)):
            out[i]=float(bdf2_first_derivative(a,t,i))
        return out
    dV,dom,dp,dpt=bdf(V),bdf(omega),bdf(d['P']),bdf(d['Ptheta'])
    # Empty tank acceleration-based INTERNAL action from liquid; NOT the
    # net external force port seen by a supporting Euler--Bernoulli beam.
    F_shell=cfg.tank_mass*dV-force
    T_shell=cfg.tank_inertia*dom-torque
    # Native FE momentum-based action; -e_theta is the canonical yaw term.
    F_from_fluid=-bdf(px_fe)
    T_from_fluid=-bdf(lz_fe)-d['theta_effort']
    force_closure=F_shell-F_from_fluid
    torque_closure=T_shell-T_from_fluid
    # The finite-width side-wall load is NOT inferred by subtraction:
    # label this explicitly as an UNEXPLAINED difference of two proxies.
    pL=np.asarray([float(r['p_hydro_L_N']) for r in wall_rows])
    pR=np.asarray([float(r['p_hydro_R_N']) for r in wall_rows])
    tauL=np.asarray([float(r['tau_grad_L_N']) for r in wall_rows])
    tauR=np.asarray([float(r['tau_grad_R_N']) for r in wall_rows])
    yweak=np.asarray([float(r['Y_weak_sum_N']) for r in wall_rows])
    F_hydro_end=np.cos(theta)*(pR-pL)
    F_visc_end=-np.cos(theta)*(tauR-tauL)
    F_end=F_hydro_end+F_visc_end
    end_difference=F_shell-F_end
    rows=[]
    for i in range(len(t)):
        item={'t_s':float(t[i]),
              'rate_kind':'unavailable' if i==0 else ('BE candidate' if i==1 else 'BDF2 candidate'),
              'F_external_X_N':float(force[i]),'M_external_Z_Nm':float(torque[i]),
              'V_mps':float(V[i]),'omega_radps':float(omega[i]),
              'fluid_P_X_canonical_kgmps':float(px_can[i]),
              'fluid_P_X_FE_kgmps':float(px_fe[i]),
              'fluid_L_Z_canonical_kgm2ps':float(lz_can[i]),
              'fluid_L_Z_FE_kgm2ps':float(lz_fe[i]),
              'weak_wall_Y_sum_N_not_a_total_force':float(yweak[i]),
              'end_hydro_X_N_only':float(F_hydro_end[i]),
              'end_visc_X_N_only':float(F_visc_end[i]),
              'end_pressure_visc_X_N_INCOMPLETE':float(F_end[i])}
        if i:
            item.update({
                'F_fluid_on_empty_tank_from_accel_X_N':float(F_shell[i]),
                'F_fluid_on_empty_tank_from_liquid_momentum_X_N':float(F_from_fluid[i]),
                'M_fluid_on_empty_tank_from_accel_Z_Nm':float(T_shell[i]),
                'M_fluid_on_empty_tank_from_liquid_angular_Z_Nm':float(T_from_fluid[i]),
                'F_action_reaction_BDF_closure_N':float(force_closure[i]),
                'M_action_reaction_BDF_closure_Nm':float(torque_closure[i]),
                'F_end_proxy_minus_inferred_X_N_UNRESOLVED':float(F_end[i]-F_shell[i]),
                'P_internal_liquid_to_shell_candidate_W':float(F_shell[i]*V[i]+T_shell[i]*omega[i]),
                'P_aggregate_EXTERNAL_port_W':float(force[i]*V[i]+torque[i]*omega[i]),
                'P_BDF_total_linear_balance_residual_N':float(dp[i]-force[i]),
                'M_BDF_canonical_balance_residual_Nm':float(dpt[i]+d['theta_effort'][i]-torque[i]),
                })
        else:
            item.update({key:None for key in (
                'F_fluid_on_empty_tank_from_accel_X_N',
                'F_fluid_on_empty_tank_from_liquid_momentum_X_N',
                'M_fluid_on_empty_tank_from_accel_Z_Nm',
                'M_fluid_on_empty_tank_from_liquid_angular_Z_Nm',
                'F_action_reaction_BDF_closure_N','M_action_reaction_BDF_closure_Nm',
                'F_end_proxy_minus_inferred_X_N_UNRESOLVED',
                'P_internal_liquid_to_shell_candidate_W',
                'P_aggregate_EXTERNAL_port_W',
                'P_BDF_total_linear_balance_residual_N',
                'M_BDF_canonical_balance_residual_Nm',
            )})
        rows.append(item)
    if not np.all(np.isfinite(F_shell[2:])) or not np.all(np.isfinite(T_shell[2:])):
        raise ValueError('Nonfinite reconstructed body actions')
    def mm(a):return float(np.max(np.abs(a[2:])))
    summary={
        'states':len(t),'dt_s':float(h[0]),'t_final_s':float(t[-1]),
        'max_FE_vs_canonical_fluid_P_X_kgmps':float(px_error),
        'max_FE_vs_canonical_fluid_L_Z_kgm2ps':float(lz_error),
        'max_BDF2_action_reaction_force_closure_N':mm(force_closure),
        'max_BDF2_action_reaction_torque_closure_Nm':mm(torque_closure),
        'max_abs_inferred_fluid_to_shell_force_X_N':mm(F_shell),
        'max_abs_inferred_fluid_to_shell_torque_Z_Nm':mm(T_shell),
        'max_abs_INCOMPLETE_end_force_X_N':mm(F_end),
        'max_abs_difference_end_proxy_vs_shell_action_N_NOT_SIDES':mm(end_difference),
        'final_F_fluid_to_shell_from_acceleration_X_N':float(F_shell[-1]),
        'final_F_pressure_visc_end_proxy_X_N_INCOMPLETE':float(F_end[-1]),
        'final_M_fluid_to_shell_from_acceleration_Z_Nm':float(T_shell[-1]),
        'first_step_BDF_candidate_force_closure_N':float(force_closure[1]),
        'first_step_BDF_candidate_torque_closure_Nm':float(torque_closure[1]),
    }
    # We gate only exact-state FE moments and post-startup canonical action
    # bookkeeping. We emphatically DO NOT gate the incomplete end stresses.
    if mm(force_closure)>1e-6*max(1.,mm(F_shell)):
        raise ValueError('BDF2 fluid/shell linear action bookkeeping failed')
    if mm(torque_closure)>1e-6*max(1.,mm(T_shell)):
        raise ValueError('BDF2 fluid/shell yaw action bookkeeping failed')
    return rows,summary


def analyze_existing_mechanical_exchange(directory: Path) -> int:
    """Audit all six ALREADY-QUALIFIED native trajectories without PETSc.

    Nothing in the published time_study.json, its native subdirectories or
    physical source is overwritten. New files are additive and idempotent.
    Use --analyze-mechanical-exchange --output-dir EXISTING_STUDY.
    """
    import csv
    import html
    import hashlib
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    directory=Path(directory)
    manifest=directory/'time_study.json'
    if not manifest.is_file():
        raise ValueError(f'Existing qualified time-study manifest missing: {manifest}')
    meta=json.loads(manifest.read_text(encoding='utf-8'))
    if meta.get('status')!='PASS_THREE_LEVEL_NATIVE_TIME_STUDY':
        raise ValueError('Mechanical exchange audit requires a PASS native time study')
    cases=sorted(meta.get('cases',[]),key=lambda c:c['dt_s'],reverse=True)
    if len(cases)!=3 or len({c.get('source_sha256') for c in cases})!=1:
        raise ValueError('Mechanical exchange audit requires 3 identically sourced native levels')
    all_rows=[];all_summaries=[];plot_data={}
    for case in cases:
        level=case['level']
        for form in ('direct','resistive_port'):
            case_root=directory/level
            sub=(case_root/'direct' if form=='direct'
                 else resistive_port_output_folder(case_root))
            with np.load(sub/'fields.npz',allow_pickle=False) as archive:
                fields={key:np.asarray(archive[key]).copy() for key in archive.files}
            cfg=Physics(**json.loads((sub/'parameters.json').read_text(encoding='utf-8')))
            cfg.validate()
            with (sub/'wall_energy_native.csv').open(newline='',encoding='utf-8') as f:
                trace=list(csv.DictReader(f))
            rows,summary=mechanical_exchange_from_saved_native(fields,trace,cfg)
            summary.update({'level':level,'formulation':form,
                            'native_source_sha256':case['source_sha256']})
            for row in rows:
                all_rows.append({'level':level,'formulation':form,**row})
            all_summaries.append(summary)
            plot_data[level,form]=rows
    # Agreement of the two independently solved viscosity formulations is
    # a useful *additional* gate, not implied by the canonical bookkeeping.
    for case in cases:
        name=case['level']
        dr,pr=plot_data[name,'direct'],plot_data[name,'resistive_port']
        if len(dr)!=len(pr):
            raise ValueError('Direct/resistive-port mechanical action series have differing lengths')
        for a,b in zip(dr[2:],pr[2:]):
            for key in ('F_fluid_on_empty_tank_from_accel_X_N',
                        'M_fluid_on_empty_tank_from_accel_Z_Nm'):
                if abs(a[key]-b[key])>1e-7*max(1.,abs(a[key]),abs(b[key])):
                    raise ValueError(f'Mechanical-action direct/resistive-port parity failed for {key}')
    output={
        'status':'PASS_OFFLINE_BDF_MECHANICAL_EXCHANGE_BOOKKEEPING',
        'evidence':'Six PREVIOUSLY completed native runs; no new solver invocation',
        'native_research_source_sha256':cases[0]['source_sha256'],
        'postprocessor_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'scope':'Only reduced 1-D liquid + empty rigid tank; no beam or real aircraft',
        'derivative_caveat':'Saved-state BE/BDF2 CANDIDATES. Not PETSc internal TS-stage derivatives.',
        'physical_force_caveat':'Empty-shell actions inferred by rigid accelerations and canonical global balances; NOT independently reconstructed from wetted boundary stress.',
        'end_faces_caveat':'Pressure/normal viscosity at two axial ends give INCOMPLETE force proxy: transverse/lateral and moving-frame terms unaccounted; difference IS NOT measured side-wall force.',
        'weak_multiplier_caveat':'Y_L+Y_R enforces relative wall speed; it is NOT automatically a hydrostatic wall force nor a certified total load.',
        'port_caveat':'The external aggregate pH interconnection ports are (F_external,V) and (M_external,omega); fluid-to-empty-shell reaction is an INTERNAL quantity.',
        'summary':all_summaries,
    }
    (directory/'mechanical_exchange_summary.json').write_text(
        json.dumps(output,indent=2)+'\n',encoding='utf-8')
    keys=list(all_rows[0].keys())
    with (directory/'mechanical_exchange_native_reanalysis.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader();writer.writerows(all_rows)
    fine=cases[-1]['level']
    dr=plot_data[fine,'direct'];pr=plot_data[fine,'resistive_port']
    def col(data,key):
        return np.array([np.nan if item[key] is None else float(item[key]) for item in data])
    t=col(dr,'t_s')
    fig,ax=plt.subplots(figsize=(11,6),constrained_layout=True)
    ax.plot(t[1:],col(dr,'F_fluid_on_empty_tank_from_accel_X_N')[1:],
            label='Fluid on empty tank: rigid acceleration inference (direct)',linewidth=2)
    ax.plot(t[1:],col(pr,'F_fluid_on_empty_tank_from_accel_X_N')[1:],
            linestyle='--',label='Same inference (explicit resistive port)')
    ax.plot(t,col(dr,'end_hydro_X_N_only'),label='Hydrostatic: two end faces only')
    ax.plot(t,col(dr,'end_visc_X_N_only'),label='Viscous: two end faces only')
    ax.plot(t,col(dr,'end_pressure_visc_X_N_INCOMPLETE'),
            linestyle=':',label='End-face sum, INCOMPLETE')
    ax.set(title='Mechanical action: inferred shell load vs incomplete end-face stresses',
           xlabel='Native saved time [s]',ylabel='Laboratory-X generalized force [N]')
    ax.grid(alpha=.3);ax.legend(fontsize=8,loc='best')
    fname='mechanical_exchange_force_not_complete_wall.png'
    fig.savefig(directory/fname,dpi=160);plt.close(fig)
    fig,ax=plt.subplots(figsize=(11,5.7),constrained_layout=True)
    ax.plot(t[1:],col(dr,'M_fluid_on_empty_tank_from_accel_Z_Nm')[1:],
            label='Yaw action from rigid angular acceleration',linewidth=2)
    ax.plot(t[1:],col(dr,'M_fluid_on_empty_tank_from_liquid_angular_Z_Nm')[1:],
            linestyle='--',label='Independent fluid angular moment + canonical co-energy')
    ax.plot(t[1:],col(pr,'M_fluid_on_empty_tank_from_accel_Z_Nm')[1:],
            linestyle=':',label='Resistive-port acceleration inference')
    ax.set(title='Yaw action/reaction bookkeeping, not an independently measured wall torque',
           xlabel='Native saved time [s]',ylabel='Yaw moment [N m]')
    ax.grid(alpha=.3);ax.legend(fontsize=8,loc='best')
    tname='mechanical_exchange_yaw_bookkeeping.png'
    fig.savefig(directory/tname,dpi=160);plt.close(fig)
    # Add one review section to the SAME top-level HTML (no extra document).
    page=directory/'index.html'
    if page.is_file():
        old=page.read_text(encoding='utf-8')
        mark='<!-- MECHANICAL_EXCHANGE_AUDIT_V054 -->'
        if mark not in old:
            fragment=(mark+'<section><h2>Mechanical exchange / wall-force qualification</h2>'
              '<p>Already-qualified native field histories; this offline pass DOES NOT solve PETSc. '
              'Liquid-to-empty-shell actions are inferred from acceleration and verified against full fluid momentum, '
              'whereas the pressure/viscous longitudinal end-face expressions are INCOMPLETE. '
              'The difference does not identify a lateral-wall force.</p>'
              '<p><strong>External power ports of the combined fluid+tank model:</strong> '
              '(F, V) and (M, omega). Wall reactions are internal and distinct.</p>'
              '<p><a href="mechanical_exchange_native_reanalysis.csv">Saved-state force and torque CSV</a> | '
              '<a href="mechanical_exchange_summary.json">Machine-readable qualification and caveats</a></p>'
              f'<img src="{html.escape(fname)}" alt="Inferred shell force against incomplete end-face terms">'
              f'<img src="{html.escape(tname)}" alt="Inferred yaw action and independent canonical balance">'
              '</section>')
            if '</body>' not in old:
                raise ValueError('Cannot safely extend existing native study HTML')
            page.write_text(old.replace('</body>',fragment+'</body>',1),encoding='utf-8')
    print('MECHANICAL EXCHANGE STATUS: PASS_OFFLINE_BDF_MECHANICAL_EXCHANGE_BOOKKEEPING')
    for summary in all_summaries:
        if summary['formulation']=='direct':
            print('MECHANICAL LEVEL:',summary['level'],
                  'BDF2 F closure',f"{summary['max_BDF2_action_reaction_force_closure_N']:.3e}",
                  'BDF2 M closure',f"{summary['max_BDF2_action_reaction_torque_closure_Nm']:.3e}",
                  'final shell F',f"{summary['final_F_fluid_to_shell_from_acceleration_X_N']:.6g}",
                  'final end-face proxy',f"{summary['final_F_pressure_visc_end_proxy_X_N_INCOMPLETE']:.6g}")
    print('Review:',directory/'index.html')
    print('CAUTION: these are BDF saved-node reconstructions; full wetted-boundary traction is UNQUALIFIED.')
    return 0


def _saved_case(folder: Path, label: str) -> dict:
    """Read only immutable solved values; never import GetFEM or re-solve."""
    with np.load(folder/'fields.npz', allow_pickle=False) as archive:
        data={key:np.asarray(archive[key]).copy() for key in archive.files}
    csv_path=folder/'wall_energy_native.csv'
    rows=None
    if csv_path.exists():
        with csv_path.open(newline='',encoding='utf-8') as handle:
            raw=list(csv.DictReader(handle))
        # Preserve numeric scalar types, including unavailable startup rates.
        text_fields={'q_const_derivative_kind','q_weak_test_status'}
        rows=[{key:(value if key in text_fields else
                    (None if value=='' else float(value)))
               for key,value in row.items()} for row in raw]
    return {'data':data,'rows':rows,'viscosity_form':label}


def spinup_constant_inertia_reference(time, cfg: Physics) -> np.ndarray:
    """Reference ONLY: closed-loop I_ref*omega_dot = M_ext.

    This neglects the changing fluid inertia and relative-fluid motions.
    It is NOT a second simulator or a reference solution to the coupled
    PFEM model; deviations are expected and must NOT be used as hard gates.
    """
    if cfg.spinup_target_spin is None:
        raise ValueError("Constant-inertia reference needs a spin-up command")
    t=np.asarray(time,dtype=float)
    if not np.all(np.isfinite(t)) or np.any(t<0):
        raise ValueError("Reference times must be finite and nonnegative")
    feedback=float(cfg.spinup_relaxation_time)
    ramp=float(cfg.spinup_ramp_time)
    target=float(cfg.spinup_target_spin)
    if feedback<=0 or ramp<=0:
        raise ValueError("Spin-up time constants must be positive")
    if np.isclose(feedback,ramp,rtol=1e-10,atol=0.):
        # Continuous limit when both time constants coincide.
        return target*(1.-np.exp(-t/feedback)*(1.+t/feedback))
    return target*(1.-(feedback*np.exp(-t/feedback)
                     -ramp*np.exp(-t/ramp))/(feedback-ramp))


def plot_spinup_tracking_curves(ax, t, command, ideal_spin, omega,
                                target):
    """Show near-coincident real and approximate speed curves distinctly.

    The analytical constant-inertia curve and the native PFEM trajectory
    may differ by less than a line width: draw the actual solution first,
    then the dashed/orange reference ABOVE it, with sparse hollow markers.
    Explicit colors keep the legend stable irrespective of plot order.
    """
    t=np.asarray(t,dtype=float)
    markers=max(1,len(t)//12)
    artists={}
    artists["command"],=ax.plot(
        t,command,color="C0",lw=1.9,zorder=2,
        label="Instantaneous angular-speed command ω_cmd(t)")
    artists["actual"],=ax.plot(
        t,omega,color="C2",lw=2.2,zorder=3,
        label="Actual PFEM angular speed")
    artists["reference"],=ax.plot(
        t,ideal_spin,color="C1",ls="--",lw=1.7,zorder=5,
        marker="o",markevery=markers,markersize=5,
        markerfacecolor="white",markeredgecolor="C1",
        label="Constant-inertia reference (orange)")
    artists["target"]=ax.axhline(
        target,color="C0",ls=":",lw=1.8,zorder=1,
        label="Asymptotic target as t → ∞")
    return artists


def render_spinup_evidence(data: dict[str, np.ndarray], cfg: Physics,
                           folder: Path, *, no_gifs: bool,
                           gif_frames: int, gif_fps: int) -> tuple[list[str], list[str]]:
    """Research figures/GIF from ACTUAL saved states, no PETSc call/interpolation.

    The reference parabola is a hydrostatic steady-state comparison,
    NEVER a prescribed solution, and a time-dependent omega by itself
    does not establish equilibrium.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import matplotlib.animation as animation

    if cfg.spinup_target_spin is None:
        return [], []
    t=np.asarray(data["time"],dtype=float)
    xi=np.asarray(data["xi"],dtype=float)
    h=np.asarray(data["h"],dtype=float)
    u=np.asarray(data["relative_u"],dtype=float)
    omega=np.asarray(data["omega"],dtype=float)
    command=np.asarray(data["spinup_command_omega"],dtype=float)
    ideal_spin=spinup_constant_inertia_reference(t,cfg)
    torque=np.asarray(data["spinup_torque_Nm"],dtype=float)
    rms=np.asarray(data["spinup_profile_rms_current_parabola_m"],dtype=float)
    rms_target=np.asarray(data["spinup_profile_rms_target_parabola_m"],dtype=float)
    work=np.asarray(data["input_work"],dtype=float)
    visc=np.asarray(data["cumulative_viscous_loss"],dtype=float)
    ledger=np.asarray(data["energy_ledger"],dtype=float)
    ref_target=centrifugal_parabola(xi,cfg,cfg.spinup_target_spin)
    ref_current=np.array([centrifugal_parabola(xi,cfg,w) for w in omega])
    if not (h.shape==(len(t),len(xi))
            and u.shape==h.shape and ref_current.shape==h.shape):
        raise ValueError("Spin-up media: incompatible saved shape/time series")
    m_depth=cfg.mean_depth
    # Plot DEFORMATION h - mean_depth in millimetres: the absolute
    # ~1.5-m depth would conceal the centrifugal parabola visually.
    fig,ax=plt.subplots(2,1,figsize=(11,9),constrained_layout=True)
    samples=np.unique([0,len(t)//4,len(t)//2,len(t)-1])
    for i in samples:
        ax[0].plot(xi,1e3*(h[i]-m_depth),
                   label=f"Computed t={t[i]:.3g} s")
    ax[0].plot(xi,1e3*(ref_target-m_depth),ls="--",lw=2,
               label="Theoretical parabola at the final target speed")
    ax[0].set(title="Spin-up: simulated free surface and target",
              ylabel="Free-surface deformation h - h̄ [mm]")
    ax[0].legend(fontsize=8);ax[0].grid(alpha=.3)
    for i in samples[1:]:
        ax[1].plot(xi,1e3*(h[i]-ref_current[i]),
                   label=f"Error at ω(t), t={t[i]:.3g} s")
    ax[1].axhline(0,ls=":",lw=1)
    ax[1].set(xlabel="Tank-fixed coordinate ξ [m]",
              ylabel="h - parabola(actual ω) [mm]",
              title="Deviation from the parabola at the actual angular speed")
    ax[1].legend(fontsize=8);ax[1].grid(alpha=.3)
    first="12_spinup_profiles_and_parabola.png"
    fig.savefig(folder/first,dpi=180);plt.close(fig)

    fig,axs=plt.subplots(3,2,figsize=(14,11),sharex=True,
                         constrained_layout=True)
    plot_spinup_tracking_curves(
        axs[0,0],t,command,ideal_spin,omega,cfg.spinup_target_spin)
    axs[0,0].set(ylabel="Angular speed [rad/s]",title="Spin-up response")
    axs[0,0].legend(fontsize=8)
    axs[0,1].plot(t,torque,label="Applied external torque")
    axs[0,1].set(ylabel="Torque [N m]",title="Torque-driven response (ω not prescribed)")
    axs[0,1].legend(fontsize=8)
    axs[1,0].plot(t,1e3*rms,label="Parabola at ω(t)")
    axs[1,0].plot(t,1e3*rms_target,ls="--",label="Target parabola at final ω")
    axs[1,0].set(ylabel="Free-surface RMS [mm]",title="Approach to equilibrium")
    axs[1,0].legend(fontsize=8)
    axs[1,1].plot(t,np.max(np.abs(u),axis=1),label="max |relative u|")
    axs[1,1].set(ylabel="Speed [m/s]",title="Fluid relaxation")
    axs[1,1].legend(fontsize=8)
    axs[2,0].plot(t,work,label="External work")
    axs[2,0].plot(t,visc,ls="--",label="Cumulative viscous dissipation")
    axs[2,0].set(ylabel="Energy [J]",xlabel="Time [s]",
                 title="Energy exchanges at accepted states")
    axs[2,0].legend(fontsize=8)
    axs[2,1].plot(t,1e3*ledger,label="Energy-ledger defect (trapezoidal)")
    axs[2,1].set(ylabel="Defect [mJ]",xlabel="Time [s]",
                 title="Ledger residual, not the solution error")
    axs[2,1].legend(fontsize=8)
    for ax in axs.ravel():ax.grid(alpha=.3)
    fig.suptitle("Physical checks — torque-driven spin-up from rest",
                 fontsize=14)
    second="13_spinup_physical_dashboard.png"
    fig.savefig(folder/second,dpi=160);plt.close(fig)

    # The discrepancy observed at finite time is a known feature of a
    # finite time-constant torque feedback, NOT automatically a physics
    # or DAE failure. Plot each of the three distinct tracking errors.
    fig,ax=plt.subplots(3,1,figsize=(11,10),sharex=True,
                        constrained_layout=True)
    plot_spinup_tracking_curves(
        ax[0],t,command,ideal_spin,omega,cfg.spinup_target_spin)
    ax[0].set(ylabel="ω [rad/s]",
              title="Command and torque response: three distinct quantities")
    ax[0].legend(fontsize=9)
    ax[1].plot(t,command-omega,
               label="Instantaneous tracking error ω_cmd - ω")
    ax[1].plot(t,cfg.spinup_target_spin-omega,ls="--",
               label="Difference to final target Ω - ω")
    ax[1].set(ylabel="Angular-speed difference [rad/s]",
              title="Lag induced by the chosen time constants")
    ax[1].legend(fontsize=9)
    ax[2].plot(t,omega-ideal_spin,
               label="Coupled model - constant-inertia approximation")
    ax[2].axhline(0,ls=":",lw=1)
    ax[2].set(ylabel="Difference [rad/s]",xlabel="Time [s]",
              title="Actual minus reference: enlarged vertical scale")
    ax[2].legend(fontsize=9)
    for axes in ax: axes.grid(alpha=.3)
    fig.suptitle("The idealized response is NOT an exact solution of the coupled model",
                 fontsize=13)
    tracking_figure="18_spinup_tracking_reference.png"
    fig.savefig(folder/tracking_figure,dpi=160);plt.close(fig)

    # Canonical global angular momentum must account for the angular
    # co-energy term -e_theta. This is a TRAPEZOIDAL diagnostic, not a
    # PETSc stage derivative or a spurious demand for exact conservation.
    ptheta=np.asarray(data["Ptheta"],dtype=float)
    etheta=np.asarray(data["theta_effort"],dtype=float)
    applied=cumtrapz(t,torque-etheta)
    momentum_change=ptheta-ptheta[0]
    momentum_ledger=momentum_change-applied
    fig,ax=plt.subplots(2,1,figsize=(11,8),sharex=True,
                        constrained_layout=True)
    ax[0].plot(t,momentum_change,label="Pθ(t) - Pθ(0), computed")
    ax[0].plot(t,applied,ls="--",
               label="Integral of external torque minus eθ")
    ax[0].set(ylabel="Angular momentum [kg m²/s]",
              title="Canonical rotational equation")
    ax[0].legend(fontsize=9)
    ax[1].plot(t,momentum_ledger,label="Difference at accepted states")
    ax[1].set(xlabel="Time [s]",ylabel="Difference [kg m²/s]",
              title="Time-quadrature defect, not a wall force")
    ax[1].legend(fontsize=9)
    for axes in ax:axes.grid(alpha=.3)
    momentum_figure="17_spinup_angular_momentum_ledger.png"
    fig.savefig(folder/momentum_figure,dpi=160);plt.close(fig)
    files=[first,second,tracking_figure,momentum_figure]
    gifs=[]
    if not no_gifs:
        frames=np.unique(np.linspace(0,len(t)-1,
                       num=min(len(t),gif_frames),dtype=int))
        fig,ax=plt.subplots(figsize=(11,6),constrained_layout=True)
        simulated,=ax.plot(xi,1e3*(h[0]-m_depth),
                           lw=2,label="Simulated free surface")
        instantaneous,=ax.plot(xi,1e3*(ref_current[0]-m_depth),
                               ls="--",label="Equilibrium for ω(t)")
        ax.plot(xi,1e3*(ref_target-m_depth),ls=":",
                label="Target parabola")
        ybounds=np.concatenate([1e3*(h-m_depth).ravel(),
                                1e3*(ref_target-m_depth)])
        low,high=float(np.min(ybounds)),float(np.max(ybounds))
        padding=max(1.,.1*(high-low))
        ax.set(xlim=(xi[0],xi[-1]),ylim=(low-padding,high+padding),
               xlabel="Tank-fixed position ξ [m]",
               ylabel="Free-surface deformation h - h̄ [mm]")
        ax.legend(loc="best",fontsize=9);ax.grid(alpha=.3)
        title=ax.set_title("")
        def update(k):
            simulated.set_ydata(1e3*(h[k]-m_depth))
            instantaneous.set_ydata(1e3*(ref_current[k]-m_depth))
            title.set_text(
                f"t={t[k]:.3g} s  |  ω={omega[k]:.4g} rad/s  |  "
                f"RMS={1e3*rms[k]:.3g} mm")
            return simulated,instantaneous,title
        ani=animation.FuncAnimation(fig,update,frames=frames,
                                     interval=1000/gif_fps,blit=False)
        movie="14_spinup_towards_parabola.gif"
        ani.save(folder/movie,writer=animation.PillowWriter(fps=gif_fps))
        plt.close(fig)
        gifs.append(movie)
    return files,gifs


def render_spinup_form_comparison(direct: dict, resistive: dict,
                                  folder: Path) -> str:
    """Compare two viscosity REALIZATIONS, both with PFEM spatial method."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    a,b=direct["data"],resistive["data"]
    ta,tb=np.asarray(a["time"]),np.asarray(b["time"])
    if not np.array_equal(ta,tb):
        raise ValueError("Spin-up viscous comparison: time grids differ")
    fig,ax=plt.subplots(2,1,figsize=(11,8),sharex=True,
                        constrained_layout=True)
    for rows,label in ((a,"Direct weak viscous term"),
                       (b,"Explicit resistive port")):
        ax[0].plot(ta,1e3*np.asarray(
            rows["spinup_profile_rms_current_parabola_m"]),label=label)
        ax[1].plot(ta,rows["omega"],label=label)
    ax[0].set(ylabel="Free-surface RMS error [mm]",
              title="Two viscous realizations within the same PFEM discretization")
    ax[1].set(xlabel="Time [s]",ylabel="ω [rad/s]")
    for axes in ax:
        axes.legend();axes.grid(alpha=.3)
    name="15_spinup_direct_resistive_port_parity.png"
    fig.savefig(folder/name,dpi=160);plt.close(fig)
    return name


def render_spinup_startup_comparison(reference_dir: Path,
                                     new_dir: Path) -> str:
    """Compare two ALREADY-SOLVED startup schedules, no PETSc rerun.

    Plot their individual saved times, NEVER interpolate mismatched grids.
    Demand identical physics and final time; comparison is of a finite-step
    energy ledger, NOT of error relative to an exact PDE solution.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def load_case(root):
        root=Path(root).resolve()
        report=json.loads((root/"report.json").read_text(encoding="utf-8"))
        if not report.get("status","").startswith("PASS_"):
            raise ValueError(f"Unqualified spin-up archive: {root}")
        viscous=resistive_port_output_folder(root)
        sub=viscous if (viscous/"fields.npz").is_file() else root/"native"
        cfg=Physics(**json.loads((sub/"parameters.json").read_text(encoding="utf-8")))
        if cfg.spinup_target_spin is None:
            raise ValueError("Both startup runs must be flat-rest torque-controlled spin-up")
        with np.load(sub/"fields.npz",allow_pickle=False) as archive:
            data={k:np.asarray(archive[k]).copy() for k in archive.files}
        settings=report.get("configuration",{})
        startup=int(settings.get("bdf_startup_substeps",1))
        if startup not in (1,2,4):
            raise ValueError("Unsupported recorded BDF startup type")
        representation=("resistive_port" if sub.name!="native"
                         else canonical_viscosity_form(
                             settings.get("viscosity_form","direct")))
        return cfg,data,startup,sub,settings,representation,report

    baseline,old,s0,old_sub,settings0,form0,report0=load_case(reference_dir)
    updated,new,s1,new_sub,settings1,form1,report1=load_case(new_dir)
    if form0!=form1:
        raise ValueError("Startup comparison: mismatched viscous representations")
    sha0=report0.get("source",{}).get("sha256")
    sha1=report1.get("source",{}).get("sha256")
    if sha0 is not None and sha1 is not None and sha0!=sha1:
        raise ValueError("Startup comparison: solver sources differ")
    required_same=("scheme","mesh_size","degree_h","degree_u",
                   "quadrature_order","dt","final_time","points",
                   "physics_preset")
    if any(settings0.get(key)!=settings1.get(key) for key in required_same):
        raise ValueError("Startup comparison: mismatched FE/BDF/physics settings")
    if (asdict(baseline)!=asdict(updated)
            or np.asarray(old["xi"]).shape!=np.asarray(new["xi"]).shape
            or not np.array_equal(old["xi"],new["xi"])
            or not np.isclose(old["time"][-1],new["time"][-1],
                              rtol=0,atol=1e-12)):
        raise ValueError("Startup comparison requires identical physics, spatial sampling and final time")
    if s0==s1:
        raise ValueError("Startup comparison requires DIFFERENT actual BDF schedules")
    fig,ax=plt.subplots(2,2,figsize=(14,9),constrained_layout=True)
    for saved,label in ((old,f"BDF2 startup {s0}"),
                        (new,f"BDF2 startup {s1}")):
        t=np.asarray(saved["time"])
        e=1e3*np.asarray(saved["energy_ledger"])
        ax[0,0].plot(t,e,label=label)
        ax[0,1].plot(t,e,label=label)
        ax[1,0].plot(t,1e3*np.asarray(
            saved["spinup_profile_rms_current_parabola_m"]),label=label)
        ax[1,1].plot(t,saved["omega"],label=label)
    ax[0,0].set(title="Cumulative energy-ledger defect (accepted states)",
                ylabel="Trapezoidal ledger [mJ]")
    ax[0,1].set(title="Startup close-up",
                ylabel="Energy-ledger defect [mJ]",
                xlim=(0,min(float(old["time"][-1]),
                            10*float(np.median(np.diff(old["time"]))))))
    ax[1,0].set(title="Deviation from the parabola at ω(t)",
                xlabel="Time [s]",ylabel="RMS [mm]")
    ax[1,1].set(title="Actual angular speed attained",
                xlabel="Time [s]",ylabel="ω [rad/s]")
    for axes in ax.ravel():
        axes.grid(alpha=.3);axes.legend(fontsize=8)
    fig.suptitle("BDF2 startup schedules compared for the SAME physical case",
                 fontsize=14)
    name="16_spinup_bdf2_startup_comparison.png"
    fig.savefig(Path(new_dir)/name,dpi=180);plt.close(fig)
    old_def=float(np.asarray(old["energy_ledger"])[-1])
    new_def=float(np.asarray(new["energy_ledger"])[-1])
    print("SPINUP STARTUP COMPARISON",
          f"reference={s0} new={s1}",
          f"ledger_ref_J={old_def:.12g}",
          f"ledger_new_J={new_def:.12g}",
          f"absolute_reduction_percent={100*(1-abs(new_def)/abs(old_def)):.6g}"
          if old_def!=0 else "absolute_reduction_undefined",flush=True)
    return name


def render_saved_results(directory: Path, *, no_gifs: bool=False,
                         gif_frames: int=48, gif_fps: int=8) -> dict:
    """Render media from numerical archives; never alter solver data/report.

    Idempotent rerendering may overwrite GENERATED images/index/manifest, but
    does not touch fields.npz, native_states.npz, CSV/JSON solver metadata,
    or the underlying GetFEM mesh output.
    """
    directory=Path(directory).resolve()
    if (directory/'time_study.json').is_file():
        render_time_study_report(directory)
        return {'type':'time_study','index':str(directory/'index.html')}
    with (directory/'report.json').open(encoding='utf-8') as handle:
        report=json.load(handle)
    if not report.get('status','').startswith('PASS_'):
        raise ValueError('Refusing to illustrate a failed/incomplete numerical report')
    resistive_folder=resistive_port_output_folder(directory)
    if (resistive_folder/'fields.npz').is_file():
        direct_folder=directory/'direct'
        direct=_saved_case(direct_folder,'direct')
        resistive=_saved_case(resistive_folder,'resistive_port')
        cases=[(direct,direct_folder),(resistive,resistive_folder)]
        case=resistive; partner=direct
    else:
        solo_folder=directory/'native'
        label=canonical_viscosity_form(
            report['configuration'].get('viscosity_form','direct'))
        case=_saved_case(solo_folder,label)
        cases=[(case,solo_folder)];partner=None
    case_figures=[]
    for one,folder in cases:
        cfg=Physics(**json.loads((folder/'parameters.json').read_text(encoding='utf-8')))
        config=json.loads((folder/'run_configuration.json').read_text(encoding='utf-8'))
        plot_report_figures(one['data'],cfg,folder,
                            bool(report['configuration'].get('equilibrium',False)),
                            compute_report_budget(one['data']),_plt())
        for name in ("01_fluid_profiles.png","02_tank_motion.png",
                     "03_energy_and_mass.png"):
            if not (folder/name).is_file():
                raise RuntimeError(f"Missing generated case figure {folder/name}")
            case_figures.append(str((folder/name).relative_to(directory)))
    files,gifs,warnings=generate_media(case,directory,no_gifs=no_gifs,
        gif_frames=gif_frames,gif_fps=gif_fps,compare_partner=partner)
    files=case_figures+files
    if cfg.spinup_target_spin is not None:
        try:
            extra_figs,extra_gifs=render_spinup_evidence(
                case["data"],cfg,directory,no_gifs=no_gifs,
                gif_frames=gif_frames,gif_fps=gif_fps)
            files.extend(extra_figs);gifs.extend(extra_gifs)
            if partner is not None:
                files.append(render_spinup_form_comparison(
                    partner,case,directory))
        except Exception as exc:
            warnings.append("Spin-up numerical evidence media: "+repr(exc))
    # Reuse the original HTML renderer, but do not modify native report.json.
    create_html_overview(directory,report,files,gifs)
    manifest={'status':'PASS_MEDIA_GENERATED' if not warnings else 'PARTIAL_MEDIA',
        'simulation_source_sha256':report.get('source',{}).get('sha256'),
        'figures':files,'gifs':gifs,'warnings':warnings,
        'media_source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (directory/'media_manifest.json').write_text(
        json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
    return manifest


def _plt():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    return plt


def main(argv=None):
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--output-dir',required=True,type=Path,
                    help='Existing native solve or three-level study directory')
    ap.add_argument('--no-gifs',action='store_true')
    ap.add_argument('--gif-frames',type=int,default=48)
    ap.add_argument('--gif-fps',type=int,default=8)
    ap.add_argument('--compare-startup-reference',type=Path,
                    help='Previously qualified BDF2 spin-up output root for comparison, without another native solve')
    ap.add_argument('--analyze-time-study',action='store_true',
                    help='Additional time-study field-error plots and CSV from stored trajectories')
    ap.add_argument('--analyze-mechanical-exchange',action='store_true',
                    help='Additional mechanical-action plots and CSV from stored trajectories')
    args=ap.parse_args(argv)
    if args.gif_frames<2 or args.gif_fps<1:
        ap.error('Invalid GIF frame/fps settings')
    try:
        if args.analyze_time_study:
            return analyze_existing_time_study(args.output_dir)
        if args.analyze_mechanical_exchange:
            return analyze_existing_mechanical_exchange(args.output_dir)
        result=render_saved_results(args.output_dir,no_gifs=args.no_gifs,
                                    gif_frames=args.gif_frames,gif_fps=args.gif_fps)
        if args.compare_startup_reference is not None:
            figure=render_spinup_startup_comparison(
                args.compare_startup_reference,args.output_dir)
            # Update ONLY the media manifest/HTML, never original solver outputs.
            manifest_path=Path(args.output_dir)/'media_manifest.json'
            manifest=json.loads(manifest_path.read_text(encoding='utf-8'))
            if figure not in manifest["figures"]:
                manifest["figures"].append(figure)
            manifest_path.write_text(json.dumps(manifest,indent=2)+'\n',
                                     encoding='utf-8')
            page=Path(args.output_dir)/'index.html'
            body=page.read_text(encoding='utf-8')
            marker='<!-- SPINUP_BDF2_COMPARISON -->'
            if marker not in body:
                body=body.replace('</body>',
                    marker+'<section><h2>BDF2 startup comparison</h2>'
                    +f'<img src="{figure}" alt="Comparison of two BDF2 startup schedules">'
                    +'<p>Energy-ledger defect at accepted states (trapezoidal); '
                    +'no exact solution or internal PETSc stage derivative assumed.</p>'
                    +'</section></body>',1)
                page.write_text(body,encoding='utf-8')
            result["figures"]=manifest["figures"]
        print('MEDIA STATUS:',result['status'] if 'status' in result else result['type'],flush=True)
        return 0 if not result.get('warnings') else 2
    except (ValueError,FileNotFoundError,KeyError) as exc:
        ap.error(str(exc))


if __name__=='__main__':
    raise SystemExit(main())
