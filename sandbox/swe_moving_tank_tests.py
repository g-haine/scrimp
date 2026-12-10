#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Offline and archived-result regression tests for the SCRIMP fluid/tank pilot.

This file does not run PETSc. Use --self-test for analytical and structural
checks and --check-output PATH to validate a previously saved native run.
"""
from __future__ import annotations
import argparse
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from swe_moving_tank_scrimp import *  # Shared physical and native-diagnostic functions
from swe_moving_tank_media import *  # Historical presentational regression fixtures

def self_test() -> None:
    """Pure NumPy checks: mass matrix, Hamiltonian gradient and parabola.

    These tests do NOT claim that the GetFEM/PETSc solver has passed.
    """
    cfg = Physics()
    cfg.validate()
    xi = np.linspace(-cfg.length / 2, cfg.length / 2, 801)
    h_equil = physical_section(xi, cfg, equilibrium=True)
    assert np.min(h_equil) > 0

    # Test 1 -- The centrifugal equilibrium is a parabola and has no
    # tangential pressure gradient (for V=0, u=0 and constant omega).
    area = cfg.width * h_equil
    P, Ptheta = initial_global_momenta(xi, cfg, h_equil)
    zero = np.zeros_like(xi)
    eq = full_energy_and_efforts(xi, area, zero, P, Ptheta, 0.0, cfg)
    defect = np.ptp(eq["e_h"])
    assert defect < 3e-11, defect
    assert abs(eq["omega"] - cfg.initial_spin) < 1e-12
    assert np.max(np.abs(eq["e_u"])) < 1e-12
    print("[OK] Centrifugal parabola: e_h spatially constant; rotation retained")

    # Test 2 -- Nontrivial asymmetric height and nonzero theta,
    # V and omega: two-by-two inertia and momenta must be exact.
    area = cfg.width * (1.3 + .08 * np.sin(2.2 * xi) + .05 * xi)
    q = .13 + .10 * np.cos(1.7 * xi)
    p, ptheta, theta = .33, .71, .31
    res = full_energy_and_efforts(xi, area, q, p, ptheta, theta, cfg)
    assert abs(res["P_check"] - p) < 1e-12
    assert abs(res["Ptheta_check"] - ptheta) < 1e-12
    assert res["D_visc"] >= 0
    print("[OK] Total linear and angular momenta: full coupled inertia")

    # Test 3 -- Explicit finite differences of the reduced Hamiltonian.
    # In the weighted pairing, dH/dq=area*e_u (rather than e_u alone).
    def H(a: np.ndarray, z: np.ndarray, pp: float, pj: float, angle: float) -> float:
        return full_energy_and_efforts(xi, a, z, pp, pj, angle, cfg)["H"]

    rng = np.random.default_rng(20261207)
    da = rng.standard_normal(xi.size) * 0.07
    dq = rng.standard_normal(xi.size) * 0.04
    dP, dJ, dt = .1, -.17, .05
    analytic = (integrate(xi, res["e_h"] * da + area * res["e_u"] * dq)
                + res["V"] * dP + res["omega"] * dJ
                + res["e_theta"] * dt)

    # IMPORTANT NUMERICAL DETAIL:
    # With real water (rho=1000), the full energy is about 1.7e4 J,
    # whereas the directional derivative is only about 1 J.
    # Using eps=2e-6 subtracts two nearly equal ~1.7e4-J values;
    # floating-point cancellation alone can produce ~1e-6 error in
    # the computed derivative.  That is NOT an error in the gradient.
    #
    # Use two larger *central* difference steps.  Their O(eps**2)
    # truncation error is small here, while cancellation is much lower.
    # Checking TWO step sizes is intentional: we do not merely relax
    # the derivative tolerance until a numerical mistake is hidden.
    max_rel = 0.0
    for eps in (1e-3, 2e-3):
        Hplus = H(area + eps * da, q + eps * dq,
                  p + eps * dP, ptheta + eps * dJ, theta + eps * dt)
        Hminus = H(area - eps * da, q - eps * dq,
                   p - eps * dP, ptheta - eps * dJ, theta - eps * dt)
        finite_diff = (Hplus - Hminus) / (2 * eps)
        rel = abs(finite_diff - analytic) / max(1.0, abs(finite_diff))
        assert rel < 2e-8, (eps, rel, finite_diff, analytic)
        max_rel = max(max_rel, rel)
    print("[OK] Hamiltonian gradient at two central-difference steps: "
          f"maximum relative error {max_rel:.2e}")

    # Test 4 -- The static parabola has the required geometric curvature.
    curvature = np.polyfit(xi, h_equil, 2)[0]
    expected = cfg.initial_spin**2 / (2 * cfg.gravity)
    assert abs(curvature - expected) < 1e-12
    print("[OK] Free surface curvature: omega^2/(2 g)")
    print("PASS_OFFLINE_ROTATING_TANK_ANALYTIC_TESTS")


def test_spinup_synthetic_evidence() -> None:
    """Pure/archived-path spin-up contract: control, energy, shape and media."""
    import tempfile
    cfg=Physics(initial_spin=0.,bump_height=0.,spinup_target_spin=.8,
                spinup_ramp_time=.5,spinup_relaxation_time=1.)
    cfg.validate()
    x=np.linspace(-cfg.length/2,cfg.length/2,101)
    t=np.array([0.,5.,50.])
    spin=np.array([0.,.4,cfg.spinup_target_spin])
    parabola=np.array([centrifugal_parabola(x,cfg,w) for w in spin])
    target=centrifugal_parabola(x,cfg,cfg.spinup_target_spin)
    h=np.vstack([np.full_like(x,cfg.mean_depth),
                 cfg.mean_depth+.5*(parabola[1]-cfg.mean_depth),
                 target])
    u=np.zeros_like(h)
    u[1,:]=.001*np.sin(np.pi*(x-x[0])/cfg.length)
    torque=np.array([applied_torque(tt,ww,cfg) for tt,ww in zip(t,spin)])
    power=torque*spin
    visc=np.array([0.,.001,0.])
    work=cumtrapz(t,power)
    loss=cumtrapz(t,visc)
    energy=20000.+work-loss
    rms=np.sqrt(np.trapezoid((h-parabola)**2,x,axis=1)/cfg.length)
    rms_target=np.sqrt(np.trapezoid((h-target)**2,x,axis=1)/cfg.length)
    synthetic={
        "time":t,"xi":x,"h":h,"relative_u":u,"omega":spin,
        "V":np.zeros_like(t),
        "mass":np.full_like(t,cfg.rho*cfg.mean_depth*cfg.length*cfg.width),
        "spinup_command_omega":np.array([commanded_spin(tt,cfg) for tt in t]),
        "spinup_torque_Nm":torque,
        "spinup_profile_rms_current_parabola_m":rms,
        "spinup_profile_rms_target_parabola_m":rms_target,
        "spinup_max_abs_relative_speed_mps":np.max(np.abs(u),axis=1),
        "input_power":power,"viscous_power":visc,
        "input_work":work,"cumulative_viscous_loss":loss,
        "energy":energy,"energy_ledger":energy-energy[0]-work+loss,
        "Ptheta":cumtrapz(t,torque),
        "theta_effort":np.zeros_like(t),
        "wall_u_left":np.zeros_like(t),
        "wall_u_right":np.zeros_like(t),
    }
    assert abs(applied_torque(0.,0.,cfg))<1e-14
    assert applied_torque(0.5,0.,cfg)>0
    assert "om" in torque_macro_expression(cfg)
    assert "exp(-t/" in torque_macro_expression(cfg)
    # This is ONLY a controlled constant-inertia ODE reference, not
    # a fabricated PFEM trajectory or a hard physical acceptance gate.
    checkpoints=np.asarray([0.,.08,2.,5.,8.])
    reference=spinup_constant_inertia_reference(checkpoints,cfg)
    expected=cfg.spinup_target_spin*(
        1.-np.exp(-checkpoints/cfg.spinup_relaxation_time))**2
    np.testing.assert_allclose(reference,expected,rtol=0.,atol=1e-14)
    equal_cfg=Physics(initial_spin=0.,bump_height=0.,
                      spinup_target_spin=.8,spinup_ramp_time=1.,
                      spinup_relaxation_time=1.)
    equal_time_reference=spinup_constant_inertia_reference(checkpoints,equal_cfg)
    np.testing.assert_allclose(
        equal_time_reference,
        .8*(1.-np.exp(-checkpoints)*(1.+checkpoints)),
        rtol=0.,atol=1e-14)
    assert np.isclose(reference[2],.5981160579324071,atol=1e-12)
    assert reference[0]==0.
    assert 0.78<reference[3]<.8
    try:
        spinup_constant_inertia_reference(np.array([-1.]),cfg)
    except ValueError:
        pass
    else:
        raise AssertionError("Reject negative reduced tracking times")
    audit=verify_spinup_fields(synthetic,cfg)
    assert audit["status"]=="PASS_SPINUP_EVIDENCE_INTEGRITY"
    assert audit["equilibrium_status"]=="NEAR_STEADY_PARABOLA"
    assert audit["final_normalized_profile_error"]<1e-10
    corruption=synthetic.copy()
    corruption["input_power"]=power.copy()
    corruption["input_power"][1]+=1.
    try:
        verify_spinup_fields(corruption,cfg)
    except AssertionError as exc:
        assert "external power" in str(exc)
    else:
        raise AssertionError("Reject inconsistent physical torque-power evidence")
    corruption=synthetic.copy()
    corruption["h"]=h.copy()
    corruption["h"][0,0]+=.001
    try:
        verify_spinup_fields(corruption,cfg)
    except AssertionError as exc:
        assert "FLAT" in str(exc)
    else:
        raise AssertionError("Reject nonflat prescribed start")
    transient=synthetic.copy()
    transient["h"]=h.copy()
    transient["h"][-1]=cfg.mean_depth
    transient["spinup_profile_rms_current_parabola_m"]=rms.copy()
    transient["spinup_profile_rms_target_parabola_m"]=rms_target.copy()
    transient["spinup_profile_rms_current_parabola_m"][-1]=np.sqrt(
        np.trapezoid((transient["h"][-1]-parabola[-1])**2,x)/cfg.length)
    transient["spinup_profile_rms_target_parabola_m"][-1]=np.sqrt(
        np.trapezoid((transient["h"][-1]-target)**2,x)/cfg.length)
    not_yet=verify_spinup_fields(transient,cfg)
    assert not_yet["equilibrium_status"]=="NOT_YET_NEAR_STEADY_PARABOLA"
    # Exercise the already-existing media module with actual synthetic
    # arrays; DO NOT generate a hypothetical figure inside the solver.
    with tempfile.TemporaryDirectory() as work:
        folder=Path(work)
        png,gif=render_spinup_evidence(
            synthetic,cfg,folder,no_gifs=False,gif_frames=3,gif_fps=2)
        assert len(png)==4 and len(gif)==1
        # The ideal curve is almost perfectly covered by the native PFEM
        # speed in this case. Regression gate: reference must be ABOVE the
        # real trajectory with visible hollow markers, but never alter data.
        import matplotlib.pyplot as plt
        fig,ax=plt.subplots()
        ideal=spinup_constant_inertia_reference(t,cfg)
        curves=plot_spinup_tracking_curves(
            ax,t,synthetic["spinup_command_omega"],ideal,
            synthetic["omega"],cfg.spinup_target_spin)
        assert curves["reference"].get_zorder()>curves["actual"].get_zorder()
        assert curves["reference"].get_color()=="C1"
        assert curves["actual"].get_color()=="C2"
        assert curves["reference"].get_linestyle()=="--"
        assert curves["reference"].get_markevery() is not None
        assert curves["reference"].get_marker()=="o"
        np.testing.assert_array_equal(curves["reference"].get_ydata(),ideal)
        plt.close(fig)
        for item in png+gif:
            file=folder/item
            assert file.is_file() and file.stat().st_size>1000
        pair=render_spinup_form_comparison({"data":synthetic},
                                            {"data":synthetic},folder)
        assert (folder/pair).stat().st_size>1000

        # Symmetric hydrostatic pressure: each wall carries ~11 kN
        # while their signed difference is ~0. Prior figure mistakenly
        # displayed only that zero net force behind the viscous traces.
        # Test both a distinct magnitude panel and the native GIF path.
        wall_rows=[]
        for ti in [0.,.5,1.]:
            p=11036.25+178.0*ti
            wall_rows.append({
                't':ti,'P_diss_gradient_W':.001*ti,
                'H_native_J':20000.+ti,
                'cumulative_external_work_J':ti,
                'cumulative_dissipation_J':0.,
                'energy_accepted_trap_defect_J':0.,
                'p_hydro_L_N':p,'p_hydro_R_N':p,
                'F_hydro_on_tank_N':0.,
                'Y_weak_sum_N':0.,
                'n_tau_grad_L_N':.6*ti,
                'n_tau_grad_R_N':-.6*ti,
                'P_Y_relative_W':0.,
                'P_visc_grad_relative_W':0.,
                'mass_kg':3000.,
                'q_const_reconstructed_residual_N':0.,
            })
        hydro_fig,hydro_ax=plt.subplots()
        left,right=plot_hydrostatic_wall_magnitudes(
            hydro_ax,np.asarray([row['t'] for row in wall_rows]),
            np.asarray([row['p_hydro_L_N'] for row in wall_rows]),
            np.asarray([row['p_hydro_R_N'] for row in wall_rows]))
        np.testing.assert_array_equal(left.get_ydata(),right.get_ydata())
        assert right.get_zorder()>left.get_zorder()
        assert right.get_color()=="C1" and right.get_marker()=="o"
        assert right.get_markevery() is not None
        assert np.isclose(right.get_ydata()[-1],11.21425)
        plt.close(hydro_fig)
        direct_power=viscous_power_identity_series(wall_rows)
        assert direct_power["compared"]=={}
        assert direct_power["differences_W"]=={}
        assert direct_power["max_abs_errors_W"]=={}
        assert direct_power["relative_max_errors"]=={}
        assert np.isclose(direct_power["reference_power_scale_W"],.001)
        zero_power=viscous_power_identity_series([
            {"t":0., "P_diss_gradient_W":0.}])
        assert zero_power["reference_power_scale_W"]==0.
        assert zero_power["relative_max_errors"]=={}
        wall_files=visualize_wall_and_power(wall_rows,folder,"synthetic")
        assert "06_wall_terms_not_total_force.png" in wall_files
        for wall_file in wall_files:
            assert (folder/wall_file).stat().st_size>1000
        # The four native viscous power formulas are often visually
        # identical. Independently validate SIGNED differences at their
        # true magnitudes (never invent vertical offsets or relative
        # percentages from P(t=0)=0), plus exact-identity behavior.
        port_rows=[]
        for i,row in enumerate(wall_rows):
            r=dict(row)
            p=r["P_diss_gradient_W"]
            r["P_diss_port_W"]=p+(i*1e-10)
            r["P_diss_constitutive_W"]=p-(i*2e-10)
            r["P_diss_weak_gradient_W"]=p+(i*3e-10)
            r["P_er_relative_W"]=0.
            port_rows.append(r)
        identities=viscous_power_identity_series(port_rows)
        assert np.isclose(identities["reference_power_scale_W"],.001)
        np.testing.assert_allclose(
            identities["differences_W"]["P_diss_port_W"],
            np.asarray([0.,1e-10,2e-10]),rtol=0.,atol=1e-19)
        np.testing.assert_allclose(
            identities["differences_W"]["P_diss_constitutive_W"],
            np.asarray([0.,-2e-10,-4e-10]),rtol=0.,atol=1e-19)
        np.testing.assert_allclose(
            identities["differences_W"]["P_diss_weak_gradient_W"],
            np.asarray([0.,3e-10,6e-10]),rtol=0.,atol=1e-19)
        power_figs=visualize_wall_and_power(port_rows,folder,
                                             "resistive_port synthetic")
        assert "04_resistive_port_power.png" in power_figs
        assert (folder/"04_resistive_port_power.png").stat().st_size>1000
        exact=[dict(row,P_diss_port_W=row["P_diss_gradient_W"],
                    P_diss_constitutive_W=row["P_diss_gradient_W"],
                    P_diss_weak_gradient_W=row["P_diss_gradient_W"])
               for row in port_rows]
        assert all(maximum==0. for maximum in
                   viscous_power_identity_series(exact)["max_abs_errors_W"].values())
        try:
            viscous_power_identity_series([
                dict(port_rows[0],P_diss_port_W=float("nan"))])
        except ValueError as exc:
            assert "Nonfinite" in str(exc)
        else:
            raise AssertionError("Reject invalid native dissipative power")
        wall_gif=write_wall_history_gif(
            wall_rows,folder,max_frames=3,fps=2)
        assert (folder/wall_gif).stat().st_size>1000
        corrupted_wall=[dict(row) for row in wall_rows]
        corrupted_wall[1]['F_hydro_on_tank_N']=1.
        try:
            visualize_wall_and_power(corrupted_wall,folder,"synthetic")
        except ValueError as exc:
            assert 'resultant inconsistent' in str(exc)
        else:
            raise AssertionError("Reject inconsistent signed hydrostatic wall force")
        settings={"scheme":"bdf","mesh_size":.1,"degree_h":2,
                  "degree_u":2,"quadrature_order":9,"dt":.002,
                  "final_time":50.,"points":101,"physics_preset":"research"}
        for label,substeps in (("standard",1),("refined",4)):
            case=folder/label
            native=case/"native"
            native.mkdir(parents=True)
            np.savez_compressed(native/"fields.npz",**synthetic)
            (native/"parameters.json").write_text(
                json.dumps(asdict(cfg)),encoding="utf-8")
            (case/"report.json").write_text(
                json.dumps({"status":"PASS_NATIVE_SOLVE_WITH_DIAGNOSTICS",
                            "configuration":dict(settings,
                                                 bdf_startup_substeps=substeps)}),
                encoding="utf-8")
        image=render_spinup_startup_comparison(
            folder/"standard",folder/"refined")
        assert (folder/"refined"/image).stat().st_size>1000
        # A wrong FE layout or time step must NEVER produce a purported
        # controlled BDF comparison.
        wrong=folder/"refined"/"report.json"
        report=json.loads(wrong.read_text(encoding="utf-8"))
        report["configuration"]["dt"]=.01
        wrong.write_text(json.dumps(report),encoding="utf-8")
        try:
            render_spinup_startup_comparison(
                folder/"standard",folder/"refined")
        except ValueError as exc:
            assert "mismatched FE/BDF" in str(exc)
        else:
            raise AssertionError("Reject invalid BDF startup comparison")
    print("[OK] Spin-up torque/work/energy, flat rest, time-constant "
          "tracking reference and limits, reference parabola, "
          "unreached flag and saved-state PNG/GIF")


def unified_self_test():
    """Self-contained, no SCRIMP/PETSc/GetFEM runtime required.

    Tests generic algebra and the important scientific sign conventions.
    They do NOT claim a native solver run has succeeded.
    """
    self_test()  # Original analytic reduced-Hamiltonian and parabola tests.
    cfg=Physics();cfg.validate()
    assert AIRCRAFT_CANDIDATE['nu']<cfg.nu
    aircraft=Physics(**AIRCRAFT_CANDIDATE);aircraft.validate()
    assert abs(aircraft.length*aircraft.width*aircraft.mean_depth*aircraft.rho-640)<1e-12
    x=np.linspace(-1.,1.,801);h=1.5+0.1*x
    f=3*x**2-0.1; e=4*cfg.rho*cfg.nu*h*f
    diss=np.trapezoid(e*f,x)
    assert diss>=0 and np.isclose(diss,np.trapezoid(4*cfg.rho*cfg.nu*h*f**2,x))
    assert np.isclose(np.trapezoid(e*f,x)+np.trapezoid(-e*f,x),0,atol=1e-12)
    assert np.allclose(trap_cumulative(np.array([0.,.5,1.]),np.array([1.,2.,3.])),[0.,.75,2.])
    t=np.arange(5.)*.1;q=np.array([ti**2 for ti in t])
    assert np.isclose(bdf2_first_derivative(q,t,2),2*t[2],atol=1e-12)
    assert np.isclose(bdf2_first_derivative(q,t,4),2*t[4],atol=1e-12)
    # Genuine variable-step BDF2 derivative: native first accepted
    # startup intervals can have a smaller step than the following ones.
    refined_t=np.array([0.,.001,.002,.004,.006])
    parabola=refined_t**2
    for i in range(2,len(refined_t)):
        assert np.isclose(bdf2_first_derivative(parabola,refined_t,i),
                          2*refined_t[i],rtol=0,atol=3e-14)
    # A first accepted-state endpoint chord does NOT reconstruct PETSc's
    # actual hidden startup half-stage derivative.
    assert bdf2_first_derivative(parabola,refined_t,1) == .001
    for bad in ([0.,.001,.001],[0.,.001,float('nan')]):
        try:
            bdf2_first_derivative([1.,2.,3.],np.asarray(bad),2)
        except ValueError:
            pass
        else:
            raise AssertionError('Reject nonpositive/nonfinite BDF history dt')
    # Research option is consumed before PETSc.Options(): no extra
    # option warning; only an explicit first interval uses smaller dt.
    dphs_source=(Path(__file__).resolve().parents[1] /
                 'scrimp/dphs.py').read_text(encoding='utf-8')
    assert "kwargs.pop(\"bdf_startup_substeps\", None)" in dphs_source
    assert "TS.setPostStep(restore_bdf_dt_after_first_interval)" in dphs_source
    assert "ts.setTimeStep(dt_base)" in dphs_source
    assert "TS.setTimeStep(refined_dt)" in dphs_source
    # Four quarter-steps must NOT jump directly to a full dt:
    # use a subsequent two-half-step ramp and retain every accepted
    # endpoint. Adjacent step ratios never exceed 2.
    assert "if startup_substeps == 4 and nsteps == 4:" in dphs_source
    assert "ts.setTimeStep(dt_base / 2)" in dphs_source
    assert "if nsteps == (6 if startup_substeps == 4 else 2):" in dphs_source
    quarter=.002/4
    startup_steps=np.array([quarter]*4 + [2*quarter]*2 +
                           [4*quarter]*18)
    assert np.isclose(sum(startup_steps),.04,rtol=0,atol=2e-15)
    assert max(startup_steps[1:]/startup_steps[:-1])<=2.
    assert len(startup_steps)+1 == 25
    assert "bdf_startup_substeps=args.bdf_startup_substeps" in (
        Path(__file__).with_name('swe_moving_tank_scrimp.py')
        ).read_text(encoding='utf-8')
    print('[OK] Refined BDF2 first-interval wiring and variable-step exact quadratic derivative')
    print('[OK] Nonnegative dissipative constitutive law and signed exchange')
    print('[OK] Actual-aircraft proposed parameter validation; 640-kg nominal fill')
    # Native FE product quadrature is independently tested on polynomial
    # factors using the same API as GetFEM's compute_interpolate_on.
    class _PolynomialGF:
        @staticmethod
        def compute_interpolate_on(fem,coeff,pts):
            return np.polynomial.polynomial.polyval(pts[0],np.asarray(coeff))
    polyquad=integrated_fe_product(_PolynomialGF(),
        ((object(),[0,0,1]),(object(),[0,0,1])),[0,.25,.7,1.],nquad=8)
    assert np.isclose(polyquad,0.2,rtol=0,atol=2e-15),polyquad
    # The algebraic energy gradient must use the section-weighted pairing;
    # this synthetic integral checks the degree-6 product explicitly.
    alpha_q_rate=integrated_fe_product(_PolynomialGF(),
        ((object(),[1,2]),(object(),[0,1]),(object(),[1,0,1])),
        [0,.5,1.],nquad=8)
    # (1+2x)*x*(1+x^2)=x+2x^2+x^3+2x^4.
    assert np.isclose(alpha_q_rate,.5+2/3+1/4+2/5,atol=2e-15)
    # Regression against the actual v0.4 diagnostic defect: the current
    # effort must be selected by the SAME time index as the BDF rate,
    # never inherited from the final iteration of the state-export loop.
    fake_history=[{'e_h':np.array([1.,2.]),'e_u':np.array([4.])},
                  {'e_h':np.array([7.,8.]),'e_u':np.array([5.])},
                  {'e_h':np.array([11.,12.]),'e_u':np.array([6.])}]
    eh1,eu1=saved_efforts_for_power(fake_history,1)
    assert np.array_equal(eh1,[7.,8.]) and np.array_equal(eu1,[5.])
    assert not np.array_equal(eh1,fake_history[-1]['e_h'])
    try:
        saved_efforts_for_power(fake_history,3)
    except IndexError:
        pass
    else:
        raise AssertionError('Power audit must reject missing saved-state index')
    # Guard the ACTUAL native call site as well as the history accessor.
    # The first v0.5 release passed the accessor test but still called
    # integrated_alpha_eh_x(..., e, ...) with an UNDEFINED name. Checking
    # the caller's bytecode detects that regression before a PETSc solve.
    import ast
    import inspect
    import textwrap
    native_tree = ast.parse(textwrap.dedent(inspect.getsource(native_energy_and_walls)))
    gradient_calls = [node for node in ast.walk(native_tree)
                      if isinstance(node, ast.Call)
                      and isinstance(node.func, ast.Name)
                      and node.func.id == 'integrated_alpha_eh_x']
    assert len(gradient_calls) == 1, 'Expected one native e_h-gradient diagnostic call'
    argument = gradient_calls[0].args[4]
    assert isinstance(argument, ast.Name) and argument.id == 'eh_now', (
        'The e_h gradient MUST use time-matched e_h from saved_efforts_for_power'
    )
    assert 'e' not in native_energy_and_walls.__code__.co_names, (
        'Undefined bare e in native_energy_and_walls (previous v0.5 NameError)'
    )
    print('[OK] Regression: BDF power uses time-matched FE Hamiltonian efforts')
    print('[OK] Regression: native wall-gradient call uses indexed e_h, not undefined e')
    print('[OK] Trapezoidal work and exact quadratic BDF candidate derivative')
    print('[OK] Native FE pairing Gauss quadrature on polynomial products')
    # The native volume operator is stateful by design, but must be
    # assembled against the current GetFEM model state at EVERY call.
    class _TestGetFEMModel:
        def __init__(self):
            self.values={name: np.array([float(i+1)]) for i, name in
                         enumerate(('alpha_h','alpha_u','P','D','Ptheta',
                                    'theta','e_h','e_u'))}
            self.active=2.0
        def variable(self, name):
            return self.values[name]
    class _TestGetFEM:
        @staticmethod
        def asm(mode, im, rank, expr, region, model):
            assert (mode, im, rank, expr, region)==(
                'generic','mock-im',0,'test-energy',1)
            return np.array([model.active])
    fake_model=_TestGetFEMModel()
    snap=native_fe_state_snapshot(fake_model)
    assert tuple(snap)==('alpha_h','alpha_u','P','D','Ptheta','theta',
                         'e_h','e_u')
    fake_model.values['e_h'][0]=99.0
    assert snap['e_h'][0]==7.0, 'Co-state snapshot must not alias the live FE storage'
    assert native_current_volume(_TestGetFEM,'mock-im',fake_model,'test-energy')==2.0
    fake_model.active=3.0
    assert native_current_volume(_TestGetFEM,'mock-im',fake_model,'test-energy')==3.0
    print('[OK] Native FE state snapshots are copied; GetFEM volume sees the active state')
    # New spatial weak-moment quadrature: for x in [0,L], centred xi=x-L/2.
    # On a symmetric interval, int xi*(a + b*xi) dxi = b*L**3/12.
    # The quadratic coefficient product is obtained from the SAME GetFEM
    # interpolation abstraction used in production, not sample-grid traps.
    L=2.0
    cm=integrated_fe_product(_PolynomialGF(),((object(),[1.,2.]),),
        [0.,.31,.84,1.25,2.],coordinate_power=1,coordinate_center=L/2)
    assert np.isclose(cm,4./3.,atol=2e-15),cm
    try:
        integrated_fe_product(_PolynomialGF(),((object(),[1.]),),
            [0.,1.],coordinate_power=2)
    except ValueError:
        pass
    else: raise AssertionError('Reject unsupported nonlinear test weights')
    # Independent sign test for a NONTRIVIAL weak residual with Y_L != Y_R.
    # phi=xi evaluates (-L/2)Y_L+(L/2)Y_R, while phi=1 sees Y_L+Y_R.
    # For L=2, choosing qdot_xi=3, e_h_xi=-2, resistive=4,
    # Y_L=1 and Y_R=4 gives bulk=5, boundary=3 -> residual=2 N*m.
    lin=weak_longitudinal_moment_balance(3.,-2.,4.,1.,4.,
        length=2.,test='linear')
    assert lin['bulk']==5. and lin['wall']==3. and lin['residual']==2.
    cons=weak_longitudinal_moment_balance(3.,-2.,100.,1.,4.,
        length=2.,test='constant')
    assert cons['bulk']==1. and cons['wall']==5. and cons['residual']==-4.
    for corrupted in (float('nan'),float('inf')):
        try: weak_longitudinal_moment_balance(1.,1.,1.,corrupted,0.,
                                               length=2.,test='linear')
        except ValueError: pass
        else: raise AssertionError('Reject invalid wall moment')
    assert len(visualize_weak_momentum_tests.__code__.co_varnames)>0
    print('[OK] Two signed weak CG momentum tests phi=1, xi: native FE quadrature, stress sign, wall moment')
    # The historic word "pfem" is solely an input/archival alias.
    assert canonical_viscosity_form('direct')=='direct'
    assert canonical_viscosity_form('resistive_port')=='resistive_port'
    assert canonical_viscosity_form('pfem')=='resistive_port'
    try:
        canonical_viscosity_form('unrecognized')
    except ValueError:
        pass
    else:
        raise AssertionError('Reject unsupported viscous representations')
    # Existing recorded pfem/ directories must remain readable. New
    # runs write resistive_port/, and an ambiguous mix fails closed.
    import tempfile
    with tempfile.TemporaryDirectory() as temporary_root:
        archive_root=Path(temporary_root)
        old=archive_root/'pfem'
        new=archive_root/'resistive_port'
        old.mkdir()
        assert resistive_port_output_folder(archive_root)==old
        old.rename(new)
        assert resistive_port_output_folder(archive_root)==new
        old.mkdir()
        try:
            resistive_port_output_folder(archive_root)
        except ValueError:
            pass
        else:
            raise AssertionError('Reject ambiguous dual-format archives')
    print('[OK] PFEM terminology: canonical direct/resistive_port and historical archive compatibility')
    # Temporal study plan tests do not invoke the native solver.
    grid=temporal_study_steps(.04,.002)
    assert [n for _,_,n in grid]==[20,40,80]
    assert np.allclose([dt for _,dt,_ in grid],[.002,.001,.0005])
    try:
        temporal_study_steps(.041,.002)
    except ValueError:
        pass
    else:
        raise AssertionError('Reject non-common final times in temporal campaign')
    sample=[{'formulation':k,'dt_s':dt,
             'final_energy_accepted_trap_defect_J':dt}
            for k in ('direct','resistive_port')
            for dt in (.002,.001,.0005)]
    assert all(abs(entry['ledger_halving_slope_observed_not_exact_order']-1)<1e-12
               for entry in temporal_study_orders(sample))
    # Simple quadratic data nested 3:5 time steps, scalar absolute error.
    # A previous bug compared mismatched saved times and could report bogus
    # temporal orders even when each native solve was independently valid.
    t0=np.array([0.,.5,1.]);t1=np.linspace(0,1,5)
    x=np.array([-1.,0.,1.])
    a={'time':t0,'xi':x,'D':np.array([0.,.5,1.])}
    b={'time':t1,'xi':x,'D':np.array([0.,.25,.5,.75,1.01])}
    end,_=time_study_field_pair_error(a,b,'D')
    assert np.isclose(end,.01)
    b['time'][2]+=.0001
    try: time_study_field_pair_error(a,b,'D')
    except ValueError: pass
    else: raise AssertionError('Reject nonnested saved time grids')
    # Mechanical bookkeeping: test a synthetic exact quadratic motion on
    # uniform nodes, with independently consistent FE/canonical water moments.
    # Neither a physical wall stress closure nor a GetFEM native run is claimed.
    tc=np.linspace(0.,.04,5); tiny=Physics(force_amplitude=0.,torque_amplitude=0.)
    Vc=.03+tc*tc; oc=.2-.04*tc*tc; theta_c=.2*tc
    mc=3000*np.ones_like(tc)
    Jf=100*np.ones_like(tc); Ic=4000*np.ones_like(tc)
    xmom=mc*Vc; Lmom=Ic*oc
    fake={'time':tc,'V':Vc,'omega':oc,'theta':theta_c,
          'P':tiny.tank_mass*Vc+xmom,
          'Ptheta':tiny.tank_inertia*oc+Lmom,
          'theta_effort':np.zeros_like(tc),
          'mass':mc,'fluid_first_moment':np.zeros_like(tc),
          'fluid_yaw_inertia':Jf,
          'fluid_relative_momentum':(xmom-mc*Vc)/np.cos(theta_c)}
    # Adjust the physical moment so that I_f omega is the exact fluid
    # angular momentum. No hidden hand-tuned action/reaction cancellation.
    fake['fluid_yaw_inertia']=Ic*np.ones_like(tc)
    walls=[{'t':str(tt),'p_hydro_L_N':'1','p_hydro_R_N':'2',
            'tau_grad_L_N':'0','tau_grad_R_N':'0',
            'Y_weak_sum_N':'0'} for tt in tc]
    try:
        mechanical_exchange_from_saved_native(fake,walls,tiny)
    except ValueError as exc:
        # Synthetic fluid momentum does NOT obey the true dynamic global
        # equations with zero forcing; the gate must detect that mismatch.
        assert 'bookkeeping failed' in str(exc),str(exc)
    else:
        raise AssertionError('Reject synthetic momentum that violates external force/torque balances')
    # A true static closed case has independent zero total P-dot and
    # vanishing canonical e_theta; both shell balance gates must PASS.
    fake['V']=np.full_like(tc,.03)
    fake['omega']=np.full_like(tc,.2)
    fake['P']=tiny.tank_mass*fake['V']+mc*fake['V']
    fake['Ptheta']=tiny.tank_inertia*fake['omega']+Ic*fake['omega']
    series,physical=mechanical_exchange_from_saved_native(fake,walls,tiny)
    assert len(series)==5 and physical['max_BDF2_action_reaction_force_closure_N']<1e-9
    assert physical['max_BDF2_action_reaction_torque_closure_Nm']<1e-9
    walls[2]['t']='0.012'
    try: mechanical_exchange_from_saved_native(fake,walls,tiny)
    except ValueError as exc: assert 'time-aligned' in str(exc)
    else: raise AssertionError('Reject mismatched saved-state FE wall traces')
    print('[OK] Mechanical actions: FE momentum reconstruction, BDF2 closure, and time alignment')
    # Presentation-only regression: the P1-A HTML extraction must not
    # change markup bytes, escaping, title ordering or filenames.
    # Deliberately use characters needing HTML escaping in the fixture.
    import tempfile
    with tempfile.TemporaryDirectory() as html_temp:
        html_folder = Path(html_temp)
        create_html_overview(
            html_folder,
            {'status': 'PASS<&>',
             'scientific_limitations': ['A<B & C', 'Unqualified wall force']},
            ['01_fluid_profiles.png', '11_weak_momentum_constant_and_linear.png'],
            ['03_wall_contributions_native.gif'],
        )
        html_bytes = (html_folder / 'index.html').read_bytes()
        page=html_bytes.decode('utf-8')
        assert '<title>SCRIMP tank: mixed pH PFEM' in page
        assert 'direct weak viscous term versus an explicit resistive port' in page
        assert 'A&lt;B &amp; C' in page and 'PASS&lt;&amp;&gt;' in page
        assert '<code>resistive_port/</code>' in page
        assert page.index('01_fluid_profiles.png') < page.index(
            '11_weak_momentum_constant_and_linear.png')
        assert page.index('11_weak_momentum_constant_and_linear.png') < page.index(
            '03_wall_contributions_native.gif')
        assert 'Direct/PFEM' not in page, 'Obsolete representation label returned'
    # Preserve English-language research presentation across plot types,
    # animation captions, and HTML reports without requiring Matplotlib.
    assert '<html lang="en">' in page
    media_source=(Path(__file__).with_name('swe_moving_tank_media.py')
                  .read_text(encoding='utf-8'))
    expected_english_labels=(
        'Left wall: hydrostatic pressure magnitude',
        'Signed differences from the gradient evaluation (no visual offsets)',
        'Spin-up: simulated free surface and target',
        'Tank-fixed coordinate ξ [m]',
        'Applied external torque',
        'Torque-driven response (ω not prescribed)',
        'Time-quadrature defect, not a wall force',
        'BDF2 startup schedules compared for the SAME physical case',
        'BDF2 startup comparison',
    )
    for label in expected_english_labels:
        assert label in media_source, f'English research label missing: {label}'
    print('[OK] English labels preserved in figures, animations, and HTML')
    # Media regression: CSV has the startup weak-moment field as an
    # empty value (None), whereas live solver dictionaries omit the key.
    # Neither representation must plot t=0 as the first BDF diagnostic.
    weak_rows=[{'t':0.0,'q_linear_BDF_weak_residual_Nm':None},
               {'t':0.002,'q_linear_BDF_weak_residual_Nm':1e-10},
               {'t':0.004,'q_linear_BDF_weak_residual_Nm':-2e-12}]
    assert [r['t'] for r in available_weak_momentum_rows(weak_rows)]==[0.002,0.004]
    old_style=[{'t':0.0}]+weak_rows[1:]
    assert [r['t'] for r in available_weak_momentum_rows(old_style)]==[0.002,0.004]
    print('[OK] Weak diagnostic figures exclude unavailable startup BDF rows after CSV reload')
    print('[OK] Existing-output sampled field comparison uses exactly shared time nodes')
    print('[OK] 3-level BDF study planning and observed-halving calculation')
    test_spinup_synthetic_evidence()
    print('PASS_UNIFIED_OFFLINE_SELF_TESTS (NOT native GetFEM/PETSc)')


def verify_spinup_fields(data: dict[str, np.ndarray], cfg: Physics) -> dict:
    """Independent saved-state verification; NOT a PETSc solve or convergence proof.

    Fail on inconsistent physical/archived observations. A trajectory
    that has NOT YET equilibrated remains valid and is reported as such.
    The theoretical parabola is never fitted to the simulated profile.
    """
    if cfg.spinup_target_spin is None:
        raise ValueError("Spin-up verification requires an active spin-up preset")
    cfg.validate()
    needed=("time","xi","h","relative_u","omega","V","mass",
            "spinup_command_omega","spinup_torque_Nm",
            "spinup_profile_rms_current_parabola_m",
            "spinup_profile_rms_target_parabola_m",
            "spinup_max_abs_relative_speed_mps",
            "viscous_power","input_power","input_work",
            "cumulative_viscous_loss","energy","energy_ledger",
            "Ptheta","theta_effort","wall_u_left","wall_u_right")
    missing=[key for key in needed if key not in data]
    if missing:
        raise AssertionError(f"Missing spin-up evidence fields: {missing}")
    arrays={name:np.asarray(data[name],dtype=float) for name in needed}
    t,xi=arrays["time"],arrays["xi"]
    h,u=arrays["h"],arrays["relative_u"]
    if (t.ndim!=1 or xi.ndim!=1 or t.size<2 or xi.size<7
            or h.shape!=(t.size,xi.size) or u.shape!=h.shape
            or not np.all(np.diff(t)>0) or not np.all(np.diff(xi)>0)
            or abs(t[0])>1e-12
            or abs(xi[0]+cfg.length/2)>1e-10
            or abs(xi[-1]-cfg.length/2)>1e-10):
        raise AssertionError("Invalid spin-up native sampling grid/time histories")
    for key,arr in arrays.items():
        expected=(t.size,xi.size) if key in ("h","relative_u") else (
            (xi.size,) if key=="xi" else (t.size,))
        if arr.shape!=expected or not np.isfinite(arr).all():
            raise AssertionError(f"Invalid shape/nonfinite spin-up field {key}: {arr.shape}")
    if np.min(h)<=0:
        raise AssertionError("Spin-up liquid depth is nonpositive")
    if (np.max(np.abs(h[0]-cfg.mean_depth))>1e-8
            or np.max(np.abs(u[0]))>1e-8
            or abs(arrays["omega"][0])>1e-9
            or abs(arrays["V"][0])>1e-9):
        raise AssertionError("Spin-up must really start FLAT and at rest")
    reference=np.array([
        centrifugal_parabola(xi,cfg,w) for w in arrays["omega"]])
    target=centrifugal_parabola(xi,cfg,cfg.spinup_target_spin)
    actual_rms=np.sqrt(np.trapezoid((h-reference)**2,xi,axis=1)/cfg.length)
    target_rms=np.sqrt(np.trapezoid((h-target[None,:])**2,xi,axis=1)/cfg.length)
    speed_max=np.max(np.abs(u),axis=1)
    def assert_match(label,stored,computed,rtol=1e-9,atol=1e-10):
        if not np.allclose(stored,computed,rtol=rtol,atol=atol):
            deviation=float(np.max(np.abs(stored-computed)))
            raise AssertionError(
                f"Spin-up {label} inconsistent with saved original data: "
                f"max_abs={deviation:.8g}")
    assert_match("current parabola RMS",arrays["spinup_profile_rms_current_parabola_m"],actual_rms)
    assert_match("target parabola RMS",arrays["spinup_profile_rms_target_parabola_m"],target_rms)
    assert_match("relative speed max",arrays["spinup_max_abs_relative_speed_mps"],speed_max)
    command=np.array([commanded_spin(ti,cfg) for ti in t])
    torque=np.array([applied_torque(ti,wi,cfg)
                     for ti,wi in zip(t,arrays["omega"])])
    assert_match("angular-speed command",arrays["spinup_command_omega"],command)
    assert_match("physical external torque",arrays["spinup_torque_Nm"],torque)
    assert_match("external power T*omega",arrays["input_power"],
                 torque*arrays["omega"],rtol=1e-10,atol=1e-8)
    work=cumtrapz(t,arrays["input_power"])
    loss=cumtrapz(t,arrays["viscous_power"])
    ledger=(arrays["energy"]-arrays["energy"][0]-work+loss)
    assert_match("external work quadrature",arrays["input_work"],
                 work,rtol=1e-10,atol=1e-8)
    assert_match("dissipation quadrature",arrays["cumulative_viscous_loss"],
                 loss,rtol=1e-10,atol=1e-8)
    assert_match("energy ledger",arrays["energy_ledger"],
                 ledger,rtol=1e-8,atol=1e-8)
    mass=arrays["mass"]
    expected_initial_mass=cfg.rho*cfg.width*cfg.length*cfg.mean_depth
    if abs(mass[0]-expected_initial_mass)>1e-8*expected_initial_mass:
        raise AssertionError("Native initial water mass does not match the flat tank")
    # Canonical angular momentum equation:
    # Ptheta_dot = M_applied - e_theta. The trapezoidal mismatch below
    # is an observed time-discretization ledger, NOT an exact TS stage test.
    angular_momentum_ledger=(
        arrays["Ptheta"]-arrays["Ptheta"][0]
        -cumtrapz(t,torque-arrays["theta_effort"]))
    mass_drift=float(np.max(np.abs(mass-mass[0]))/max(1.,abs(mass[0])))
    wall_slip=float(max(np.max(np.abs(arrays["wall_u_left"])),
                        np.max(np.abs(arrays["wall_u_right"]))))
    if mass_drift>1e-8 or wall_slip>1e-8:
        raise AssertionError(
            f"Spin-up physical constraints failed: mass_rel={mass_drift}, "
            f"wall_slip={wall_slip}")
    if np.min(arrays["viscous_power"]) < -1e-9:
        raise AssertionError("Negative viscous dissipation violates passivity")
    # These are explicit diagnostic criteria, NOT conditions for a numerical
    # run to have PASS status; reaching steady equilibrium may take much longer.
    target_amp=float(np.sqrt(np.trapezoid(
        (target-cfg.mean_depth)**2,xi)/cfg.length))
    if target_amp<1e-15:
        raise AssertionError("Degenerate target curvature")
    rel_spin=float(abs(arrays["omega"][-1]-cfg.spinup_target_spin)/
                   cfg.spinup_target_spin)
    rel_shape=float(actual_rms[-1]/target_amp)
    rel_target_shape=float(target_rms[-1]/target_amp)
    rel_velocity=float(speed_max[-1]/
                       (cfg.spinup_target_spin*cfg.length/2))
    reached=bool(rel_spin<=0.01 and rel_shape<=0.05 and
                 rel_target_shape<=0.05 and rel_velocity<=0.01)
    return {
        "status":"PASS_SPINUP_EVIDENCE_INTEGRITY",
        "equilibrium_status":("NEAR_STEADY_PARABOLA" if reached
                              else "NOT_YET_NEAR_STEADY_PARABOLA"),
        "equilibrium_is_heuristic":True,
        "max_relative_mass_drift":mass_drift,
        "max_wall_relative_speed_mps":wall_slip,
        "final_omega_radps":float(arrays["omega"][-1]),
        "target_omega_radps":float(cfg.spinup_target_spin),
        "final_command_omega_radps":float(command[-1]),
        "final_profile_rms_current_parabola_m":float(actual_rms[-1]),
        "final_profile_rms_target_parabola_m":float(target_rms[-1]),
        "target_parabola_rms_amplitude_m":target_amp,
        "final_normalized_profile_error":rel_shape,
        "final_normalized_target_profile_error":rel_target_shape,
        "final_normalized_omega_error":rel_spin,
        "final_normalized_relative_velocity":rel_velocity,
        "total_external_work_J":float(work[-1]),
        "total_viscous_loss_J":float(loss[-1]),
        "final_accepted_node_energy_ledger_defect_J":float(ledger[-1]),
        "final_angular_momentum_trapezoid_ledger_defect_kg_m2_s":float(
            angular_momentum_ledger[-1]),
        "max_abs_angular_momentum_trapezoid_ledger_defect_kg_m2_s":float(
            np.max(np.abs(angular_momentum_ledger))),
        "profile_norm_type":"sampled xi trapezoidal RMS; not FE-native",
        "energy_ledger_type":"accepted-node trapezoidal; not PETSc TS stage",
    }


def check_saved_output(directory: Path, *, require_native_states: bool=True) -> None:
    """Check saved solver evidence without initializing SCRIMP/GetFEM/PETSc."""
    directory=Path(directory)
    report=json.loads((directory/'report.json').read_text(encoding='utf-8'))
    if not report['status'].startswith('PASS_'):
        raise AssertionError('Numerical run not reported PASS: '+report['status'])
    resistive_dir=resistive_port_output_folder(directory)
    locations=([directory/'direct',resistive_dir]
               if resistive_dir.is_dir() else [directory/'native'])
    for sub in locations:
        with np.load(sub/'fields.npz',allow_pickle=False) as archive:
            t=np.asarray(archive['time']);h=np.asarray(archive['h']);u=np.asarray(archive['relative_u'])
            assert np.all(np.isfinite(t)) and np.all(np.diff(t)>0)
            assert h.shape==u.shape and h.shape[0]==len(t) and h.min()>0
            assert 'energy' in archive and 'mass' in archive
        path=sub/'native_states.npz'
        if require_native_states:
            with np.load(path,allow_pickle=False) as state:
                saved=np.asarray(state['time']);z=np.asarray(state['z'])
                assert np.array_equal(t,saved), 'FE coefficient times must equal sampled times'
                assert z.shape[0]==len(t) and z.ndim==2 and z.shape[1]>0
                assert np.isfinite(z).all(), 'Non-finite FE state coefficients'
        if (sub/'wall_energy_native.csv').exists():
            with (sub/'wall_energy_native.csv').open(newline='',encoding='utf-8') as file:
                wall=list(csv.DictReader(file))
            assert len(wall)==len(t), 'Missing saved GetFEM wall diagnostic rows'
            assert all(abs(float(item['t'])-tt)<1e-12 for item,tt in zip(wall,t))
        cfg=Physics(**json.loads((sub/'parameters.json').read_text(encoding='utf-8')))
        if cfg.spinup_target_spin is not None:
            with np.load(sub/'fields.npz',allow_pickle=False) as archive:
                observations={name:np.asarray(archive[name]).copy()
                              for name in archive.files}
            audit=verify_spinup_fields(observations,cfg)
            print("SPINUP EVIDENCE:",sub,
                  "integrity="+audit["status"],
                  "equilibrium="+audit["equilibrium_status"],
                  "omega="+f'{audit["final_omega_radps"]:.6g}',
                  "RMS_m="+f'{audit["final_profile_rms_current_parabola_m"]:.6g}',
                  "relative_u="+f'{audit["final_normalized_relative_velocity"]:.6g}',
                  flush=True)
    print('PASS_SAVED_NATIVE_SOLUTIONS',str(directory),'cases=',len(locations))


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--self-test',action='store_true',help='Run solver-free analytical/regression suite')
    p.add_argument('--check-output',type=Path,help='Validate a saved solver output directory')
    p.add_argument('--legacy',action='store_true',
                   help='Allow historical results without native_states.npz')
    args=p.parse_args(argv)
    if not args.self_test and args.check_output is None:
        p.error('Choose --self-test and/or --check-output')
    if args.self_test:unified_self_test()
    if args.check_output is not None:
        check_saved_output(args.check_output,require_native_states=not args.legacy)
    return 0


if __name__=='__main__':
    raise SystemExit(main())
