#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""熱力學第二定律平衡指標與傳遞梯度模擬器（S 與 G 雙系統）：守恆、梯度平方與平衡判據驗收測試。"""

from __future__ import annotations

import unittest

from core_thermo import (
    ChamberConfig,
    IsobaricBathPistonModel,
    IsobaricPistonConfig,
    IsolatedTwoChamberModel,
    R_GAS,
    cv_mol,
    v_rms_m_per_s,
)


class TestIsolatedHeatConduction(unittest.TestCase):
    def test_energy_conservation_kinetic_theory_and_temp_gradient_squared_sgen(self) -> None:
        # 驗證正反兩種溫差方向：(T1 - T2)^2 使熵產生率 S_gen_dot 恆正且完全對稱！
        cfg_lr = ChamberConfig(n1_mol=1.0, n2_mol=1.0, T1_init=600.0, T2_init=240.0, k_T=3.0)
        cfg_rl = ChamberConfig(n1_mol=1.0, n2_mol=1.0, T1_init=240.0, T2_init=600.0, k_T=3.0)
        m_lr = IsolatedTwoChamberModel(cfg_lr)
        m_rl = IsolatedTwoChamberModel(cfg_rl)

        self.assertAlmostEqual(
            float(m_lr.s_gen_dot_W_per_K(600.0, 240.0)),
            float(m_rl.s_gen_dot_W_per_K(240.0, 600.0)),
            places=10,
        )
        self.assertGreater(float(v_rms_m_per_s(600.0)), float(v_rms_m_per_s(240.0)))

        T1, T2 = cfg_lr.T1_init, cfg_lr.T2_init
        cv = cv_mol(cfg_lr.gas_kind)
        U0 = cv * (cfg_lr.n1_mol * T1 + cfg_lr.n2_mol * T2)
        last_dS = 0.0
        dt = 0.04
        steps = int(m_lr.time_scales()["t_end"] / dt) + 3
        for _ in range(steps):
            sgen_mid = float(m_lr.s_gen_dot_W_per_K(T1, T2))
            self.assertGreaterEqual(sgen_mid, 0.0)
            T1, T2 = m_lr.step_ode(T1, T2, dt)
            self.assertAlmostEqual(cv * (cfg_lr.n1_mol * T1 + cfg_lr.n2_mol * T2), U0, places=7)
            ev = m_lr.evaluate(T1, T2)
            self.assertGreaterEqual(float(ev["dS_sys"]) + 1e-9, last_dS)
            last_dS = float(ev["dS_sys"])

        ev_end = m_lr.evaluate(T1, T2)
        self.assertTrue(bool(ev_end["is_equilibrated"]))
        self.assertAlmostEqual(T1, 420.0, delta=0.5)
        self.assertAlmostEqual(T2, 420.0, delta=0.5)
        self.assertAlmostEqual(float(ev_end["v1"]), float(ev_end["v2"]), delta=0.5)
        # 誤套定溫定壓吉布斯判據在孤立導熱下反而為負值
        self.assertLess(float(ev_end["misused_val"]), -2.0)


class TestIsobaricMomentumPiston(unittest.TestCase):
    def test_velocity_gradient_squared_dissipation_and_same_gibbs_valley(self) -> None:
        target_Veq = 1.0 * R_GAS * 500.0 / 200.0
        for zeta in (0.18, 0.38, 1.45):
            cfg = IsobaricPistonConfig(n_mol=1.0, T_bath=500.0, P_ext_kpa=200.0, damping_ratio=zeta)
            m = IsobaricBathPistonModel(cfg)
            V, vp = m.V_eq * 0.45, 0.0
            V_start = V
            last_psi = m.total_availability_J(V, vp)

            dt = 0.04
            steps = int(m.time_scales()["t_end"] / dt) + 3
            for _ in range(steps):
                self.assertGreaterEqual(float(m.s_gen_dot_W_per_K(vp)), 0.0)
                V, vp = m.step_ode(V, vp, dt)
                now_psi = m.total_availability_J(V, vp)
                self.assertLessEqual(now_psi, last_psi + 1e-4)
                last_psi = now_psi

            ev = m.evaluate(V, vp, V_start)
            self.assertTrue(bool(ev["is_equilibrated"]), msg=f"zeta={zeta} 未在視窗內達平衡")
            self.assertAlmostEqual(V, target_Veq, delta=0.25)

    def test_dual_path_trajectories_converge_to_same_limit(self) -> None:
        iso_a = IsolatedTwoChamberModel(ChamberConfig(k_T=3.0))
        iso_b = IsolatedTwoChamberModel(ChamberConfig(k_T=9.0))
        t_iso = iso_a.time_scales()["t_end"]
        self.assertAlmostEqual(
            float(iso_a.simulate_trajectory(t_end=t_iso)["dS"][-1]),
            float(iso_b.simulate_trajectory(t_end=t_iso)["dS"][-1]),
            delta=0.01,
        )

        cp_a = IsobaricBathPistonModel(IsobaricPistonConfig(damping_ratio=0.38))
        cp_b = IsobaricBathPistonModel(IsobaricPistonConfig(damping_ratio=0.95))
        t_cp = cp_a.time_scales()["t_end"]
        v0 = cp_a.V_eq * 0.45
        self.assertLess(float(cp_a.simulate_trajectory(v0, t_end=t_cp)["Psi"][-1]), 3e-3)
        self.assertLess(float(cp_b.simulate_trajectory(v0, t_end=t_cp)["Psi"][-1]), 3e-3)


if __name__ == "__main__":
    unittest.main(verbosity=2)
