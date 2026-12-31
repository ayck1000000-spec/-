#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
熱力學第二定律平衡指標與傳遞梯度物理核心（core_thermo.py）
================================================================================
聚焦「孤立系統看 S」與「定溫定壓環境看 G」兩大經典邊界，並分別配對最直觀的單一傳遞梯度：
  - 統一採用單相密閉單原子理想氣體（氬氣 Ar 基準，PV = nRT，1 kPa·L = 1 J）與「分區均勻（局部平衡）假設」。
  - 氣體動力論連結：分子平動方均根速率 v_rms(T) = sqrt(3 R T / M_Ar)，直接對應畫面分子運動快慢與巨觀溫度 T。
  - 從「莫耳守恆、第一定律能量平衡、第二定律熵平衡（δS_gen >= 0）」聯立消去 δQ，驗證：

    1. 系統一（IsolatedTwoChamberModel）：剛性絕熱雙隔間（孤立系統：定 U_tot, V_tot, n_tot → 看總熵 S）
       - 單純聚焦「溫度梯度（熱傳導）」：固定兩室莫耳數 n1 = n2 = 1.0 mol 與體積 V1 = V2 = 15.0 L，無跨室質傳。
       - 傅立葉導熱速率：Q_dot = k_T * (T1 - T2)
       - 熵產生率為「溫度梯度（溫差）平方正定函數」：
             S_gen_dot(t) = dS_sys/dt = k_T * (T1 - T2)^2 / (T1 * T2) >= 0
       - 正確平衡指標：系統總熵變 ΔS_sys(t) >= 0（單調上升爬上唯一山頂，直至 T1 = T2、v_rms1 = v_rms2）。
       - 常見死背誤用陷阱：誤套定溫定壓吉布斯判據 -ΔG_sys / T_eq（在孤立導熱下反而一路變負）。

    2. 系統二（IsobaricBathPistonModel）：定外壓＋恆溫水槽可動活塞（定 T_0, P_0, n → 看吉布斯可用能 G）
       - 單純聚焦「動量／速度梯度（活塞黏滯摩擦耗散）」：氣缸與恆溫水槽導熱良好維持等溫 T(t) = T_0（分子熱運動 v_rms 固定）。
       - 動量傳遞速率：含器壁潤滑層速度梯度黏滯阻尼 F_visc = -c * v_p（v_p 為活塞相對靜止器壁之速度差）之牛頓第二定律
             m_eff * (dv_p/dt) = (P(V) - P_0) - c * v_p,   P(V) = n R T_0 / V
       - 吉布斯可用能偏離量 ΔΦ_G(V) = P_0 (V - V_eq) - n R T_0 ln(V / V_eq) >= 0（谷底 V = V_eq 處即對應課本 dG = 0）。
       - 加上活塞巨觀動能 E_k = 0.5 m_eff v_p^2 後，總可用能 Ψ = ΔΦ_G(V) + E_k 滿足「速度梯度平方耗散律」：
             dΨ/dt = -c * v_p^2 = -T_0 * S_gen_dot(t) <= 0   <=>   S_gen_dot(t) = (c / T_0) * v_p^2 >= 0

  - 梯度互通通則：外在邊界條件決定平衡判據（看 S 或看 G），而內部不可逆熵產生率 S_gen_dot 在任何系統中皆可互換為
    溫度梯度 (ΔT)^2、濃度／壓力梯度 (ΔP)^2 或速度／動量梯度 (Δv)^2 之平方正定項。
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Literal
import math
import numpy as np

R_GAS = 8.314462618     # J / (mol · K)，注意 1 kPa · 1 L = 1 J
M_ARGON_KG = 0.039948   # 單原子氬氣莫耳質量 [kg / mol]，用於氣體動力論 v_rms = sqrt(3 R T / M)
GasKind = Literal["monatomic", "diatomic"]


def cv_mol(gas_kind: GasKind = "monatomic") -> float:
    return (1.5 if gas_kind == "monatomic" else 2.5) * R_GAS


def cp_mol(gas_kind: GasKind = "monatomic") -> float:
    return cv_mol(gas_kind) + R_GAS


def v_rms_m_per_s(T: float | np.ndarray, molar_mass_kg: float = M_ARGON_KG) -> float | np.ndarray:
    """氣體動力論分子方均根熱運動速率 v_rms = sqrt(3 R T / M) [m/s]（溫度越高，畫面分子運動越快）。"""
    T_safe = np.maximum(T, 1.0)
    return np.sqrt(3.0 * R_GAS * T_safe / molar_mass_kg)


def ideal_entropy_J_per_K(
    n: float | np.ndarray,
    T: float | np.ndarray,
    V: float | np.ndarray,
    gas_kind: GasKind = "monatomic",
    T_ref: float = 298.15,
    v_ref: float = 24.79,
    s0_mol: float = 154.84,
) -> float | np.ndarray:
    """
    理想氣體廣延絕對熵 S(n, T, V) = n * [s° + Cv ln(T / T_ref) + R ln((V / n) / v_ref)] [J/K]。
    預設基準 s° = 154.84 J/(mol·K) 取自單原子理想氣體（氬氣 Ar，NIST 298.15 K, 1 bar 標準莫耳熵）。
    """
    cv = cv_mol(gas_kind)
    n_safe = np.maximum(n, 1e-9)
    T_safe = np.maximum(T, 1.0)
    v_molar = np.maximum(V, 1e-9) / n_safe
    return n_safe * (s0_mol + cv * np.log(T_safe / T_ref) + R_GAS * np.log(v_molar / v_ref))


# =============================================================================
# 系統一：剛性絕熱雙隔間（孤立系統看 S —— 純溫度梯度導熱模型）
# =============================================================================
@dataclass
class ChamberConfig:
    V1_L: float = 15.0          # 左室固定體積 [L]
    V2_L: float = 15.0          # 右室固定體積 [L]
    n1_mol: float = 1.00        # 左室固定莫耳數 [mol]（無跨室質傳，單純觀察溫度趨勢）
    n2_mol: float = 1.00        # 右室固定莫耳數 [mol]
    T1_init: float = 600.0      # 左室初始溫度 [K]（對應分子速率 v_rms ≈ 612 m/s）
    T2_init: float = 240.0      # 右室初始溫度 [K]（對應分子速率 v_rms ≈ 387 m/s）
    k_T: float = 3.0            # 中間隔板熱傳導係數 [W / K]（可切換導熱慢 / 適中 / 快）
    gas_kind: GasKind = "monatomic"


class IsolatedTwoChamberModel:
    """
    剛性絕熱雙隔間純導熱模型（孤立系統：定 U_tot, V1, V2, n1, n2）：
      - 傅立葉熱傳速率：Q_dot = k_T * (T1 - T2)
      - 能量守恆：n1 Cv (dT1/dt) = -Q_dot，n2 Cv (dT2/dt) = +Q_dot  =>  dU1 + dU2 = 0
      - 熵產生率（溫度梯度平方函數）：
            S_gen_dot = dS_sys/dt = k_T * (T1 - T2)^2 / (T1 * T2) >= 0
      - 氣體動力論連結：兩室分子方均根速率 v_rms,i = sqrt(3 R T_i / M_Ar)，隨導熱收斂至同一速率。
    """

    def __init__(self, cfg: ChamberConfig) -> None:
        self.cfg = cfg

    @property
    def n_tot(self) -> float:
        return float(self.cfg.n1_mol + self.cfg.n2_mol)

    @property
    def U_tot_J(self) -> float:
        cv = cv_mol(self.cfg.gas_kind)
        return float(cv * (self.cfg.n1_mol * self.cfg.T1_init + self.cfg.n2_mol * self.cfg.T2_init))

    def equilibrium_state(self) -> Dict[str, float]:
        """計算孤立雙隔間純導熱之理論最終熱平衡態 T_eq 與最大總熵增 ΔS_max。"""
        c = self.cfg
        cv = cv_mol(c.gas_kind)
        T_eq = self.U_tot_J / (self.n_tot * cv)
        P1_eq = c.n1_mol * R_GAS * T_eq / c.V1_L
        P2_eq = c.n2_mol * R_GAS * T_eq / c.V2_L
        S0 = float(
            ideal_entropy_J_per_K(c.n1_mol, c.T1_init, c.V1_L, c.gas_kind)
            + ideal_entropy_J_per_K(c.n2_mol, c.T2_init, c.V2_L, c.gas_kind)
        )
        S_eq = float(
            ideal_entropy_J_per_K(c.n1_mol, T_eq, c.V1_L, c.gas_kind)
            + ideal_entropy_J_per_K(c.n2_mol, T_eq, c.V2_L, c.gas_kind)
        )
        return {
            "T_eq": float(T_eq),
            "P1_eq": float(P1_eq),
            "P2_eq": float(P2_eq),
            "v_rms_eq": float(v_rms_m_per_s(T_eq)),
            "S0": S0,
            "S_eq": S_eq,
            "dS_max": max(S_eq - S0, 1e-9),
        }

    def time_scales(self) -> Dict[str, float]:
        """熱傳鬆弛特徵時間常數 τ_T = 1 / [k_T * (1/(n1 Cv) + 1/(n2 Cv))]、預估平衡 5τ_T 與視窗 9.5τ_T。"""
        c = self.cfg
        cv = cv_mol(c.gas_kind)
        rate_T = c.k_T * (1.0 / max(c.n1_mol * cv, 1e-6) + 1.0 / max(c.n2_mol * cv, 1e-6))
        tau = 1.0 / max(rate_T, 1e-6)
        tau = float(np.clip(tau, 0.30, 18.0))
        return {"tau": tau, "t_eq": 5.0 * tau, "t_end": 9.5 * tau}

    def s_gen_dot_W_per_K(self, T1: float | np.ndarray, T2: float | np.ndarray) -> float | np.ndarray:
        """溫度梯度平方熵產生率 S_gen_dot = k_T * (T1 - T2)^2 / (T1 * T2) [J/(K·s) = W/K] >= 0。"""
        T1_s = np.maximum(T1, 1.0)
        T2_s = np.maximum(T2, 1.0)
        return self.cfg.k_T * ((T1_s - T2_s) ** 2) / (T1_s * T2_s)

    def step_ode(self, T1: float, T2: float, dt: float) -> tuple[float, float]:
        """以時間步進迭代推進雙室純導熱（嚴格守恆總內能 n1*Cv*T1 + n2*Cv*T2 = U_tot）。"""
        c = self.cfg
        cv = cv_mol(c.gas_kind)
        U_tot = cv * (c.n1_mol * T1 + c.n2_mol * T2)

        n_sub = 8
        h = float(dt) / n_sub
        cur_U1 = float(cv * c.n1_mol * T1)

        for _ in range(n_sub):
            cur_U2 = max(1e-3, U_tot - cur_U1)
            t1 = cur_U1 / (c.n1_mol * cv)
            t2 = cur_U2 / (c.n2_mol * cv)
            q_cond = c.k_T * (t1 - t2)
            cur_U1 = float(np.clip(cur_U1 - q_cond * h, 10.0, U_tot - 10.0))

        out_T1 = cur_U1 / (c.n1_mol * cv)
        out_T2 = (U_tot - cur_U1) / (c.n2_mol * cv)
        return out_T1, out_T2

    def evaluate(self, T1: float, T2: float) -> Dict[str, float | bool]:
        c = self.cfg
        cp = cp_mol(c.gas_kind)
        eq = self.equilibrium_state()
        P1 = c.n1_mol * R_GAS * T1 / c.V1_L
        P2 = c.n2_mol * R_GAS * T2 / c.V2_L
        S1 = float(ideal_entropy_J_per_K(c.n1_mol, T1, c.V1_L, c.gas_kind))
        S2 = float(ideal_entropy_J_per_K(c.n2_mol, T2, c.V2_L, c.gas_kind))
        dS_sys = (S1 + S2) - eq["S0"]
        s_gen_dot = float(self.s_gen_dot_W_per_K(T1, T2))

        # 死背公式陷阱：誤把定溫定壓判據「ΔG <= 0 <=> -ΔG / T_eq >= 0」套用在孤立雙隔間導熱！
        S1_0 = float(ideal_entropy_J_per_K(c.n1_mol, c.T1_init, c.V1_L, c.gas_kind))
        S2_0 = float(ideal_entropy_J_per_K(c.n2_mol, c.T2_init, c.V2_L, c.gas_kind))
        G_now = (c.n1_mol * cp * T1 - T1 * S1) + (c.n2_mol * cp * T2 - T2 * S2)
        G_init = (c.n1_mol * cp * c.T1_init - c.T1_init * S1_0) + (c.n2_mol * cp * c.T2_init - c.T2_init * S2_0)
        dG_kJ = (G_now - G_init) / 1000.0
        misused_neg_dG_over_T = -(G_now - G_init) / max(eq["T_eq"], 1.0)

        v1 = float(v_rms_m_per_s(T1))
        v2 = float(v_rms_m_per_s(T2))
        err_T = abs(T1 - T2) / max(eq["T_eq"], 1.0)
        err_v = abs(v1 - v2) / max(eq["v_rms_eq"], 1.0)
        s_ratio = float(np.clip(dS_sys / eq["dS_max"], 0.0, 1.0)) if eq["dS_max"] > 1e-5 else 1.0

        t_ok = err_T < 0.012
        v_ok = err_v < 0.008
        s_ok = s_ratio >= 0.985
        ts = self.time_scales()
        return {
            "T1": float(T1),
            "T2": float(T2),
            "T_eq": eq["T_eq"],
            "dT": float(T1 - T2),
            "P1": float(P1),
            "P2": float(P2),
            "v1": v1,
            "v2": v2,
            "v_eq": eq["v_rms_eq"],
            "dS_sys": float(dS_sys),
            "dS_max": eq["dS_max"],
            "s_gen_dot": s_gen_dot,
            "dG_kJ": float(dG_kJ),
            "misused_val": float(misused_neg_dG_over_T),
            "s_ratio": s_ratio,
            "err_T": float(err_T),
            "err_v": float(err_v),
            "t_ok": t_ok,
            "v_ok": v_ok,
            "s_ok": s_ok,
            "is_equilibrated": bool(t_ok and v_ok and s_ok),
            "q_dot": float(c.k_T * (T1 - T2)),
            "tau": ts["tau"],
            "t_eq": ts["t_eq"],
            "t_end": ts["t_end"],
        }

    def simulate_trajectory(self, t_end: float | None = None, dt: float = 0.05) -> Dict[str, np.ndarray]:
        """預先計算完整時間演化軌跡（供右上角快／慢導熱雙路徑同爬山頂對照）。"""
        c = self.cfg
        eq = self.equilibrium_state()
        T_end = float(self.time_scales()["t_end"] if t_end is None else t_end)
        n_steps = max(20, int(math.ceil(T_end / dt)))
        h = T_end / n_steps
        ts = np.linspace(0.0, T_end, n_steps + 1)
        T1s = np.zeros(n_steps + 1)
        T2s = np.zeros(n_steps + 1)
        dSs = np.zeros(n_steps + 1)
        sgens = np.zeros(n_steps + 1)

        T1, T2 = c.T1_init, c.T2_init
        T1s[0], T2s[0] = T1, T2
        dSs[0] = 0.0
        sgens[0] = float(self.s_gen_dot_W_per_K(T1, T2))
        for i in range(1, n_steps + 1):
            T1, T2 = self.step_ode(T1, T2, h)
            S_now = float(
                ideal_entropy_J_per_K(c.n1_mol, T1, c.V1_L, c.gas_kind)
                + ideal_entropy_J_per_K(c.n2_mol, T2, c.V2_L, c.gas_kind)
            )
            T1s[i], T2s[i] = T1, T2
            dSs[i] = S_now - eq["S0"]
            sgens[i] = float(self.s_gen_dot_W_per_K(T1, T2))
        return {"t": ts, "T1": T1s, "T2": T2s, "dS": dSs, "s_gen_dot": sgens}


# =============================================================================
# 系統二：定外壓＋恆溫水槽可動活塞（定 T_0, P_0, n 看 G —— 純動量／速度梯度耗散模型）
# =============================================================================
@dataclass
class IsobaricPistonConfig:
    n_mol: float = 1.0          # 固定莫耳數 [mol]
    T_bath: float = 500.0       # 恆溫水槽溫度 T_0 [K]（氣缸等溫 T = T_0，分子熱運動速率 v_rms 固定）
    P_ext_kpa: float = 200.0    # 固定外部壓力 P_0 [kPa]
    damping_ratio: float = 0.38 # 活塞器壁黏滯摩擦阻尼比 ζ（對應動量耗散快慢：阻力小 / 適中 / 大）
    gas_kind: GasKind = "monatomic"


class IsobaricBathPistonModel:
    """
    等溫可動活塞氣缸受定外壓 P_0 之動量傳遞（速度梯度耗散）模型：
      - 氣缸維持等溫 T(t) = T_0，理想氣體內壓 P(V) = n R T_0 / V
      - 活塞動量平衡（器壁潤滑層速度梯度黏滯剪力 F_visc = -c * v_p）：
            m_eff (dv_p/dt) = (P(V) - P_0) - c * v_p,   dV/dt = v_p
      - 等溫吉布斯可用能偏離量（平衡谷底 V_eq = n R T_0 / P_0 處即對應課本 dG = 0）：
            ΔΦ_G(V) = P_0 (V - V_eq) - n R T_0 ln(V / V_eq) >= 0
      - 總吉布斯＋機械可用能 Ψ(V, v_p) = ΔΦ_G(V) + 0.5 m_eff v_p^2 嚴格滿足速度梯度平方耗散律：
            dΨ/dt = -c * v_p^2 = -T_0 * S_gen_dot <= 0   <=>   S_gen_dot = (c / T_0) * v_p^2 >= 0
    """

    OMEGA_N = 2.3  # 基準自然角頻率 [rad/s]

    def __init__(self, cfg: IsobaricPistonConfig) -> None:
        self.cfg = cfg

    @property
    def V_eq(self) -> float:
        return float(self.cfg.n_mol * R_GAS * self.cfg.T_bath / self.cfg.P_ext_kpa)

    @property
    def m_eff(self) -> float:
        stiffness = self.cfg.P_ext_kpa / max(self.V_eq, 1.0)
        return float(stiffness / (self.OMEGA_N ** 2))

    @property
    def c_damp(self) -> float:
        return float(2.0 * max(0.08, self.cfg.damping_ratio) * self.OMEGA_N * self.m_eff)

    def volume_bounds(self) -> Dict[str, float]:
        veq = self.V_eq
        return {"V_min": max(3.0, veq * 0.28), "V_max": max(45.0, veq * 2.05)}

    def time_scales(self) -> Dict[str, float]:
        zeta = max(0.08, float(self.cfg.damping_ratio))
        wn = self.OMEGA_N
        decay_mech = (zeta * wn) if zeta < 1.0 else (wn * (zeta - math.sqrt(zeta ** 2 - 1.0)))
        tau = float(np.clip(1.0 / max(decay_mech, 1e-6), 0.5, 6.5))
        return {"tau": tau, "t_eq": 5.0 * tau, "t_end": 9.5 * tau}

    def phi_G_kJ(self, V: float | np.ndarray) -> float | np.ndarray:
        """等溫吉布斯可用能位勢 ΔΦ_G(V) = [P_0 (V - V_eq) - n R T_0 ln(V / V_eq)] / 1000 [kJ] >= 0。"""
        c = self.cfg
        veq = self.V_eq
        V_s = np.maximum(V, 0.5)
        term_V = c.P_ext_kpa * (V_s - veq) - c.n_mol * R_GAS * c.T_bath * np.log(V_s / veq)
        return term_V / 1000.0

    def total_availability_J(self, V: float, v_p: float) -> float:
        """Ψ = ΔΦ_G(V) + 0.5 m_eff v_p^2 [J]；在任何摩擦阻尼下嚴格單調不增！"""
        return float(self.phi_G_kJ(V)) * 1000.0 + 0.5 * self.m_eff * (float(v_p) ** 2)

    def s_gen_dot_W_per_K(self, v_p: float | np.ndarray) -> float | np.ndarray:
        """動量／速度梯度平方熵產生率 S_gen_dot = (c / T_0) * (v_p - 0)^2 [J/(K·s) = W/K] >= 0。"""
        return (self.c_damp / max(self.cfg.T_bath, 1.0)) * (np.asarray(v_p) ** 2)

    def step_ode(self, V: float, v_p: float, dt: float) -> tuple[float, float]:
        """以 12 子步進 RK2（中點法）推進等溫活塞動量微分方程，確保總可用能 Ψ 嚴格單調遞減。"""
        c = self.cfg
        m = self.m_eff
        cd = self.c_damp
        veq = self.V_eq
        v_min, v_max = max(2.0, veq * 0.20), max(55.0, veq * 2.35)

        def deriv(v_cur: float, vp_cur: float) -> tuple[float, float]:
            p_cur = c.n_mol * R_GAS * c.T_bath / max(v_cur, 0.5)
            dV = vp_cur
            dvp = ((p_cur - c.P_ext_kpa) - cd * vp_cur) / m
            return dV, dvp

        n_sub = 12
        h = float(dt) / n_sub
        vc, vpc = float(V), float(v_p)
        for _ in range(n_sub):
            k1_V, k1_vp = deriv(vc, vpc)
            vm = max(v_min * 0.8, vc + 0.5 * h * k1_V)
            vpm = vpc + 0.5 * h * k1_vp
            k2_V, k2_vp = deriv(vm, vpm)
            vc = vc + h * k2_V
            vpc = vpc + h * k2_vp
            if vc < v_min:
                vc = v_min
                vpc = max(0.0, -0.25 * vpc)
            elif vc > v_max:
                vc = v_max
                vpc = min(0.0, -0.25 * vpc)
        return vc, vpc

    def simulate_trajectory(
        self, V_init: float, t_end: float | None = None, dt: float = 0.04
    ) -> Dict[str, np.ndarray]:
        """預先計算不同摩擦阻尼之完整時間軌跡（供右上角雙路徑皆掉進谷底 0 對照）。"""
        T_end = float(self.time_scales()["t_end"] if t_end is None else t_end)
        n_steps = max(20, int(math.ceil(T_end / dt)))
        h = T_end / n_steps
        ts = np.linspace(0.0, T_end, n_steps + 1)
        Vs = np.zeros(n_steps + 1)
        vps = np.zeros(n_steps + 1)
        Phis = np.zeros(n_steps + 1)
        Psis = np.zeros(n_steps + 1)
        sgens = np.zeros(n_steps + 1)

        V_c, vp_c = float(V_init), 0.0
        Vs[0], vps[0] = V_c, vp_c
        Phis[0] = float(self.phi_G_kJ(V_c))
        Psis[0] = self.total_availability_J(V_c, vp_c) / 1000.0
        sgens[0] = float(self.s_gen_dot_W_per_K(vp_c))
        for i in range(1, n_steps + 1):
            V_c, vp_c = self.step_ode(V_c, vp_c, h)
            Vs[i], vps[i] = V_c, vp_c
            Phis[i] = float(self.phi_G_kJ(V_c))
            Psis[i] = self.total_availability_J(V_c, vp_c) / 1000.0
            sgens[i] = float(self.s_gen_dot_W_per_K(vp_c))
        return {"t": ts, "V": Vs, "vp": vps, "Phi": Phis, "Psi": Psis, "s_gen_dot": sgens}

    def evaluate(self, V: float, v_p: float, V_start: float) -> Dict[str, float | bool]:
        c = self.cfg
        veq = self.V_eq
        P = c.n_mol * R_GAS * c.T_bath / max(V, 0.5)
        phi_kJ = float(self.phi_G_kJ(V))
        psi_kJ = self.total_availability_J(V, v_p) / 1000.0
        psi0_kJ = max(self.total_availability_J(V_start, 0.0) / 1000.0, 1e-9)
        s_gen_dot = float(self.s_gen_dot_W_per_K(v_p))

        # 死背陷阱：只看氣體自身熵 T_0 * ΔS_sys [kJ]（壓縮時變負、震盪時隨體積來回起伏，非單調指標！）
        s_now = float(ideal_entropy_J_per_K(c.n_mol, c.T_bath, V, c.gas_kind))
        s_init = float(ideal_entropy_J_per_K(c.n_mol, c.T_bath, V_start, c.gas_kind))
        misused_kJ = c.T_bath * (s_now - s_init) / 1000.0

        # 等溫下 dU = 0 => 第一定律 Q_dot = P_0 * v_p + m_eff * v_p * dv_p/dt = P(V)*v_p - c*v_p^2
        # （膨脹時從水槽吸熱，摩擦生熱則排入水槽）
        q_dot = P * v_p - self.c_damp * (v_p ** 2)
        f_visc = -self.c_damp * v_p

        err_P = abs(P - c.P_ext_kpa) / max(c.P_ext_kpa, 1.0)
        psi_res = psi_kJ / psi0_kJ

        p_ok = err_P < 0.012
        vel_ok = abs(v_p) < 0.14
        psi_ok = (psi_kJ < 0.004) or (psi_res < 0.006)
        ts = self.time_scales()
        return {
            "T0": float(c.T_bath),
            "v_rms": float(v_rms_m_per_s(c.T_bath)),
            "V": float(V),
            "V_eq": veq,
            "v_p": float(v_p),
            "f_visc": float(f_visc),
            "P": float(P),
            "P0": float(c.P_ext_kpa),
            "q_dot": float(q_dot),
            "dPhi_kJ": phi_kJ,
            "psi_kJ": psi_kJ,
            "s_gen_dot": s_gen_dot,
            "misused_kJ": float(misused_kJ),
            "err_P": err_P,
            "psi_res": psi_res,
            "p_ok": p_ok,
            "vel_ok": vel_ok,
            "psi_ok": psi_ok,
            "is_equilibrated": bool(p_ok and vel_ok and psi_ok),
            "force_dir": 1 if P > c.P_ext_kpa + 1.5 else (-1 if P < c.P_ext_kpa - 1.5 else 0),
            "q_dir": 1 if q_dot > 12.0 else (-1 if q_dot < -12.0 else 0),
            "tau": ts["tau"],
            "t_eq": ts["t_eq"],
            "t_end": ts["t_end"],
        }
