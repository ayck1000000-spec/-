#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
熱力學第二定律平衡指標與傳遞梯度互動模擬器（app.py）
================================================================================
聚焦兩大核心平衡系統（已刪除定容 A 系統），直觀連結「氣體動力論、傳遞梯度平方與平衡指標」：
  1. 絕熱剛性雙隔間（孤立系統看 S｜溫度梯度）：
     - 氣體動力論：分子熱運動方均根速率 v_rms = sqrt(3 R T / M) 直接驅動畫面分子運動快慢。
     - 熵產生率為「溫度梯度（溫差）平方正定函數」：S_gen_dot = k_T * (T1 - T2)^2 / (T1 * T2) >= 0，
       使系統總熵 ΔS_sys(t) 嚴格單調爬上唯一平衡山頂（直至 T1 = T2、v_rms1 = v_rms2）。
  2. 定外壓＋恆溫水槽可動活塞（定溫定壓看 G｜動量／速度梯度）：
     - 氣缸維持等溫 T = T0，內外壓差推動活塞運動，活塞與靜止氣缸壁間產生速度梯度與黏滯阻力 F_visc = -c * v_p。
     - 熵產生率為「速度（動量）梯度平方正定函數」：S_gen_dot = (c / T0) * v_p^2 >= 0，
       使吉布斯總可用能 Ψ(t) = ΔΦ_G(V) + Ek 依 dΨ/dt = -c * v_p^2 <= 0 嚴格單調滑入平衡谷底 0（終點即 dG = 0）。
  3. 梯度互通通則：外在邊界條件決定平衡判據（看 S 或看 G），而內部驅動平衡的不可逆來源在任何系統中皆可互換為
     溫度梯度 (ΔT)^2、濃度／壓差梯度 (ΔP)^2 或動量／速度梯度 (Δv)^2。

啟動方式：
    python app.py
"""

from __future__ import annotations

import argparse
import math
import tkinter as tk
from typing import Callable, Optional, Sequence

import matplotlib
import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

from core_thermo import (
    ChamberConfig,
    IsobaricBathPistonModel,
    IsobaricPistonConfig,
    IsolatedTwoChamberModel,
)

# ===========================================================================
# 【區塊 1】介面配色常數、字型與左側即時數據表欄位定義
#   - 統一深炭灰底色 + 青綠主色，並定義系統一 (ISO_ROWS) 與系統二 (CP_ROWS) 顯示項目
# ===========================================================================
BG = "#16181d"
PANEL = "#1d2027"
PANEL_HI = "#272b34"
LINE = "#2e333d"
WALL = "#5c6370"
TEXT = "#d6d9df"
MUTED = "#7f8794"
DIM = "#4b515c"
ACCENT = "#4fb3a9"
HOT = "#e07a5f"
COLD = "#5b9bd5"
ADIAB = "#a99bd1"
WARN = "#e3b23c"

UI_FONT = "Microsoft JhengHei"
NUM_FONT = "Consolas"

ISO_ROWS = [
    ("t", "目前 / 預估平衡"),
    ("T", "左室 / 右室溫度"),
    ("v", "左 / 右分子速率 v_rms"),
    ("dT", "溫差 ΔT / 熱流 Q_dot"),
    ("sgen", "梯度平方 dS_gen/dt"),
    ("S", "正確指標 ΔS_sys"),
]
CP_ROWS = [
    ("t", "目前 / 預估平衡"),
    ("P", "缸內 / 外部壓力"),
    ("V", "目前 / 平衡體積"),
    ("vp", "活塞速度 v_p (梯度)"),
    ("sgen", "梯度平方 dS_gen/dt"),
    ("psi", "總可用能 Ψ=ΔΦ_G+Ek"),
]


# ===========================================================================
# 【區塊 2】通用視覺輔助函式（顏色漸層混色、按鈕/小標建構、Matplotlib 深色樣式）
# ===========================================================================
def _rgb(h: str) -> tuple[int, int, int]:
    """將十六進位色碼 (#rrggbb) 轉為 (R, G, B) 整數。"""
    h = h.lstrip("#")
    return int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)


def mix(c1: str, c2: str, t: float) -> str:
    """依比例 t (0~1) 混合兩種顏色，用於冷熱溫度漸層著色。"""
    t = max(0.0, min(1.0, float(t)))
    a, b = _rgb(c1), _rgb(c2)
    return "#%02x%02x%02x" % tuple(int(a[i] + (b[i] - a[i]) * t) for i in range(3))


def section(parent: tk.Widget, title: str) -> None:
    """在左側控制欄建立灰色小標題。"""
    tk.Label(parent, text=title, bg=PANEL, fg=MUTED, font=(UI_FONT, 8, "bold"),
             anchor="w").pack(fill="x", pady=(10, 4))


def flat_button(parent: tk.Widget, text: str, command: Callable[[], None],
                fg: str = TEXT, padx: int = 6, pady: int = 5) -> tk.Label:
    """建立自訂深色扁平按鈕（含滑鼠移入變色與點擊觸發）。"""
    b = tk.Label(parent, text=text, bg=PANEL_HI, fg=fg, font=(UI_FONT, 8),
                 padx=padx, pady=pady, cursor="hand2")
    b.bind("<Button-1>", lambda _e: command())
    b.bind("<Enter>", lambda _e: b.config(bg=LINE))
    b.bind("<Leave>", lambda _e: b.config(bg=PANEL_HI))
    return b


def _configure_mpl() -> None:
    """設定 Matplotlib 中文字型（微軟正黑體）並關閉負號亂碼。"""
    matplotlib.rcParams["font.sans-serif"] = ["Microsoft JhengHei", "Microsoft YaHei", "DejaVu Sans"]
    matplotlib.rcParams["axes.unicode_minus"] = False
    matplotlib.rcParams["mathtext.fontset"] = "dejavusans"


def _style(ax) -> None:
    """套用右側圖表的深色背景、淡灰格線與極簡座標軸樣式。"""
    ax.set_facecolor(BG)
    ax.grid(True, color=LINE, linewidth=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(colors=MUTED, labelsize=8, length=3)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#3a404b")
    ax.xaxis.label.set_color(MUTED)
    ax.yaxis.label.set_color(MUTED)
    ax.xaxis.label.set_size(8.3)
    ax.yaxis.label.set_size(8.3)


def _title(ax, text: str) -> None:
    """繪製靠左對齊的圖表標題。"""
    ax.set_title(text, loc="left", color=TEXT, fontsize=9.2, pad=7)


# ===========================================================================
# 【區塊 3】自訂深色 UI 控制元件（滑桿 Slider、分段鈕 Segmented、數據表 Readout）
# ===========================================================================
class Slider(tk.Frame):
    """自訂可拖曳滑桿：供調整初溫 T1/T2、恆溫水槽 T0 與外部壓力 P0。"""
    def __init__(self, parent, label: str, vmin: float, vmax: float, step: float,
                 value: float, unit: str = "", fmt: str = "{:.0f}",
                 on_change: Optional[Callable[[float], None]] = None) -> None:
        super().__init__(parent, bg=PANEL)
        self.on_change = on_change
        head = tk.Frame(self, bg=PANEL)
        head.pack(fill="x")
        self._lbl = tk.Label(head, bg=PANEL, fg=MUTED, font=(UI_FONT, 8))
        self._lbl.pack(side="left")
        self._val = tk.Label(head, bg=PANEL, fg=TEXT, font=(NUM_FONT, 9))
        self._val.pack(side="right")
        self.track = tk.Canvas(self, height=16, bg=PANEL, highlightthickness=0, cursor="hand2")
        self.track.pack(fill="x", pady=(1, 0))
        self.track.bind("<Configure>", lambda _e: self._draw())
        self.track.bind("<Button-1>", self._drag)
        self.track.bind("<B1-Motion>", self._drag)
        self.value = float(value)
        self.set_range(label, vmin, vmax, step, value, unit, fmt)

    def set_range(self, label: str, vmin: float, vmax: float, step: float,
                  value: float, unit: str = "", fmt: str = "{:.0f}") -> None:
        self._lbl.config(text=label)
        self.vmin, self.vmax, self.step = float(vmin), float(vmax), float(step)
        self.unit, self.fmt = unit, fmt
        self.set(value, notify=False)

    def set(self, val: float, notify: bool = True) -> None:
        v = round((float(val) - self.vmin) / self.step) * self.step + self.vmin
        v = max(self.vmin, min(self.vmax, v))
        changed = abs(v - self.value) > 1e-9
        self.value = v
        self._val.config(text=f"{self.fmt.format(v)} {self.unit}".strip())
        self._draw()
        if notify and changed and self.on_change:
            self.on_change(v)

    def _drag(self, e) -> None:
        w = max(self.track.winfo_width(), 20)
        frac = (e.x - 7) / max(w - 14, 1)
        self.set(self.vmin + max(0.0, min(1.0, frac)) * (self.vmax - self.vmin))

    def _draw(self) -> None:
        c = self.track
        c.delete("all")
        w = max(c.winfo_width(), 40)
        cy = 8
        frac = (self.value - self.vmin) / max(self.vmax - self.vmin, 1e-9)
        x = 7 + frac * (w - 14)
        c.create_line(7, cy, w - 7, cy, fill=LINE, width=2)
        c.create_line(7, cy, x, cy, fill=ACCENT, width=2)
        c.create_oval(x - 5, cy - 5, x + 5, cy + 5, fill=PANEL, outline=ACCENT, width=2)


class Segmented(tk.Frame):
    """自訂分段單選鈕：供切換導熱係數 k_T、活塞阻尼 ζ、播放倍速與右下圖模式。"""
    def __init__(self, parent, options: Sequence[tuple[str, str]], value: str,
                 on_change: Optional[Callable[[str], None]] = None) -> None:
        super().__init__(parent, bg=LINE)
        self.on_change = on_change
        self._btns: dict[str, tk.Label] = {}
        for i, (text, key) in enumerate(options):
            lb = tk.Label(self, text=text, bg=PANEL, fg=MUTED, font=(UI_FONT, 8),
                          padx=4, pady=4, cursor="hand2")
            lb.grid(row=0, column=i, sticky="nsew", padx=(1, 1) if i == 0 else (0, 1), pady=1)
            self.columnconfigure(i, weight=1)
            lb.bind("<Button-1>", lambda _e, k=key: self.set(k, notify=True))
            self._btns[key] = lb
        self.value = value
        self.set(value)

    def set(self, key: str, notify: bool = False) -> None:
        self.value = key
        for k, lb in self._btns.items():
            on = k == key
            lb.config(bg=PANEL_HI if on else PANEL, fg=ACCENT if on else MUTED)
        if notify and self.on_change:
            self.on_change(key)


class Readout(tk.Frame):
    """左側即時觀測數據表：每幀由 update_values() 更新最新物理讀數與顏色。"""
    def __init__(self, parent, rows: Sequence[tuple[str, str]] = ()) -> None:
        super().__init__(parent, bg=PANEL)
        self._vals: dict[str, tk.Label] = {}
        self.set_rows(rows)

    def set_rows(self, rows: Sequence[tuple[str, str]]) -> None:
        for w in self.winfo_children():
            w.destroy()
        self._vals = {}
        self.columnconfigure(1, weight=1)
        for i, (key, label) in enumerate(rows):
            tk.Label(self, text=label, bg=PANEL, fg=MUTED, font=(UI_FONT, 8),
                     anchor="w").grid(row=i, column=0, sticky="w", pady=1)
            v = tk.Label(self, text="—", bg=PANEL, fg=TEXT, font=(NUM_FONT, 8), anchor="e")
            v.grid(row=i, column=1, sticky="e", pady=1)
            self._vals[key] = v

    def update_values(self, values: dict[str, str], colors: Optional[dict[str, str]] = None) -> None:
        for k, text in values.items():
            if k in self._vals:
                col = colors.get(k, TEXT) if colors else TEXT
                self._vals[k].config(text=text, fg=col)


# ===========================================================================
# 【區塊 4】主視窗應用程式類別初始化（建立雙系統模型、分子亂數種子與啟動主迴圈）
# ===========================================================================
class ThermoIndicatorApp:
    """整合系統一 (S) 與系統二 (G) 的三欄互動視窗控制器。"""

    def __init__(self, root: tk.Tk, initial_tab: str = "isolated") -> None:
        _configure_mpl()
        self.root = root
        root.title("熱力學第二定律平衡指標與傳遞梯度模擬器（S 與 G 雙系統）")
        root.configure(bg=BG)
        root.geometry("1260x735")
        root.minsize(1100, 660)

        self._ready = False
        valid_tabs = ("isolated", "isobaric")
        self.active_tab = initial_tab if initial_tab in valid_tabs else "isolated"
        self.playing = True
        self.speed = 1.0
        # 右下圖模式："sgen" (梯度平方熵產生率), "indicator" (正確 vs 誤用), "state" (物理量收斂)
        self.bottom_chart_mode: str = "sgen"

        # 1. 系統一：絕熱雙隔間（孤立看 S｜純溫度梯度導熱）
        self.iso_cfg = ChamberConfig()
        self.iso_model = IsolatedTwoChamberModel(self.iso_cfg)
        self.iso_t = 0.0
        self.iso_T1 = self.iso_cfg.T1_init
        self.iso_T2 = self.iso_cfg.T2_init
        self.iso_obs_t: Optional[float] = None
        self.iso_hist: dict[str, list[float]] = {}
        self.iso_ref_traj: dict[str, np.ndarray] = {}
        self.iso_ref_label = ""

        # 2. 系統二：定壓恆溫可動活塞（定溫定壓看 G｜純動量／速度梯度耗散）
        self.cp_cfg = IsobaricPistonConfig()
        self.cp_model = IsobaricBathPistonModel(self.cp_cfg)
        self.cp_t = 0.0
        self.cp_V0 = self.cp_model.V_eq * 0.45
        self.cp_V = self.cp_V0
        self.cp_vp = 0.0
        self.cp_obs_t: Optional[float] = None
        self.cp_streak = 0
        self.cp_hist: dict[str, list[float]] = {}
        self.cp_ref_traj: dict[str, np.ndarray] = {}
        self.cp_ref_label = ""

        # 裝置內分子座標（由氣體動力論 v_rms = sqrt(3RT/M) 控制熱運動快慢）
        rng = np.random.default_rng(11)
        self._px0 = rng.uniform(0.06, 0.94, 60)
        self._py0 = rng.uniform(0.08, 0.92, 60)
        ang = rng.uniform(0.0, 2.0 * np.pi, 60)
        spd = rng.uniform(0.70, 1.30, 60)
        self._pvx, self._pvy = spd * np.cos(ang), spd * np.sin(ang)
        self._clock_L = 0.0
        self._clock_R = 0.0
        self._clock_P = 0.0

        self._art: dict = {}
        self._after_id: Optional[str] = None
        self._reset_iso_state()
        self._reset_cp_state(ratio=0.45)

        self._build()
        self._ready = True
        self.switch_tab(self.active_tab)
        self._tick()

    # =======================================================================
    # 【區塊 5】三欄主視窗與左右控制頁版面建構
    #   - 頂部：雙分頁切換列（isolated / isobaric）
    #   - 左欄：控制項、即時數據表與底部播放／圖表模式列
    #   - 中央：實驗裝置 Canvas 畫布；右側：Matplotlib 雙子圖嵌入區
    # =======================================================================
    def _build(self) -> None:
        """組裝頂部分頁列、左側欄、中央畫布與右側 Matplotlib 圖表容器。"""
        header = tk.Frame(self.root, bg=BG, height=46)
        header.pack(fill="x")
        header.pack_propagate(False)
        tk.Label(header, text="熱力學第二定律平衡指標模擬器", bg=BG, fg=TEXT,
                 font=(UI_FONT, 12, "bold")).pack(side="left", padx=(18, 24))

        self.tabs = {}
        tab_defs = (
            ("isolated", "1. 絕熱雙隔間（孤立看 S｜溫度梯度）"),
            ("isobaric", "2. 定壓恆溫活塞（定壓看 G｜動量梯度）"),
        )
        for key, text in tab_defs:
            f = tk.Frame(header, bg=BG, cursor="hand2")
            f.pack(side="left", padx=8, fill="y")
            lb = tk.Label(f, text=text, bg=BG, fg=MUTED, font=(UI_FONT, 10), cursor="hand2")
            lb.pack(side="top", expand=True)
            bar = tk.Frame(f, bg=BG, height=2)
            bar.pack(side="bottom", fill="x")
            for w in (f, lb):
                w.bind("<Button-1>", lambda _e, k=key: self.switch_tab(k))
            self.tabs[key] = (lb, bar)
        tk.Frame(self.root, bg=LINE, height=1).pack(fill="x")

        body = tk.Frame(self.root, bg=BG)
        body.pack(fill="both", expand=True)
        self.sidebar = tk.Frame(body, bg=PANEL, width=298)
        self.sidebar.pack(side="left", fill="y")
        self.sidebar.pack_propagate(False)
        tk.Frame(body, bg=LINE, width=1).pack(side="left", fill="y")

        main = tk.Frame(body, bg=BG)
        main.pack(side="left", fill="both", expand=True)
        main.columnconfigure(0, weight=5, minsize=395)
        main.columnconfigure(1, weight=6, minsize=440)
        main.rowconfigure(0, weight=1)

        self.canvas = tk.Canvas(main, bg=BG, highlightthickness=0)
        self.canvas.grid(row=0, column=0, sticky="nsew", padx=(14, 6), pady=10)
        self.canvas.bind("<Configure>", lambda _e: self._redraw())

        wrap = tk.Frame(main, bg=BG)
        wrap.grid(row=0, column=1, sticky="nsew", padx=(6, 14), pady=10)
        self.fig = Figure(figsize=(5.6, 5.2), dpi=100, facecolor=BG)
        self.mpl = FigureCanvasTkAgg(self.fig, master=wrap)
        self.mpl.get_tk_widget().configure(bg=BG, highlightthickness=0)
        self.mpl.get_tk_widget().pack(fill="both", expand=True)

        self._build_sidebar()

    def _build_sidebar(self) -> None:
        """建構左側控制欄底部共用工具列（右下圖模式、播放/單步/重設、倍速）與兩套分頁。"""
        sb = self.sidebar
        bottom = tk.Frame(sb, bg=PANEL, padx=14, pady=10)
        bottom.pack(side="bottom", fill="x")
        tk.Frame(sb, bg=LINE, height=1).pack(side="bottom", fill="x")

        chart_bar = tk.Frame(bottom, bg=PANEL)
        chart_bar.pack(fill="x", pady=(0, 8))
        tk.Label(chart_bar, text="右下圖模式", bg=PANEL, fg=MUTED, font=(UI_FONT, 8)).pack(anchor="w", pady=(0, 3))
        self.seg_chart = Segmented(
            chart_bar,
            [("梯度平方熵產生", "sgen"), ("正確 vs 誤用", "indicator"), ("物理量收斂", "state")],
            "sgen",
            self._on_chart_mode,
        )
        self.seg_chart.pack(fill="x")

        row = tk.Frame(bottom, bg=PANEL)
        row.pack(fill="x")
        self.btn_play = flat_button(row, "暫停", self._toggle_play)
        self.btn_play.pack(side="left", expand=True, fill="x")
        flat_button(row, "單步", self._step).pack(side="left", expand=True, fill="x", padx=5)
        flat_button(row, "重設", self.reset_current).pack(side="left", expand=True, fill="x")

        row2 = tk.Frame(bottom, bg=PANEL)
        row2.pack(fill="x", pady=(8, 0))
        tk.Label(row2, text="播放速度", bg=PANEL, fg=MUTED, font=(UI_FONT, 8)).pack(side="left")
        self.seg_speed = Segmented(row2, [("0.5×", "0.5"), ("1×", "1"), ("2×", "2")], "1",
                                   lambda k: setattr(self, "speed", float(k)))
        self.seg_speed.pack(side="right")

        self.page_iso = tk.Frame(sb, bg=PANEL, padx=14, pady=4)
        self.page_cp = tk.Frame(sb, bg=PANEL, padx=14, pady=4)
        self._build_iso_page(self.page_iso)
        self._build_cp_page(self.page_cp)

    def _build_iso_page(self, p: tk.Frame) -> None:
        """建構分頁 1（系統一：孤立看 S）的溫差預設鈕、導熱速率鈕、初溫滑桿與數據表。"""
        section(p, "快速套用溫差初態（驗證 (ΔT)² 恆正）")
        r = tk.Frame(p, bg=PANEL)
        r.pack(fill="x")
        flat_button(r, "左熱右冷", lambda: self._preset_iso(600.0, 240.0), fg=ACCENT).pack(
            side="left", expand=True, fill="x", padx=(0, 3))
        flat_button(r, "左冷右熱", lambda: self._preset_iso(240.0, 600.0)).pack(
            side="left", expand=True, fill="x", padx=2)
        flat_button(r, "劇烈溫差", lambda: self._preset_iso(700.0, 180.0)).pack(
            side="left", expand=True, fill="x", padx=(3, 0))

        section(p, "熱量傳遞速率（隔板導熱係數 k_T）")
        self.seg_iso_kt = Segmented(
            p,
            [("導熱慢", "1.2"), ("適中", "3.0"), ("導熱快", "9.0")],
            "3.0",
            self._on_iso_rate,
        )
        self.seg_iso_kt.pack(fill="x")

        section(p, "兩室初始溫度（定莫耳 n1=n2=1.0 mol）")
        self.sl_iso_T1 = Slider(p, "左室初溫 T1", 160, 750, 10, 600, "K", "{:.0f}", self._on_iso_slider)
        self.sl_iso_T1.pack(fill="x", pady=(0, 6))
        self.sl_iso_T2 = Slider(p, "右室初溫 T2", 160, 750, 10, 240, "K", "{:.0f}", self._on_iso_slider)
        self.sl_iso_T2.pack(fill="x")

        section(p, "即時觀測數據（含氣體動力論 v_rms）")
        self.ro_iso = Readout(p, ISO_ROWS)
        self.ro_iso.pack(fill="x")

    def _build_cp_page(self, p: tk.Frame) -> None:
        """建構分頁 2（系統二：定壓看 G）的高低壓釋放鈕、阻尼鈕、恆溫/外壓滑桿與數據表。"""
        section(p, "拔開插銷釋放（壓差驅動活塞產生速度梯度）")
        r = tk.Frame(p, bg=PANEL)
        r.pack(fill="x")
        flat_button(r, "高壓膨脹 (P > P0)", lambda: self._launch_cp(0.45), fg=ACCENT).pack(
            side="left", expand=True, fill="x", padx=(0, 3))
        flat_button(r, "低壓壓縮 (P < P0)", lambda: self._launch_cp(1.75)).pack(
            side="left", expand=True, fill="x", padx=(3, 0))

        section(p, "動量耗散速率（器壁黏滯摩擦阻尼 ζ）")
        self.seg_cp_zeta = Segmented(
            p,
            [("阻力小 (震盪)", "0.18"), ("適中", "0.38"), ("阻力大 (緩滑)", "1.45")],
            "0.38",
            self._on_cp_rate,
        )
        self.seg_cp_zeta.pack(fill="x")

        section(p, "恆溫定外壓環境（氣體維持等溫 T = T0）")
        self.sl_cp_T0 = Slider(p, "恆溫水槽 T0", 300, 700, 10, 500, "K", "{:.0f}", self._on_cp_env)
        self.sl_cp_T0.pack(fill="x", pady=(0, 6))
        self.sl_cp_P0 = Slider(p, "外部壓力 P0", 80, 360, 10, 200, "kPa", "{:.0f}", self._on_cp_env)
        self.sl_cp_P0.pack(fill="x")

        section(p, "即時觀測數據")
        self.ro_cp = Readout(p, CP_ROWS)
        self.ro_cp.pack(fill="x")

    # =======================================================================
    # 【區塊 6】狀態重設（含預跑對照虛線）、分頁切換與使用者互動事件處理
    # =======================================================================
    def _reset_iso_state(self) -> None:
        """重設系統一至 t=0，清空歷史紀錄並預跑另一組導熱係數的對照路徑虛線。"""
        c = self.iso_cfg
        self.iso_t = 0.0
        self.iso_T1, self.iso_T2 = c.T1_init, c.T2_init
        self.iso_obs_t = None
        ev = self.iso_model.evaluate(self.iso_T1, self.iso_T2)
        self.iso_hist = {
            "t": [0.0],
            "T1": [self.iso_T1],
            "T2": [self.iso_T2],
            "dS": [float(ev["dS_sys"])],
            "sgen": [float(ev["s_gen_dot"])],
            "mis": [float(ev["misused_val"])],
        }
        t_end_cur = self.iso_model.time_scales()["t_end"]
        if c.k_T >= 2.5:
            ref_kt = 1.0
            self.iso_ref_label = "對照路徑：導熱慢 (kT=1.0 W/K)"
        else:
            ref_kt = 6.0
            self.iso_ref_label = "對照路徑：導熱快 (kT=6.0 W/K)"
        ref_cfg = ChamberConfig(
            V1_L=c.V1_L,
            V2_L=c.V2_L,
            n1_mol=c.n1_mol,
            n2_mol=c.n2_mol,
            T1_init=c.T1_init,
            T2_init=c.T2_init,
            k_T=ref_kt,
            gas_kind=c.gas_kind,
        )
        self.iso_ref_traj = IsolatedTwoChamberModel(ref_cfg).simulate_trajectory(t_end=t_end_cur)

    def _reset_cp_state(self, ratio: float = 0.45) -> None:
        """重設系統二至 t=0（預設高壓 0.45*V_eq），並預跑另一組阻尼的對照路徑虛線。"""
        vb = self.cp_model.volume_bounds()
        self.cp_V0 = float(np.clip(self.cp_model.V_eq * ratio, vb["V_min"] * 1.06, vb["V_max"] * 0.94))
        self.cp_V = self.cp_V0
        self.cp_vp = 0.0
        self.cp_t = 0.0
        self.cp_obs_t = None
        self.cp_streak = 0
        ev = self.cp_model.evaluate(self.cp_V, 0.0, self.cp_V0)
        self.cp_hist = {
            "t": [0.0],
            "V": [self.cp_V],
            "vp": [0.0],
            "phi": [float(ev["dPhi_kJ"])],
            "psi": [float(ev["psi_kJ"])],
            "sgen": [float(ev["s_gen_dot"])],
            "mis": [float(ev["misused_kJ"])],
        }
        t_end_cur = self.cp_model.time_scales()["t_end"]
        if self.cp_cfg.damping_ratio >= 0.30:
            ref_zeta = 0.14
            self.cp_ref_label = "對照路徑：低黏滯阻力 (ζ=0.14 階梯震盪)"
        else:
            ref_zeta = 0.95
            self.cp_ref_label = "對照路徑：高黏滯阻力 (ζ=0.95 快速平順)"
        ref_cfg = IsobaricPistonConfig(
            n_mol=self.cp_cfg.n_mol,
            T_bath=self.cp_cfg.T_bath,
            P_ext_kpa=self.cp_cfg.P_ext_kpa,
            damping_ratio=ref_zeta,
            gas_kind=self.cp_cfg.gas_kind,
        )
        self.cp_ref_traj = IsobaricBathPistonModel(ref_cfg).simulate_trajectory(self.cp_V0, t_end=t_end_cur)

    def switch_tab(self, tab: str) -> None:
        """切換頂部分頁（更新 active_tab），同步替換左側面板、重建右側圖軸並重繪畫面。"""
        self.active_tab = tab
        for k, (lb, bar) in self.tabs.items():
            on = k == tab
            lb.config(fg=TEXT if on else MUTED)
            bar.config(bg=ACCENT if on else BG)
        for pg in (self.page_iso, self.page_cp):
            pg.pack_forget()
        if tab == "isolated":
            self.page_iso.pack(fill="both", expand=True)
        else:
            self.page_cp.pack(fill="both", expand=True)
        if not self.playing and self._cur_time_remaining() > 0.05:
            self.playing = True
            self.btn_play.config(text="暫停")
        self._setup_axes()
        self._redraw()

    def _cur_time_remaining(self) -> float:
        """回傳目前分頁距離觀察視窗上限 t_end 還剩餘多少秒（供判斷是否自動暫停）。"""
        if self.active_tab == "isolated":
            return self.iso_model.time_scales()["t_end"] - self.iso_t
        return self.cp_model.time_scales()["t_end"] - self.cp_t

    def _on_chart_mode(self, key: str) -> None:
        self.bottom_chart_mode = key
        self._setup_axes()
        self._redraw()

    def _preset_iso(self, t1: float, t2: float) -> None:
        self.iso_cfg.T1_init, self.iso_cfg.T2_init = float(t1), float(t2)
        self.sl_iso_T1.set(self.iso_cfg.T1_init, notify=False)
        self.sl_iso_T2.set(self.iso_cfg.T2_init, notify=False)
        self._restart_iso()

    def _on_iso_rate(self, _k: str) -> None:
        self.iso_cfg.k_T = float(self.seg_iso_kt.value)
        self._restart_iso()

    def _on_iso_slider(self, _v: float) -> None:
        self.iso_cfg.T1_init = float(self.sl_iso_T1.value)
        self.iso_cfg.T2_init = float(self.sl_iso_T2.value)
        self._restart_iso()

    def _restart_iso(self) -> None:
        self._reset_iso_state()
        if not self.playing:
            self._toggle_play()
        self._setup_axes()
        self._redraw()

    def _launch_cp(self, ratio: float) -> None:
        self._reset_cp_state(ratio=ratio)
        if not self.playing:
            self._toggle_play()
        self._setup_axes()
        self._redraw()

    def _on_cp_rate(self, _k: str) -> None:
        ratio = self.cp_V0 / max(self.cp_model.V_eq, 1.0)
        self.cp_cfg.damping_ratio = float(self.seg_cp_zeta.value)
        self._launch_cp(ratio)

    def _on_cp_env(self, _v: float) -> None:
        ratio = self.cp_V0 / max(self.cp_model.V_eq, 1.0)
        self.cp_cfg.T_bath = float(self.sl_cp_T0.value)
        self.cp_cfg.P_ext_kpa = float(self.sl_cp_P0.value)
        self._launch_cp(ratio)

    def _toggle_play(self) -> None:
        self.playing = not self.playing
        if self.playing and self._cur_time_remaining() <= 0.05:
            self.reset_current(auto_play=True)
            return
        self.btn_play.config(text="暫停" if self.playing else "播放")

    def _step(self) -> None:
        self._advance_active(0.22)
        self._redraw()

    def reset_current(self, auto_play: bool = False) -> None:
        if self.active_tab == "isolated":
            self._reset_iso_state()
        else:
            ratio = self.cp_V0 / max(self.cp_model.V_eq, 1.0)
            self._reset_cp_state(ratio=ratio)
        if auto_play:
            self.playing = True
            self.btn_play.config(text="暫停")
        self._setup_axes()
        self._redraw()

    # =======================================================================
    # 【區塊 7】時間步進與核心呼叫（依分頁分流至 core_thermo.step_ode / evaluate）
    #   - 每次推進 dt 秒（預設 0.05 s），算出新狀態與 S/G/誤用指標後寫入歷史清單
    # =======================================================================
    def _advance_active(self, dt: float) -> None:
        """依 active_tab 推進目前系統一步物理演化，並將結果累積至 iso_hist / cp_hist。"""
        if self.active_tab == "isolated":
            t_end = self.iso_model.time_scales()["t_end"]
            if self.iso_t >= t_end:
                return
            h = min(dt, t_end - self.iso_t)
            self.iso_T1, self.iso_T2 = self.iso_model.step_ode(self.iso_T1, self.iso_T2, h)
            self.iso_t += h
            ev = self.iso_model.evaluate(self.iso_T1, self.iso_T2)
            if self.iso_obs_t is None and bool(ev["is_equilibrated"]):
                self.iso_obs_t = self.iso_t
            self.iso_hist["t"].append(self.iso_t)
            self.iso_hist["T1"].append(self.iso_T1)
            self.iso_hist["T2"].append(self.iso_T2)
            self.iso_hist["dS"].append(float(ev["dS_sys"]))
            self.iso_hist["sgen"].append(float(ev["s_gen_dot"]))
            self.iso_hist["mis"].append(float(ev["misused_val"]))
        else:
            t_end = self.cp_model.time_scales()["t_end"]
            if self.cp_t >= t_end:
                return
            h = min(dt, t_end - self.cp_t)
            self.cp_V, self.cp_vp = self.cp_model.step_ode(self.cp_V, self.cp_vp, h)
            self.cp_t += h
            ev = self.cp_model.evaluate(self.cp_V, self.cp_vp, self.cp_V0)
            if bool(ev["is_equilibrated"]):
                self.cp_streak += 1
                if self.cp_obs_t is None and self.cp_streak >= 5:
                    self.cp_obs_t = self.cp_t
            else:
                self.cp_streak = 0
            self.cp_hist["t"].append(self.cp_t)
            self.cp_hist["V"].append(self.cp_V)
            self.cp_hist["vp"].append(self.cp_vp)
            self.cp_hist["phi"].append(float(ev["dPhi_kJ"]))
            self.cp_hist["psi"].append(float(ev["psi_kJ"]))
            self.cp_hist["sgen"].append(float(ev["s_gen_dot"]))
            self.cp_hist["mis"].append(float(ev["misused_kJ"]))

    # =======================================================================
    # 【區塊 8】右側 Matplotlib 雙圖表座標軸建構（切分頁／換模式／重設時執行一次）
    #   - 右上圖固定顯示主指標雙路徑對照（系統一看 ΔS_sys；系統二看 Ψ）
    #   - 右下圖依 bottom_chart_mode 切換：sgen (梯度平方) / indicator (正確vs誤用) / state (收斂)
    # =======================================================================
    def _ring(self, ax, mec: str = WARN):
        """建立標示目前時間點的空心圓圈游標。"""
        (dot,) = ax.plot([], [], "o", ms=8.0, mfc=BG, mec=mec, mew=2.0, zorder=8)
        return dot

    def _setup_axes(self) -> None:
        """清空圖區並依 active_tab 派發至 _axes_isolated() 或 _axes_isobaric() 重建座標軸。"""
        self.fig.clear()
        self._art = {}
        if self.active_tab == "isolated":
            self._axes_isolated()
        else:
            self._axes_isobaric()

    def _axes_isolated(self) -> None:
        """建立系統一右側上下兩張圖軸、5τ 平衡線、山頂參考線與對照虛線。"""
        ax1 = self.fig.add_subplot(2, 1, 1)
        ax2 = self.fig.add_subplot(2, 1, 2)
        _style(ax1)
        _style(ax2)

        ts = self.iso_model.time_scales()
        eq = self.iso_model.equilibrium_state()
        t_eq, t_end = ts["t_eq"], ts["t_end"]
        ds_max = float(eq["dS_max"])

        # 上圖：時間 t 對系統總熵 ΔS_sys(t)（積分自溫度梯度平方 Ṡ_gen）
        ax1.set_xlim(0.0, t_end * 1.02)
        ax1.axvspan(t_eq, t_end * 1.02, color=ACCENT, alpha=0.07)
        ax1.axvline(t_eq, color=ACCENT, lw=1.0, ls=(0, (4, 3)))
        ax1.axhline(0.0, color=LINE, lw=0.9)
        ax1.axhline(ds_max, color=ACCENT, lw=1.0, ls=(0, (5, 3)), alpha=0.85)
        ax1.annotate(
            f"唯一平衡山頂 ΔS_max = +{ds_max:.2f} J/K",
            xy=(t_end * 0.99, ds_max),
            xytext=(-4, 5),
            textcoords="offset points",
            ha="right",
            color=ACCENT,
            fontsize=7.8,
        )
        if self.iso_ref_traj:
            ax1.plot(
                self.iso_ref_traj["t"],
                self.iso_ref_traj["dS"],
                color=ADIAB,
                lw=1.6,
                ls="--",
                alpha=0.85,
                label=self.iso_ref_label,
            )
        (trail1,) = ax1.plot(
            [], [], color=WARN, lw=2.3, zorder=7, label=f"目前路徑：導熱係數 kT={self.iso_cfg.k_T:.1f} W/K"
        )
        _title(ax1, "時間 vs 系統總熵 ΔS_sys(t) —— 快慢導熱皆爬上同一平衡山頂")
        ax1.set_xlabel("時間 t (秒)")
        ax1.set_ylabel("系統總熵變 ΔS_sys (J/K)")
        ax1.set_ylim(-0.14 * max(ds_max, 0.4), max(ds_max, 0.4) * 1.28)
        ax1.legend(loc="lower right", frameon=False, fontsize=7.5, labelcolor=MUTED)

        ax2.set_xlim(0.0, t_end * 1.02)
        ax2.axvspan(t_eq, t_end * 1.02, color=ACCENT, alpha=0.07)
        ax2.axvline(t_eq, color=ACCENT, lw=1.0, ls=(0, (4, 3)))

        if self.bottom_chart_mode == "sgen":
            sgen0 = max(float(self.iso_model.s_gen_dot_W_per_K(self.iso_cfg.T1_init, self.iso_cfg.T2_init)), 0.15)
            ref_max = max(float(np.max(self.iso_ref_traj["s_gen_dot"])) if self.iso_ref_traj else 0.0, sgen0)
            ax2.axhline(0.0, color=ACCENT, lw=1.0, ls=(0, (5, 3)), alpha=0.85)
            if self.iso_ref_traj:
                ax2.plot(
                    self.iso_ref_traj["t"],
                    self.iso_ref_traj["s_gen_dot"],
                    color=ADIAB,
                    lw=1.4,
                    ls="--",
                    alpha=0.75,
                    label="對照路徑 dS_gen/dt",
                )
            (l_sgen,) = ax2.plot(
                [], [], color=ACCENT, lw=2.3, label="目前 dS_gen/dt = kT·(T1-T2)²/(T1·T2) >= 0"
            )
            _title(ax2, "熵產生率 dS_gen/dt —— 正比於溫度梯度平方 (ΔT)²，恆正並於平衡歸零")
            ax2.set_ylabel("熵產生率 dS_gen/dt (W/K)")
            ax2.set_ylim(-ref_max * 0.10, ref_max * 1.18)
            ax2.legend(loc="upper right", frameon=False, fontsize=7.5, labelcolor=MUTED)
            self._art = {
                "dot1": self._ring(ax1),
                "trail1": trail1,
                "dot2": self._ring(ax2, mec=ACCENT),
                "l_sgen": l_sgen,
            }
        elif self.bottom_chart_mode == "indicator":
            ax2.axhline(0.0, color=LINE, lw=0.9)
            ax2.axhline(ds_max, color=ACCENT, lw=0.9, ls=(0, (5, 3)), alpha=0.8)
            (l_ok,) = ax2.plot([], [], color=ACCENT, lw=2.2, label="正確指標：系統總熵變 ΔS_sys (>=0 單調上升)")
            (l_bad,) = ax2.plot([], [], color=HOT, lw=1.6, ls="--", label="死背陷阱：誤套定溫定壓 -ΔG_sys/T_eq (反而變負!)")
            _title(ax2, f"正確指標 vs. 死背誤用指標（預估平衡 {t_eq:.1f} s，視窗 {t_end:.1f} s）")
            ax2.set_ylabel("指標變化量 (J/K)")
            eq_ev = self.iso_model.evaluate(eq["T_eq"], eq["T_eq"])
            y_hi = max(ds_max, float(eq_ev["misused_val"]), 1.0) * 1.35
            y_lo = min(0.0, float(eq_ev["misused_val"]), -0.8) * 1.35 - 0.3
            ax2.set_ylim(y_lo, y_hi)
            ax2.legend(loc="best", frameon=False, fontsize=7.4, labelcolor=MUTED)
            self._art = {"dot1": self._ring(ax1), "trail1": trail1, "l_ok": l_ok, "l_bad": l_bad}
        else:
            ax2.axhline(eq["T_eq"], color=ACCENT, lw=0.9, ls=(0, (5, 3)))
            ax2.annotate(
                f"熱平衡 T_eq = {eq['T_eq']:.0f} K (v_rms = {eq['v_rms_eq']:.0f} m/s)",
                xy=(t_end * 0.99, eq["T_eq"]),
                xytext=(-4, 5),
                textcoords="offset points",
                ha="right",
                color=ACCENT,
                fontsize=7.6,
            )
            (l_t1,) = ax2.plot([], [], color=HOT, lw=2.1, label="左室溫度 T1(t)")
            (l_t2,) = ax2.plot([], [], color=COLD, lw=2.1, label="右室溫度 T2(t)")
            _title(ax2, f"兩室溫度與分子動能收斂平台（預估平衡 {t_eq:.1f} s）")
            ax2.set_ylabel("溫度 T (K)")
            lo = min(self.iso_cfg.T1_init, self.iso_cfg.T2_init, eq["T_eq"]) * 0.82
            hi = max(self.iso_cfg.T1_init, self.iso_cfg.T2_init, eq["T_eq"]) * 1.14
            ax2.set_ylim(lo, hi)
            ax2.legend(loc="lower right", frameon=False, fontsize=7.8, labelcolor=MUTED)
            self._art = {"dot1": self._ring(ax1), "trail1": trail1, "l_t1": l_t1, "l_t2": l_t2}

        ax2.set_xlabel("時間 t (秒)")
        self.fig.subplots_adjust(left=0.13, right=0.96, top=0.93, bottom=0.10, hspace=0.56)

    def _axes_isobaric(self) -> None:
        """建立系統二右側上下兩張圖軸、5τ 平衡線、谷底參考線與低/高阻尼對照虛線。"""
        ax1 = self.fig.add_subplot(2, 1, 1)
        ax2 = self.fig.add_subplot(2, 1, 2)
        _style(ax1)
        _style(ax2)

        vb = self.cp_model.volume_bounds()
        ts = self.cp_model.time_scales()
        t_eq, t_end = ts["t_eq"], ts["t_end"]
        veq = self.cp_model.V_eq
        psi0 = max(self.cp_model.total_availability_J(self.cp_V0, 0.0) / 1000.0, 0.15)

        # 上圖：時間 t 對吉布斯總可用能 Ψ(t) = ΔΦ_G(V) + Ek
        ax1.set_xlim(0.0, t_end * 1.02)
        ax1.axvspan(t_eq, t_end * 1.02, color=ACCENT, alpha=0.07)
        ax1.axvline(t_eq, color=ACCENT, lw=1.0, ls=(0, (4, 3)))
        ax1.axhline(0.0, color=ACCENT, lw=1.0, ls=(0, (5, 3)), alpha=0.85)
        ax1.annotate(
            f"平衡谷底 Ψ = 0 (V_eq = {veq:.1f} L, P = {self.cp_cfg.P_ext_kpa:.0f} kPa)",
            xy=(t_end * 0.99, 0.0),
            xytext=(-4, 6),
            textcoords="offset points",
            ha="right",
            color=ACCENT,
            fontsize=7.6,
        )
        if self.cp_ref_traj:
            ax1.plot(
                self.cp_ref_traj["t"],
                self.cp_ref_traj["Psi"],
                color=ADIAB,
                lw=1.6,
                ls="--",
                alpha=0.85,
                label=self.cp_ref_label,
            )
        (trail_phi,) = ax1.plot([], [], color=MUTED, lw=1.2, ls=":", alpha=0.8, label="純狀態吉布斯位勢 ΔΦ_G(V)")
        (trail1,) = ax1.plot(
            [],
            [],
            color=WARN,
            lw=2.3,
            zorder=7,
            label=f"目前總可用能 Ψ=ΔΦ_G+Ek (阻尼 ζ={self.cp_cfg.damping_ratio:.2f})",
        )
        _title(ax1, "時間 vs 吉布斯可用能 Ψ(t) —— 不同動量阻尼皆單調掉進同一谷底 0")
        ax1.set_xlabel("時間 t (秒)")
        ax1.set_ylabel("吉布斯可用能偏離量 (kJ)")
        ax1.set_ylim(-psi0 * 0.12, psi0 * 1.25)
        ax1.legend(loc="upper right", frameon=False, fontsize=7.3, labelcolor=MUTED)

        ax2.set_xlim(0.0, t_end * 1.02)
        ax2.axvspan(t_eq, t_end * 1.02, color=ACCENT, alpha=0.07)
        ax2.axvline(t_eq, color=ACCENT, lw=1.0, ls=(0, (4, 3)))
        right_m = 0.96

        if self.bottom_chart_mode == "sgen":
            cur_sim = self.cp_model.simulate_trajectory(self.cp_V0, t_end=t_end)
            s_peak = max(
                float(np.max(cur_sim["s_gen_dot"])),
                float(np.max(self.cp_ref_traj["s_gen_dot"])) if self.cp_ref_traj else 0.0,
                0.08,
            )
            ax2.axhline(0.0, color=ACCENT, lw=1.0, ls=(0, (5, 3)), alpha=0.85)
            if self.cp_ref_traj:
                ax2.plot(
                    self.cp_ref_traj["t"],
                    self.cp_ref_traj["s_gen_dot"],
                    color=ADIAB,
                    lw=1.4,
                    ls="--",
                    alpha=0.75,
                    label="對照路徑 dS_gen/dt",
                )
            (l_sgen,) = ax2.plot(
                [], [], color=ACCENT, lw=2.3, label="目前 dS_gen/dt = (c / T0)·v_p² >= 0 (動量耗散)"
            )
            _title(ax2, "熵產生率 dS_gen/dt —— 正比於器壁速度梯度平方 (v_p)²，每波運動皆耗散可用能")
            ax2.set_ylabel("熵產生率 dS_gen/dt (W/K)")
            ax2.set_ylim(-s_peak * 0.10, s_peak * 1.20)
            ax2.legend(loc="upper right", frameon=False, fontsize=7.4, labelcolor=MUTED)
            self._art = {
                "dot1": self._ring(ax1),
                "trail1": trail1,
                "trail_phi": trail_phi,
                "dot2": self._ring(ax2, mec=ACCENT),
                "l_sgen": l_sgen,
            }
        elif self.bottom_chart_mode == "indicator":
            mis_eq = (
                self.cp_cfg.n_mol
                * 8.314462618
                * self.cp_cfg.T_bath
                * math.log(max(veq, 0.5) / max(self.cp_V0, 0.5))
                / 1000.0
            )
            ax2.axhline(0.0, color=LINE, lw=1.0)
            (l_psi,) = ax2.plot([], [], color=ACCENT, lw=2.2, label="正確指標：總可用能 Ψ = ΔΦ_G + Ek (嚴格單調遞減→0)")
            (l_bad,) = ax2.plot([], [], color=HOT, lw=1.6, ls="--", label="死背陷阱：誤看氣體自身熵 T0·ΔS_sys (隨體積震盪起伏)")
            _title(ax2, f"正確平衡指標 vs. 誤用指標（預估平衡 {t_eq:.1f} s，視窗 {t_end:.1f} s）")
            ax2.set_ylabel("能量指標 (kJ)")
            y_hi = max(psi0, mis_eq, 0.4) * 1.32
            y_lo = min(-0.25, mis_eq * 1.25, -psi0 * 0.35)
            ax2.set_ylim(y_lo, y_hi)
            ax2.legend(loc="center right", frameon=False, fontsize=7.4, labelcolor=MUTED)
            self._art = {"dot1": self._ring(ax1), "trail1": trail1, "trail_phi": trail_phi, "l_psi": l_psi, "l_bad": l_bad}
        else:
            cur_sim = self.cp_model.simulate_trajectory(self.cp_V0, t_end=t_end)
            vp_max = max(float(np.max(np.abs(cur_sim["vp"]))), 3.0) * 1.25
            ax2.axhline(veq, color=ACCENT, lw=1.0, ls=(0, (5, 3)))
            (l_V,) = ax2.plot([], [], color=HOT, lw=2.1, label="活塞體積 V(t) [L]")
            axr2 = ax2.twinx()
            (l_vp,) = axr2.plot([], [], color=ADIAB, lw=1.5, ls="--", label="活塞速度 v_p(t) [L/s]")
            for s in axr2.spines.values():
                s.set_visible(False)
            axr2.tick_params(colors=MUTED, labelsize=8, length=3)
            axr2.set_ylabel("活塞速度 v_p (L/s, 虛線)", color=ADIAB, fontsize=8.0)
            axr2.set_ylim(-vp_max, vp_max)
            _title(ax2, f"活塞體積 V(t) 與速度梯度 v_p(t) 收斂平台（預估平衡 {t_eq:.1f} s）")
            ax2.set_ylabel("體積 V (L)")
            ax2.set_ylim(vb["V_min"] * 0.85, vb["V_max"] * 1.05)
            ax2.legend(loc="lower right", frameon=False, fontsize=7.6, labelcolor=MUTED)
            self._art = {"dot1": self._ring(ax1), "trail1": trail1, "trail_phi": trail_phi, "l_V": l_V, "l_vp": l_vp}
            right_m = 0.87

        ax2.set_xlabel("時間 t (秒)")
        self.fig.subplots_adjust(left=0.13, right=right_m, top=0.93, bottom=0.10, hspace=0.56)

    # =======================================================================
    # 【區塊 9】中央 tk.Canvas 實驗裝置與分子／活塞動態繪圖
    #   - 共通卡片：三大定律消元卡、時間進度條與三顆平衡檢核燈、底部梯度互通通則卡
    #   - 系統一：雙隔間冷熱漸層、24×2 顆分子反射運動、中央導熱箭頭
    #   - 系統二：等溫氣缸與可動活塞、38 顆分子運動、內外壓箭頭與黃色黏滯剪力箭頭
    # =======================================================================
    def _draw_equation_card(self, c: tk.Canvas, cw: int, line1: str, line2: str) -> int:
        """繪製畫布上方的邊界條件與熱力學消元公式卡片。"""
        card_w = max(280, cw - 36)
        y_card = 72
        t1 = c.create_text(30, y_card + 6, text=line1, anchor="nw", width=card_w - 18,
                           fill=ACCENT, font=(UI_FONT, 8, "bold"))
        b1 = c.bbox(t1)
        y2 = (b1[3] + 4) if b1 else (y_card + 24)
        t2 = c.create_text(30, y2, text=line2, anchor="nw", width=card_w - 18,
                           fill=TEXT, font=(UI_FONT, 8))
        b2 = c.bbox(t2)
        card_h = max(48, ((b2[3] + 7) - y_card) if b2 else 56)
        rect = c.create_rectangle(20, y_card, 20 + card_w, y_card + card_h, fill=PANEL, outline=LINE, width=1)
        bar = c.create_rectangle(20, y_card, 23, y_card + card_h, fill=ACCENT, outline="")
        c.tag_lower(bar, t1)
        c.tag_lower(rect, bar)
        return y_card + card_h

    def _draw_progress_and_checks(
        self, c: tk.Canvas, x0: float, w: float, py: float, t_now: float, t_eq: float, t_end: float,
        is_eq: bool, checks: Sequence[tuple[bool, str]], bar_col: str,
    ) -> float:
        """繪製時間進度條（標記 5τ 預估平衡線）與三顆即時平衡檢核燈。"""
        frac_now = min(1.0, t_now / max(t_end, 1e-6))
        frac_eq = min(1.0, t_eq / max(t_end, 1e-6))
        c.create_text(x0, py, text=f"時間進度  {t_now:.1f} / {t_end:.1f} 秒", anchor="w", fill=MUTED, font=(UI_FONT, 8))
        c.create_text(x0 + w, py, text=f"預估平衡線 {t_eq:.1f} 秒", anchor="e", fill=ACCENT, font=(UI_FONT, 8))
        c.create_rectangle(x0, py + 12, x0 + w, py + 17, fill=LINE, outline="")
        c.create_rectangle(x0, py + 12, x0 + w * frac_now, py + 17, fill=ACCENT if is_eq else bar_col, outline="")
        x_eq_bar = x0 + w * frac_eq
        c.create_line(x_eq_bar, py + 9, x_eq_bar, py + 20, fill=ACCENT, width=2)

        cy = py + 34
        for idx, (ok, label) in enumerate(checks):
            ry = cy + idx * 19
            c.create_oval(x0, ry - 4, x0 + 8, ry + 4, fill=ACCENT if ok else DIM, outline="")
            c.create_text(x0 + 15, ry, text=label, anchor="w",
                          fill=ACCENT if ok else MUTED, font=(UI_FONT, 8, "bold" if ok else "normal"))
        return cy + len(checks) * 19 + 8

    def _draw_interchangeability_card(self, c: tk.Canvas, cw: int, y_top: float, text: str) -> None:
        """繪製畫布最底部的「溫度／濃度／動量梯度互通通則」紫色說明卡。"""
        card_w = max(280, cw - 36)
        y0 = max(y_top, 460)
        txt_id = c.create_text(
            30, y0 + 7, text=text, anchor="nw", width=card_w - 20, fill=MUTED, font=(UI_FONT, 8)
        )
        bb = c.bbox(txt_id)
        card_h = max(36, ((bb[3] + 7) - y0) if bb else 42)
        rect = c.create_rectangle(20, y0, 20 + card_w, y0 + card_h, fill=PANEL, outline=LINE, width=1)
        bar = c.create_rectangle(20, y0, 23, y0 + card_h, fill=ADIAB, outline="")
        c.tag_lower(bar, txt_id)
        c.tag_lower(rect, bar)

    def _draw_isolated_canvas(self, ev: dict) -> None:
        """繪製系統一（剛性絕熱雙隔間）完整實驗裝置、分子熱運動與導熱箭頭。"""
        c = self.canvas
        c.delete("all")
        cw, ch = max(c.winfo_width(), 350), max(c.winfo_height(), 500)
        is_eq = bool(ev["is_equilibrated"])

        if self.iso_t <= 1e-4:
            sub = f"初態 (t = 0)：兩室存在溫差 ΔT = {ev['dT']:+.0f} K｜預估約 {ev['t_eq']:.1f} 秒達成熱平衡"
            sc = WARN
        elif is_eq:
            sub = f"已達熱平衡：兩室同為 {ev['T_eq']:.0f} K（分子 v_rms = {ev['v_eq']:.0f} m/s），溫差歸零、總熵停在山頂"
            sc = ACCENT
        else:
            sub = "導熱進行中：熱側快分子透過隔板傳遞動能給冷側慢分子，dS_gen/dt ∝ (ΔT)² 推動總熵上升"
            sc = MUTED

        c.create_text(20, 22, text="系統一：剛性絕熱雙隔間（孤立看 S｜溫度梯度）", anchor="w", fill=TEXT, font=(UI_FONT, 12, "bold"))
        c.create_text(20, 38, text=sub, anchor="nw", width=max(260, cw - 36), fill=sc, font=(UI_FONT, 8))
        card_bot = self._draw_equation_card(
            c,
            cw,
            "邊界限制：外牆絕熱 (δQ=0)、剛性定容 (δW=0)、定莫耳 (n1=n2=1 mol) ⇒ 看系統總熵 S",
            "傅立葉導熱 Q_dot = k_T(T1-T2) ⇒ 熵產生率 dS_gen/dt = dS_sys/dt = k_T·(T1-T2)²/(T1·T2) >= 0",
        )

        bw = min(cw - 48, 372)
        bh = 128
        x0 = (cw - bw) / 2
        y0 = max(card_bot + 28, ch * 0.40 - bh / 2)
        mid = x0 + bw / 2

        c.create_rectangle(x0 - 7, y0 - 7, x0 + bw + 7, y0 + bh + 7, fill=PANEL_HI, outline=LINE, width=1)
        c.create_text(x0, y0 - 16, text="剛性絕熱外牆 (Q = 0, W = 0)", anchor="w", fill=MUTED, font=(UI_FONT, 8))
        c.create_text(x0 + bw, y0 - 16, text="中央導熱隔板（定莫耳不透氣）", anchor="e", fill=ACCENT, font=(UI_FONT, 8))

        def gas_col(T: float) -> str:
            return mix(BG, mix(COLD, HOT, (T - 180.0) / 480.0), 0.38)

        c.create_rectangle(x0, y0, mid, y0 + bh, fill=gas_col(ev["T1"]), outline=WALL, width=2)
        c.create_rectangle(mid, y0, x0 + bw, y0 + bh, fill=gas_col(ev["T2"]), outline=WALL, width=2)

        # 依氣體動力論 v_rms ∝ sqrt(T) 驅動左右兩室分子運動快慢（每室固定 24 顆代表 1.00 mol）
        for side_i, (clk, T_s, xa, xb) in enumerate(
            ((self._clock_L, ev["T1"], x0 + 8, mid - 8), (self._clock_R, ev["T2"], mid + 8, x0 + bw - 8))
        ):
            off = 0 if side_i == 0 else 24
            cnt = 24
            dx = 1.0 - np.abs(((self._px0[off : off + cnt] + self._pvx[off : off + cnt] * clk) % 2.0) - 1.0)
            dy = 1.0 - np.abs(((self._py0[off : off + cnt] + self._pvy[off : off + cnt] * clk) % 2.0) - 1.0)
            dcol = mix(mix(COLD, HOT, (T_s - 180.0) / 480.0), "#ffffff", 0.34)
            for j in range(cnt):
                px = xa + dx[j] * max(xb - xa, 4)
                py = y0 + 8 + dy[j] * (bh - 16)
                c.create_oval(px - 2.3, py - 2.3, px + 2.3, py + 2.3, fill=dcol, outline="")

        # 中央不透氣導熱金屬板與熱流箭頭
        c.create_line(mid, y0, mid, y0 + bh, fill=ACCENT, width=3.2)
        qd = float(ev["q_dot"])
        if abs(qd) > 8.0:
            qy = y0 + bh / 2
            qa, qb = (mid - 26, mid + 26) if qd > 0 else (mid + 26, mid - 26)
            c.create_line(qa, qy, qb, qy, fill=WARN, width=2.5, arrow=tk.LAST, arrowshape=(7, 8, 3))
            c.create_text(mid, qy - 14, text=f"導熱 {abs(qd):.0f} W", fill=WARN, font=(UI_FONT, 8, "bold"))

        c1 = HOT if ev["T1"] >= ev["T2"] else COLD
        c2 = COLD if ev["T1"] >= ev["T2"] else HOT
        if is_eq:
            c1 = c2 = ACCENT
        c.create_text(
            x0 + 2, y0 + bh + 18,
            text=f"左：{ev['T1']:.0f} K (v_rms = {ev['v1']:.0f} m/s)",
            anchor="w", fill=c1, font=(UI_FONT, 8, "bold"),
        )
        c.create_text(
            x0 + bw - 2, y0 + bh + 18,
            text=f"右：{ev['T2']:.0f} K (v_rms = {ev['v2']:.0f} m/s)",
            anchor="e", fill=c2, font=(UI_FONT, 8, "bold"),
        )

        checks = [
            (bool(ev["t_ok"]), f"溫度梯度消失 T1 = T2（目前溫差 {abs(ev['dT']):.1f} K）"),
            (bool(ev["v_ok"]), f"兩室分子方均根速率相等（差距 {ev['err_v']*100:.1f}%）"),
            (bool(ev["s_ok"]), f"系統總熵爬上山頂（達成率 {ev['s_ratio']*100:.1f}%）"),
        ]
        bot_y = self._draw_progress_and_checks(
            c, x0, bw, y0 + bh + 42, self.iso_t, float(ev["t_eq"]), float(ev["t_end"]), is_eq, checks, HOT
        )
        self._draw_interchangeability_card(
            c,
            cw,
            bot_y + 10,
            "梯度互通通則：外在邊界決定平衡看 S；本頁以「溫度梯度 (ΔT)²」示範 dS_gen/dt >= 0，若在孤立系統中換成「濃度／壓差梯度 (ΔP)²」或「動量摩擦梯度 (Δv)²」，同樣會驅使總熵爬上山頂。",
        )

    def _draw_isobaric_canvas(self, ev: dict) -> None:
        """繪製系統二（定壓恆溫可動活塞）完整氣缸裝置、分子運動、壓力與黏滯剪力箭頭。"""
        c = self.canvas
        c.delete("all")
        cw, ch = max(c.winfo_width(), 350), max(c.winfo_height(), 500)
        is_eq = bool(ev["is_equilibrated"])
        f = int(ev["force_dir"])
        vp = float(ev["v_p"])

        if self.cp_t <= 1e-4:
            sub = f"初態 (t = 0)：內外壓不等｜預估約 {ev['t_eq']:.1f} 秒後動量耗散完畢達力學平衡"
            sc = WARN
        elif is_eq:
            obs = f"{self.cp_obs_t:.2f}秒" if self.cp_obs_t is not None else f"{self.cp_t:.2f}秒"
            sub = f"已達定溫定壓平衡（{obs}停穩）：P = P0、速度梯度 v_p = 0，停在吉布斯能量谷底"
            sc = ACCENT
        elif abs(vp) > 0.25 and ((f > 0 and vp > 0) or (f < 0 and vp < 0)):
            sub = "壓差加速運動中：活塞與靜止器壁間產生速度梯度，黏滯剪力 -c·v_p 持續耗散可用能"
            sc = HOT if vp > 0 else COLD
        else:
            sub = "慣性越過平衡點：反向壓差與器壁黏滯阻力共同消耗動能，dS_gen/dt ∝ (v_p)² >= 0"
            sc = WARN

        c.create_text(20, 22, text="系統二：定壓恆溫活塞（定壓看 G｜動量梯度）", anchor="w", fill=TEXT, font=(UI_FONT, 12, "bold"))
        c.create_text(20, 38, text=sub, anchor="nw", width=max(260, cw - 36), fill=sc, font=(UI_FONT, 8))
        card_bot = self._draw_equation_card(
            c,
            cw,
            "邊界限制：密閉等溫 (T=T0, dU=0)、活塞受定外壓 P0 (δW=-P0·dV) ⇒ 看吉布斯可用能 G",
            "器壁黏滯速度梯度阻力 F = -c·v_p ⇒ d(ΔΦ_G+Ek)/dt = -c·v_p² = -T0·(dS_gen/dt) <= 0",
        )

        L = min(cw - 140, 340)
        H = 108
        xl = (cw - L) / 2 - 22
        yt = max(card_bot + 40, ch * 0.41 - H / 2)
        yb = yt + H
        ym = (yt + yb) / 2
        vs = max(float(ev["V_eq"]) * 2.15, 45.0)
        i0, i1 = xl + 6, xl + L - 6

        def vx(v: float, clamp: bool = True) -> float:
            frac = v / vs
            if clamp:
                frac = min(1.0, max(0.05, frac))
            return i0 + frac * (i1 - i0)

        xp = vx(float(ev["V"]))
        xe = vx(float(ev["V_eq"]))
        T0 = float(ev["T0"])
        gas = mix(COLD, HOT, (T0 - 220.0) / 480.0)
        c.create_rectangle(xl + 2, yt + 2, xp, yb - 2, fill=mix(BG, gas, 0.36), outline="")

        dx = 1.0 - np.abs(((self._px0[:38] + self._pvx[:38] * self._clock_P) % 2.0) - 1.0)
        dy = 1.0 - np.abs(((self._py0[:38] + self._pvy[:38] * self._clock_P) % 2.0) - 1.0)
        gw = max(xp - xl - 14, 4)
        dcol = mix(gas, "#ffffff", 0.35)
        for i in range(len(dx)):
            px, py = xl + 7 + dx[i] * gw, yt + 8 + dy[i] * (H - 16)
            c.create_oval(px - 2.2, py - 2.2, px + 2.2, py + 2.2, fill=dcol, outline="")

        c.create_rectangle(xe, yt + 4, xe + 9, yb - 4, fill="", outline=ACCENT, width=1.6, dash=(4, 3))
        c.create_text(xe + 4, yt - 30, text="平衡體積 V_eq", fill=ACCENT, font=(UI_FONT, 8, "bold"))

        c.create_line(xl, yt, xl + L, yt, fill=WALL, width=3)
        c.create_line(xl, yb, xl + L, yb, fill=WALL, width=3)
        c.create_line(xl, yt, xl, yb, fill=WALL, width=3)

        pfill = ACCENT if is_eq else "#a3a9b4"
        c.create_rectangle(xp, yt + 3, xp + 10, yb - 3, fill=pfill, outline="")
        rod_end = xl + L + 30
        c.create_rectangle(xp + 10, ym - 3, rod_end, ym + 3, fill="#7b828e", outline="")

        # 器壁潤滑層黏滯摩擦箭頭（直觀標示速度梯度剪力 -c·v_p 與運動方向相反！）
        if abs(vp) > 0.35:
            fa, fb = (xp + 22, xp - 14) if vp > 0 else (xp - 12, xp + 24)
            c.create_line(fa, yt + 9, fb, yt + 9, fill=WARN, width=2.0, arrow=tk.LAST, arrowshape=(6, 7, 3))
            c.create_line(fa, yb - 9, fb, yb - 9, fill=WARN, width=2.0, arrow=tk.LAST, arrowshape=(6, 7, 3))
            c.create_text(xp + 5, yb - 20, text="黏滯剪力 -c·v_p", fill=WARN, font=(UI_FONT, 7, "bold"))

        step = 10 if vs <= 75 else 20
        for v in range(0, int(vs) + 1, step):
            xr = vx(v, clamp=False)
            c.create_line(xr, yt - 5, xr, yt - 9, fill=MUTED)
            c.create_text(xr, yt - 17, text=str(v), fill=MUTED, font=(NUM_FONT, 8))
        c.create_text(xl - 8, yt - 17, text="V(L)", anchor="e", fill=MUTED, font=(UI_FONT, 8))

        base_len = 42.0
        pr = float(ev["P"]) / max(float(ev["P0"]), 1.0)
        glen = min(max(16.0, min(76.0, base_len * pr)), max(14.0, xp - xl - 8.0))
        c.create_line(xp - glen, ym, xp - 2, ym, fill=HOT, width=3.2, arrow=tk.LAST, arrowshape=(8, 9, 4))
        c.create_text(max(xl + 28, xp - glen / 2 - 4), ym - 15, text=f"內壓 {ev['P']:.0f}", fill=HOT, font=(UI_FONT, 8, "bold"))

        ext_s = rod_end + base_len + 4
        c.create_line(ext_s, ym, rod_end + 3, ym, fill=COLD, width=3.2, arrow=tk.LAST, arrowshape=(8, 9, 4))
        c.create_text(ext_s, ym - 15, text=f"外壓 {ev['P0']:.0f}", anchor="e", fill=COLD, font=(UI_FONT, 8, "bold"))

        plate_y = yb + 10
        c.create_rectangle(xl, plate_y, xl + L, plate_y + 10, fill=mix(BG, HOT, 0.48), outline="")
        c.create_text(
            xl, plate_y + 24,
            text=f"恆溫 {ev['T0']:.0f}K (v_rms={ev['v_rms']:.0f}m/s)",
            anchor="w", fill=MUTED, font=(UI_FONT, 8),
        )
        vp_disp = 0.0 if abs(vp) < 0.005 else vp
        vel_lbl = "速度梯度 v_p = 0" if is_eq else f"速度 v_p = {vp_disp:+.1f} L/s"
        c.create_text(
            xl + L, plate_y + 24, text=vel_lbl, anchor="e",
            fill=ACCENT if is_eq else WARN, font=(UI_FONT, 8, "bold" if not is_eq else "normal"),
        )

        checks = [
            (bool(ev["p_ok"]), f"內外壓力相等 P = P0（目前壓差 {ev['err_P']*100:.1f}%）"),
            (bool(ev["vel_ok"]), f"動量／速度梯度歸零 v_p = 0（目前 {vp_disp:+.2f} L/s）"),
            (bool(ev["psi_ok"]), f"停在吉布斯能量谷底（殘餘可用能 {ev['psi_res']*100:.1f}%）"),
        ]
        bot_y = self._draw_progress_and_checks(
            c, xl, L, plate_y + 44, self.cp_t, float(ev["t_eq"]), float(ev["t_end"]), is_eq, checks, HOT
        )
        self._draw_interchangeability_card(
            c,
            cw,
            bot_y + 10,
            "梯度互通通則：外在邊界決定平衡看 G；本頁以活塞器壁「動量／速度梯度 (v_p)²」示範 dS_gen/dt >= 0，若在定溫定壓系統中換成「溫度梯度 (ΔT)²」或「濃度擴散梯度」，同樣會單調掉進吉布斯谷底。",
        )

    # =======================================================================
    # 【區塊 10】每幀畫面同步刷新 (_redraw) 與 35 ms 動畫定時主迴圈 (_tick)
    #   - _redraw()：只用 set_data() + draw_idle() 填入最新歷史陣列，不重建座標軸維持流暢
    #   - _tick()：依 √(T/300) 推進分子位移時鐘、呼叫 _advance_active()，達 t_end 自動暫停
    # =======================================================================
    def _redraw(self) -> None:
        """同步更新中央 Canvas 動畫、右側雙圖曲線資料與左側即時觀測數據表。"""
        if not self._ready or not self._art:
            return
        a = self._art
        if self.active_tab == "isolated":
            ev = self.iso_model.evaluate(self.iso_T1, self.iso_T2)
            self._draw_isolated_canvas(ev)
            a["dot1"].set_data([self.iso_t], [ev["dS_sys"]])
            a["trail1"].set_data(self.iso_hist["t"], self.iso_hist["dS"])
            if self.bottom_chart_mode == "sgen":
                a["dot2"].set_data([self.iso_t], [ev["s_gen_dot"]])
                a["l_sgen"].set_data(self.iso_hist["t"], self.iso_hist["sgen"])
            elif self.bottom_chart_mode == "indicator":
                a["l_ok"].set_data(self.iso_hist["t"], self.iso_hist["dS"])
                a["l_bad"].set_data(self.iso_hist["t"], self.iso_hist["mis"])
            else:
                a["l_t1"].set_data(self.iso_hist["t"], self.iso_hist["T1"])
                a["l_t2"].set_data(self.iso_hist["t"], self.iso_hist["T2"])

            self.ro_iso.update_values({
                "t": f"{self.iso_t:.1f} / {ev['t_eq']:.1f} s",
                "T": f"{ev['T1']:.0f} / {ev['T2']:.0f} K",
                "v": f"{ev['v1']:.0f} / {ev['v2']:.0f} m/s",
                "dT": f"{ev['dT']:+.0f} K / {ev['q_dot']:+.0f} W",
                "sgen": f"{ev['s_gen_dot']:.3f} W/K",
                "S": f"{ev['dS_sys']:+.2f} J/K",
            }, colors={
                "T": ACCENT if ev["t_ok"] else TEXT,
                "v": ACCENT if ev["v_ok"] else TEXT,
                "sgen": ACCENT if ev["t_ok"] else WARN,
                "S": ACCENT if ev["s_ok"] else TEXT,
            })
        else:
            ev = self.cp_model.evaluate(self.cp_V, self.cp_vp, self.cp_V0)
            self._draw_isobaric_canvas(ev)
            a["dot1"].set_data([self.cp_t], [ev["psi_kJ"]])
            a["trail1"].set_data(self.cp_hist["t"], self.cp_hist["psi"])
            a["trail_phi"].set_data(self.cp_hist["t"], self.cp_hist["phi"])
            if self.bottom_chart_mode == "sgen":
                a["dot2"].set_data([self.cp_t], [ev["s_gen_dot"]])
                a["l_sgen"].set_data(self.cp_hist["t"], self.cp_hist["sgen"])
            elif self.bottom_chart_mode == "indicator":
                a["l_psi"].set_data(self.cp_hist["t"], self.cp_hist["psi"])
                a["l_bad"].set_data(self.cp_hist["t"], self.cp_hist["mis"])
            else:
                a["l_V"].set_data(self.cp_hist["t"], self.cp_hist["V"])
                a["l_vp"].set_data(self.cp_hist["t"], self.cp_hist["vp"])

            vp_ro = 0.0 if abs(ev["v_p"]) < 0.005 else float(ev["v_p"])
            self.ro_cp.update_values({
                "t": f"{self.cp_t:.1f} / {ev['t_eq']:.1f} s",
                "P": f"{ev['P']:.0f} / {ev['P0']:.0f} kPa",
                "V": f"{ev['V']:.1f} / {ev['V_eq']:.1f} L",
                "vp": f"{vp_ro:+.2f} L/s",
                "sgen": f"{ev['s_gen_dot']:.3f} W/K",
                "psi": f"{ev['psi_kJ']:.3f} kJ",
            }, colors={
                "P": ACCENT if ev["p_ok"] else TEXT,
                "V": ACCENT if ev["psi_ok"] else TEXT,
                "vp": ACCENT if ev["vel_ok"] else WARN,
                "sgen": ACCENT if ev["vel_ok"] else WARN,
                "psi": ACCENT if ev["psi_ok"] else TEXT,
            })

        self.mpl.draw_idle()

    def _tick(self) -> None:
        """每 35 ms 觸發一次的主動畫迴圈：推進分子時鐘與物理步進，並排程下一幀。"""
        if self.playing:
            m = self.speed
            # 依當下溫度之氣體動力論 v_rms ∝ sqrt(T) 獨立推進各室分子位移時鐘（避免溫度變化時畫面跳動）
            self._clock_L += 0.018 * m * math.sqrt(max(self.iso_T1, 80.0) / 300.0)
            self._clock_R += 0.018 * m * math.sqrt(max(self.iso_T2, 80.0) / 300.0)
            self._clock_P += 0.018 * m * math.sqrt(max(self.cp_cfg.T_bath, 80.0) / 300.0)
            self._advance_active(0.05 * m)
            if self._cur_time_remaining() <= 1e-5:
                self._toggle_play()
            self._redraw()
        self._after_id = self.root.after(35, self._tick)


# ===========================================================================
# 【區塊 11】命令列參數解析、自動截圖工具與主程式啟動入口 (main)
#   - 支援一般啟動 (python app.py)、指定分頁 (--tab isobaric) 與測試截圖 (--smoke-test / --capture-dir)
# ===========================================================================
def parse_args() -> argparse.Namespace:
    """解析命令列啟動參數（初始分頁、冒煙測試與自動截圖輸出路徑）。"""
    p = argparse.ArgumentParser(description="熱力學第二定律平衡指標與傳遞梯度模擬器（S 與 G 雙系統）")
    p.add_argument("--tab", choices=["isolated", "isobaric"], default="isolated")
    p.add_argument("--smoke-test", action="store_true")
    p.add_argument("--capture-dir", type=str, default=None)
    return p.parse_args()


def _grab(root: tk.Tk, path: str) -> None:
    """擷取目前主視窗畫面並存成 PNG（僅在指定 --capture-dir 時使用）。"""
    try:
        import ctypes
        from PIL import ImageGrab

        try:
            ctypes.windll.user32.SetProcessDPIAware()
        except Exception:
            pass
        root.update_idletasks()
        root.update()
        x, y = root.winfo_rootx(), root.winfo_rooty()
        ImageGrab.grab(bbox=(x, y, x + root.winfo_width(), y + root.winfo_height())).save(path)
    except Exception as exc:
        print(f"略過截圖 {path}: {exc}")


def main() -> None:
    """主程式入口：建立 Tk 視窗與 ThermoIndicatorApp，進入事件主迴圈或執行自動測試。"""
    args = parse_args()
    root = tk.Tk()
    app = ThermoIndicatorApp(root, initial_tab=args.tab)

    if not (args.smoke_test or args.capture_dir):
        root.mainloop()
        return

    from pathlib import Path

    out = Path(args.capture_dir) if args.capture_dir else None
    if out:
        out.mkdir(parents=True, exist_ok=True)
        for stale_name in ("ui_tab2_isochoric.png", "ui_tab3_isobaric.png"):
            stale_p = out / stale_name
            if stale_p.exists():
                try:
                    stale_p.unlink()
                except OSError:
                    pass
        root.attributes("-topmost", True)
    app.playing = False

    def shot(name: str) -> None:
        root.update()
        app.mpl.draw()
        root.update()
        if out:
            _grab(root, str(out / name))

    for tab_key, fname in (
        ("isolated", "ui_tab1_isolated.png"),
        ("isobaric", "ui_tab2_isobaric.png"),
    ):
        app.switch_tab(tab_key)
        app.playing = False
        while app._cur_time_remaining() > 1e-4:
            app._advance_active(0.06)
        app._redraw()
        shot(fname)

    if app._after_id is not None:
        root.after_cancel(app._after_id)
    root.destroy()
    print("UI smoke test passed")


if __name__ == "__main__":
    main()
