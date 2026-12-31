# 熱力學第二定律平衡判據與輸送梯度互動模擬器（ $S$ 與 $G$ 雙系統）

> **文件導覽**：本技術文件完整說明專題之 **(1) 程式功能與目的**、**(2) 主要原理與理論依據**、**(3) 安裝與使用方式**、**(4) 執行成果展示**、**(5) 程式架構說明** 與 **(6) 參考資料來源**。

---

## (1) 程式功能與目的

> **核心摘要**：本專案針對化工熱力學兩大核心平衡判據——**孤立系統之總熵極大化判據**（ $dS _ {\text{sys}} \ge 0$ ）與**定溫定壓環境下之吉布斯自由能／可用能極小化判據**（ $d\Psi \le 0$ ）——建立單相密閉理想氣體之非平衡動態模擬器，並分別耦合傅立葉熱傳導之**溫度梯度**與牛頓黏滯阻尼之**動量（速度）梯度**，定量驗證不可逆熵產生率恆為「傳遞梯度平方正定型式」（ $\dot{S} _ {\text{gen}} \ge 0$ ），同時闡明溫度、濃度、動量三大輸送梯度於熱力學平衡架構下之互通性。

### 1.1 開發背景、目的與系統設計

在《化工熱力學》學習過程中，初學者常僅記憶「自發過程滿足 $\Delta S \ge 0$ 或 $\Delta G \le 0$」之結論，卻忽略各判據背後嚴格的**邊界條件前提**，亦較難將靜態的「初態／終態狀態函數差值」與動態的「氣體動力論微觀分子運動」及「輸送現象傳遞速率」建立定量連結。為解決上述教學與理解痛點，本模擬器採取以下兩項核心架構設計：

1. **聚焦兩大典型邊界系統，同步建立「邊界條件錯置之誤用對照」**
   - 直接對照實驗與工程最常應用的兩類邊界：**完全隔絕外界之孤立邊界（以系統總熵 $S$ 極大化判定平衡）** 與 **接觸恆溫定壓環境之封閉邊界（以吉布斯可用能泛函 $\Psi$ 極小化判定平衡）**。
   - 系統內建「正確判據 vs. 邊界錯置誤用判據」同步運算機制（如於孤立導熱系統誤套定溫定壓判據 $-\Delta G _ {\text{sys}}/T _ {\text{eq}}$，或於定溫定壓活塞系統誤將氣體自身熵變 $T_0\Delta S _ {\text{sys}}$ 視為單調判據），以動態曲線定量揭示忽略邊界條件所導致之方向誤判。
2. **單一系統耦合單一純粹傳遞梯度，進而歸納「三大輸送梯度互通通則」**
   - **系統一（剛性絕熱雙隔間｜孤立系統看 $S$）**：固定兩室體積與莫耳數（無跨室質傳），單純聚焦**溫度梯度**驅動之跨隔板熱傳導，並藉由氣體動力論方均根速率 $v _ {\text{rms}}(T) = \sqrt{3RT/M}$ 即時驅動兩室粒子熱運動，驗證熵產生率正比於溫差平方 $(\Delta T)^2 \ge 0$。
   - **系統二（恆溫水槽＋定外壓可動活塞｜定溫定壓看 $G$）**：維持氣缸等溫 $T \equiv T_0$，單純聚焦內外壓差驅動活塞運動時，活塞側壁與靜止氣缸壁間潤滑薄層之**動量／速度梯度**黏滯耗散，驗證熵產生率正比於相對速度差平方 $(v_p - v _ {\text{wall}})^2 \ge 0$。
   - **梯度互通通則**：系統外在邊界條件唯一決定平衡目標泛函（ $S$ 或 $G$），而內部驅動非平衡鬆弛之不可逆熵產生機制，於任意平衡系統中皆可等效替換為溫度梯度、濃度（壓差）梯度或動量（速度）梯度。

### 1.2 主要功能規格

1. **系統一｜剛性絕熱雙隔間模擬（`IsolatedTwoChamberModel`）**
   - 提供「左熱右冷 ($600 / 240\ \text{K}$)」、「左冷右熱 ($240 / 600\ \text{K}$)」與「劇烈溫差 ($700 / 180\ \text{K}$)」快速初態設定及連續初溫滑桿，定量驗證正反溫差方向下 $(\pm\Delta T)^2$ 之熵產生率完全對稱且恆正。
   - 支援三段隔板熱傳導係數 $k_T \in \lbrace 1.2, 3.0, 9.0 \rbrace\ \text{W/K}$ 切換，右上圖同步繪製當前路徑與對照導熱路徑之總熵時間演化曲線 $\Delta S _ {\text{sys}}(t)$，驗證傳遞速率僅改變鬆弛時間尺度而不改變熱力學平衡極限 $\Delta S _ {\max}$。
2. **系統二｜定外壓恆溫可動活塞模擬（`IsobaricBathPistonModel`）**
   - 提供「高壓膨脹 ($P > P_0$)」與「低壓壓縮 ($P < P_0$)」非平衡釋放模式，支援調整恆溫水槽溫度 $T_0$、外部定壓 $P_0$ 與三段器壁黏滯阻尼比 $\zeta \in \lbrace 0.18, 0.38, 1.45 \rbrace$（涵蓋欠阻尼震盪至過阻尼單調收斂）。
   - 即時繪製吉布斯總可用能 $\Psi(t) = \Delta\Phi_G(V) + E_k$ 之單調遞減軌跡與速度梯度平方熵產生率脈衝 $\dot{S} _ {\text{gen}}(t)$，直觀呈現慣性擺動過程中動能經由器壁黏滯剪力不可逆耗散之動態行為。
3. **多視角動態圖表切換與定量收斂檢核面板**
   - 右下圖支援即時切換「**梯度平方熵產生**」、「**正確 vs 誤用**」與「**物理量收斂**」三種分析視角；中央實驗畫布整合三大平衡消元式卡、 $5\tau$ 整定時間進度條與三項無因次複合平衡檢核燈號。

---

## (2) 主要原理與理論依據

### 2.1 控制體積三大平衡方程與邊界判據推導

本模型採用**集總參數（Lumped-Parameter）與局部熱力學平衡（Local Thermodynamic Equilibrium, LTE）假設**，以單相密閉無化學反應之單原子理想氣體（氬氣 Argon 為基準物種， $PV = nRT$）為工作流體。對任意封閉控制體積（莫耳守恆 $dn _ {\text{tot}} = 0$），聯立第一定律能量平衡（含巨觀運動動能 $E_k$）與第二定律熵平衡（與恆溫熱源 $T_0$ 交換熱量 $\delta Q$、受定外壓 $P_0$ 邊界作功）：

$$
dU + dE_k = \delta Q + \delta W, \qquad dS = \frac{\delta Q}{T_0} + \delta S_{\text{gen}}, \qquad \delta S_{\text{gen}} \ge 0
$$

將兩式聯立消去邊界熱傳項 $\delta Q = T_0 \, dS - T_0 \, \delta S _ {\text{gen}}$ 後，依外在邊界限制條件可嚴格導出兩類單調判據：

#### 1. 剛性絕熱孤立邊界（ $\delta Q = 0,\ \delta W = 0,\ dE_k = 0$ ） $\rightarrow$ 總熵極大化判據

$$
dU_{\text{tot}} = 0, \qquad dS_{\text{sys}} = \delta S_{\text{gen}} \ge 0
$$

系統總內能嚴格守恆，總熵隨內部不可逆過程單調不減；當且僅當內部傳遞梯度消失（ $\dot{S} _ {\text{gen}} = 0$ ）時， $S _ {\text{sys}}$ 達唯一全域極大值， $(\delta S) _ {U, V, n} = 0$。

#### 2. 定溫定外壓封閉邊界（氣體維持等溫 $T \equiv T_0 \implies dU = 0$，外壓邊界功 $\delta W = -P_0 \, dV$ ） $\rightarrow$ 吉布斯可用能極小化判據

由於環境溫度 $T_0$ 與外壓 $P_0$ 為定值，可移入微分算子內，定義相對於力學與熱力學平衡態 $V _ {\text{eq}} = nRT_0/P_0$ 之等溫吉布斯位勢偏離泛函 $\Delta\Phi_G(V) \equiv (U + P_0 V - T_0 S) - (U + P_0 V _ {\text{eq}} - T_0 S _ {\text{eq}})$，以及含活塞動能之總可用能（Availability） $\Psi \equiv \Delta\Phi_G(V) + E_k$：

$$
d\Psi = d(\Delta\Phi_G + E_k) = -T_0 \, \delta S_{\text{gen}} \le 0
$$

在非平衡演化全過程中， $\Psi(t)$ 嚴格單調遞減；當活塞動能耗散完畢並靜止於 $P = P_0,\ T = T_0,\ E_k = 0$ 時， $\Phi_G$ 與熱力學狀態函數吉布斯自由能 $G \equiv U + PV - TS$ 完全重合，達全域極小值 $(dG) _ {T_0, P_0, n} = 0$。

#### 關鍵符號與物理變數定義表

| 符號 | 物理意義 | 單位 | 程式對應變數／常數 |
| :--- | :--- | :---: | :--- |
| $R$ | 理想氣體常數（ $8.314462618$ ） | $\text{J/(mol}\cdot\text{K)}$ | `R_GAS`（利用 $1\ \text{kPa}\cdot\text{L} = 1\ \text{J}$） |
| $M _ {\text{Ar}}$ | 單原子氬氣莫耳質量（ $0.039948$ ） | $\text{kg/mol}$ | `M_ARGON_KG` |
| $C_v,\ C_p$ | 定容／定壓莫耳熱容（單原子氣體為 $\frac{3}{2}R,\ \frac{5}{2}R$） | $\text{J/(mol}\cdot\text{K)}$ | `cv_mol()`, `cp_mol()` |
| $s^\circ$ | 氬氣於 $T _ {\text{ref}} = 298.15\ \text{K},\ 1\ \text{bar}$ 之標準莫耳熵（ $154.84$ ） | $\text{J/(mol}\cdot\text{K)}$ | `s0_mol`（於 `ideal_entropy_J_per_K`） |
| $v _ {\text{rms}}$ | 氣體分子平動方均根速率 $\sqrt{3RT/M _ {\text{Ar}}}$ | $\text{m/s}$ | `v_rms_m_per_s(T)` |
| $T_1,\ T_2,\ T _ {\text{eq}}$ | 系統一左室、右室即時溫度與絕熱平衡溫度 | $\text{K}$ | `iso_T1`, `iso_T2`, `eq["T_eq"]` |
| $k_T$ | 系統一中央隔板總括熱傳導係數（ $K = kA/\Delta x$ ） | $\text{W/K}$ | `ChamberConfig.k_T` |
| $T_0,\ P_0,\ V _ {\text{eq}}$ | 系統二恆溫水槽溫度、外部定壓與平衡體積 $nRT_0/P_0$ | $\text{K},\ \text{kPa},\ \text{L}$ | `T_bath`, `P_ext_kpa`, `V_eq` |
| $V,\ v_p,\ v _ {\text{wall}}$ | 系統二即時氣缸體積、活塞體積變化率 $dV/dt$ 與靜止器壁速度（ $0$ ） | $\text{L},\ \text{L/s},\ \text{L/s}$ | `cp_V`, `cp_vp` |
| $m _ {\text{eff}},\ c,\ \zeta$ | 活塞等效慣性質量、器壁黏滯阻尼係數（ $c = \mu A_w/\delta$ ）與無因次阻尼比 | 程式一致單位 | `m_eff`, `c_damp`, `damping_ratio` |
| $\Delta\Phi_G,\ E_k,\ \Psi$ | 等溫吉布斯位勢偏離量、活塞巨觀動能與總可用能泛函 $\Delta\Phi_G + E_k$ | $\text{kJ}$ 或 $\text{J}$ | `phi_G_kJ()`, `total_availability_J()` |
| $\dot{S} _ {\text{gen}}$ | 不可逆熵產生率（恆滿足 $\dot{S} _ {\text{gen}} \ge 0$） | $\text{W/K}$ | `s_gen_dot_W_per_K()` |
| $\tau,\ t _ {\text{eq}},\ t _ {\text{end}}$ | 系統鬆弛特徵時間常數、 $5\tau$ 整定時間基準與 $9.5\tau$ 模擬視窗上限 | $\text{s}$ | `time_scales()` |

---

### 2.2 系統一理論模型：氣體動力論速率與「溫度梯度平方」熵產生率（`IsolatedTwoChamberModel`）

#### 1. 氣體動力論平動動能與分子方均根速率

依單原子理想氣體能量均分定理，每莫耳平動內能為 $U/n = \frac{3}{2}RT = \frac{1}{2} M _ {\text{Ar}} v _ {\text{rms}}^2$，故微觀分子方均根速率由巨觀絕對溫度唯一決定：

$$
v_{\text{rms}}(T) = \sqrt{\frac{3 R T}{M_{\text{Ar}}}}
$$

隔板熱傳導在微觀物理上即對應高溫室高速分子透過隔板固態晶格將平動動能傳遞予低溫室低速分子，直至兩室溫度與 $v _ {\text{rms}}$ 收斂一致。

#### 2. 理想氣體廣延絕對熵與傅立葉導熱微分方程

各氣室在任意局部平衡態 $(n_i, T_i, V_i)$ 之絕對熵表示為：

$$
S(n_i, T_i, V_i) = n_i \left[ s^\circ + C_v \ln\!\left(\frac{T_i}{T_{\text{ref}}}\right) + R \ln\!\left(\frac{V_i / n_i}{v_{\text{ref}}}\right) \right]
$$

在固定 $n_1, n_2$ 與剛性定容 $V_1, V_2$ 條件下，跨隔板傅立葉導熱速率為 $\dot{Q} = k_T (T_1 - T_2)$，兩室能量平衡常微分方程（ODE）為：

$$
n_1 C_v \frac{dT_1}{dt} = -k_T (T_1 - T_2), \qquad n_2 C_v \frac{dT_2}{dt} = +k_T (T_1 - T_2)
$$

將 $dS_i/dt = (1/T_i)(dU_i/dt)$ 代入系統總熵變化率，即可證得熵產生率為**溫度差（溫度梯度）平方之正定函數**：

$$
\dot{S}_{\text{gen}}(t) = \frac{dS_{\text{sys}}}{dt} = -\frac{\dot{Q}}{T_1} + \frac{\dot{Q}}{T_2} = k_T (T_1 - T_2)\left(\frac{1}{T_2} - \frac{1}{T_1}\right) = k_T \frac{(T_1 - T_2)^2}{T_1 T_2} \ge 0
$$

- **解析鬆弛時間尺度**：令溫差 $\Delta T(t) \equiv T_1(t) - T_2(t)$，相減可得線性一階衰減方程 $d(\Delta T)/dt = -\Delta T / \tau_T$，其特徵時間常數為 $\tau_T = \left[k_T\left(\frac{1}{n_1 C_v} + \frac{1}{n_2 C_v}\right)\right]^{-1}$，溫差解析解為 $\Delta T(t) = \Delta T(0)\,e^{-t/\tau_T}$。當 $t \to \infty$ 時 $e^{-t/\tau_T} \to 0$，嚴格收斂至 $T_1 = T_2 = T _ {\text{eq}}$；取 $t _ {\text{eq}} = 5\tau_T$ 時殘餘溫差僅 $e^{-5} \approx 0.67$% $< 1$%。
- **預設基準算例**： $n_1 = n_2 = 1.00\ \text{mol}$， $V_1 = V_2 = 15.0\ \text{L}$， $T_1(0) = 600\ \text{K}$（ $v _ {\text{rms}} = 612\ \text{m/s}$ ）， $T_2(0) = 240\ \text{K}$（ $v _ {\text{rms}} = 387\ \text{m/s}$ ）， $k_T = 3.0\ \text{W/K}$ $\implies$ $\tau_T = 2.08\ \text{s}$， $T _ {\text{eq}} = 420\ \text{K}$（ $v _ {\text{rms}} = 512\ \text{m/s}$ ），初態總熵 $S_0 = 307.34\ \text{J/K}$，最大總熵增 $\Delta S _ {\max} = +2.531\ \text{J/K}$，初始熵產生率 $\dot{S} _ {\text{gen}}(0) = 2.700\ \text{W/K}$；若誤套定溫定壓判據 $-\Delta G _ {\text{sys}}/T _ {\text{eq}}$ 則跌至 $-2.367\ \text{J/K} < 0$。

---

### 2.3 系統二理論模型：牛頓黏滯剪力與「動量／速度梯度平方」熵產生率（`IsobaricBathPistonModel`）

#### 1. 器壁潤滑膜牛頓黏滯定律與活塞動量平衡方程

氣缸與恆溫水槽 $T_0$ 保持良好熱接觸而維持等溫（缸內壓力 $P(V) = nRT_0 / V$ ）。當壓差推動活塞以速率 $v_p = dV/dt$ 相對於**靜止氣缸壁（ $v _ {\text{wall}} = 0$ ）**運動時，活塞側壁與器壁間厚度為 $\delta$、接觸面積為 $A_w$ 之潤滑流體薄層內產生線性**速度梯度（動量通量驅動力）** $(v_p - v _ {\text{wall}})/\delta$。依牛頓黏滯定律，剪應力 $\tau _ {\text{visc}} = \mu (v_p - v _ {\text{wall}})/\delta$，對應黏滯阻尼力 $F _ {\text{visc}} = -\tau _ {\text{visc}} A_w = -c (v_p - v _ {\text{wall}})$（其中 $c = \mu A_w / \delta$ ），故活塞二階非線性動量微分方程組為：

$$
m_{\text{eff}} \frac{dv_p}{dt} = \bigl(P(V) - P_0\bigr) - c (v_p - v_{\text{wall}}), \qquad \frac{dV}{dt} = v_p
$$

#### 2. 等溫吉布斯可用能泛函與速度梯度平方耗散定理

等溫條件下氣體內能不變（ $\Delta U = 0$ ），相對於平衡體積 $V _ {\text{eq}} = nRT_0/P_0$ 之等溫吉布斯位勢偏離泛函可積分表為嚴格凸函數：

$$
\Delta\Phi_G(V) = P_0 (V - V_{\text{eq}}) - n R T_0 \ln\!\left(\frac{V}{V_{\text{eq}}}\right) \ge 0
$$

對總可用能 $\Psi(V, v_p) = \Delta\Phi_G(V) + \frac{1}{2} m _ {\text{eff}} v_p^2$ 取時間導數（代入 $d(\Delta\Phi_G)/dV = P_0 - P(V)$ 與活塞動量方程，內部可逆壓差功率項 $\pm(P - P_0)v_p$ 精確對消）：

$$
\frac{d\Psi}{dt} = \bigl(P_0 - P(V)\bigr)v_p + \bigl[(P(V) - P_0) - c(v_p - v_{\text{wall}})\bigr]v_p = -c (v_p - v_{\text{wall}})^2 = -T_0 \, \dot{S}_{\text{gen}}(t) \le 0
$$

$$
\Longrightarrow \qquad \dot{S}_{\text{gen}}(t) = \frac{c}{T_0} (v_p - v_{\text{wall}})^2 = \frac{\mu V_{\text{film}}}{T_0}\left(\frac{v_p - v_{\text{wall}}}{\delta}\right)^2 \ge 0
$$

此式證明：壓差僅在吉布斯位勢 $\Delta\Phi_G$ 與活塞動能 $E_k$ 間進行可逆機械能轉換；真正導致可用能單調耗散並產生不可逆熵之機制，完全來自潤滑層內之**速度（動量）梯度平方項**。

---

### 2.4 三大輸送現象傳遞梯度於平衡系統中之互通通則

熱力學平衡判據（目標泛函為 $S$ 或 $G$）僅取決於**系統外在邊界限制**；至於系統內部驅動非平衡態走向平衡態之不可逆機制，三大輸送現象（熱傳、質傳、動量傳遞）於任意邊界系統中皆可獨立或耦合存在，且其熵產生率皆具有「**傳遞係數 × 梯度平方** $\ge 0$」之統一正定結構：

| 不可逆輸送機制 | 驅動梯度（廣義熱力學力） | 線性本構傳遞定律 | 熵產生率 $\dot{S} _ {\text{gen}}$（梯度平方正定型） | 孤立邊界（目標：極大化 $S$）應用實例 | 定溫定壓邊界（目標：極小化 $G$）應用實例 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **熱量傳遞** | **溫度梯度** $\Delta T / \Delta x$ | 傅立葉定律 $\dot{Q} = k_T \Delta T$ | $k_T \dfrac{(\Delta T)^2}{T_1 T_2} \ge 0$ | **本專案系統一**：剛性絕熱雙隔間跨板熱傳導 | 定壓環境下高低溫流體間之熱交換收斂 |
| **質量傳遞** | **濃度／化學勢梯度** $\Delta C,\ \Delta P$ | 菲克定律／壓差流率 $\dot{n} = k_m \Delta P$ | $\dfrac{k_m R}{P _ {\text{avg}}} (\Delta P)^2 \ge 0$ | 絕熱雙隔間開啟透氣閥門之氣體擴散／壓差均化 | 定溫定壓下多組分氣體互擴散混合（ $\Delta G _ {\text{mix}} < 0$ ） |
| **動量傳遞** | **速度（動量）梯度** $\Delta v / \delta$ | 牛頓黏滯定律 $F _ {\text{visc}} = -c \, \Delta v$ | $\dfrac{c}{T_0} (\Delta v)^2 \ge 0$ | 絕熱剛性容器內流體黏滯攪拌動能耗散轉為內能 | **本專案系統二**：恆溫定外壓氣缸活塞器壁黏滯阻尼耗散 |

### 2.5 模型物性常數與工程參數選取依據

| 參數名稱與設定值 | 所屬模組 | 數據來源與物理／工程定標依據 |
| :--- | :--- | :--- |
| **氣體常數** $R = 8.314462618\ \text{J/(mol}\cdot\text{K)}$ | `core_thermo.py` | CODATA 2019 國際標準常數；配合 $1\ \text{kPa}\cdot\text{L} = 1\ \text{J}$ 使壓力—體積功直接對應焦耳單位。 |
| **氬氣莫耳質量** $M _ {\text{Ar}} = 0.039948\ \text{kg/mol}$、**標準莫耳熵** $s^\circ = 154.84\ \text{J/(mol}\cdot\text{K)}$ | `core_thermo.py` | 取自 NIST Chemistry WebBook 單原子氣體氬（Ar）於 $298.15\ \text{K},\ 1\ \text{bar}$ 之標準熱物性（標準莫耳體積 $v _ {\text{ref}} = 24.79\ \text{L/mol}$）。 |
| **隔板熱傳導係數** $k_T \in \lbrace 1.2, 3.0, 9.0 \rbrace\ \text{W/K}$ | `core_thermo.py`、`app.py` | 依熱鬆弛時間 $\tau_T = n C_v / (2 k_T)$ 定標：預設 $k_T = 3.0\ \text{W/K}$ 對應 $\tau_T = 2.08\ \text{s}$、 $5\tau_T = 10.39\ \text{s}$，便於即時觀察動態收斂。 |
| **活塞黏滯阻尼比** $\zeta \in \lbrace 0.18, 0.38, 1.45 \rbrace$、**自然角頻率** $\omega_n = 2.3\ \text{rad/s}$ | `core_thermo.py`、`app.py` | 依程序控制二階系統動態分類（Seborg et al.）：涵蓋低阻尼多次震盪（ $\zeta = 0.18$ ）、適中欠阻尼（ $\zeta = 0.38$ ）與過阻尼單調收斂（ $\zeta = 1.45$ ）。 |
| **整定基準** $t _ {\text{eq}} = 5\tau$；**模擬視窗** $t _ {\text{end}} = 9.5\tau$ | `core_thermo.py` | 依據控制工程「1% 整定時間（Settling Time）」準則（ $e^{-5} \approx 0.67$% $< 1$% ），視窗延伸至 $9.5\tau$ 以完整呈現平衡穩態區間。 |

---

## (3) 安裝與使用方式

### 3.1 執行環境與相依套件

- **支援作業系統**：Windows 10 / 11、macOS 或 Linux（具桌面圖形介面環境）
- **Python 版本需求**：Python 3.10 以上（開發與測試環境為 **Python 3.12**）
- **相依函式庫**：
  - **Python 標準函式庫**（內建免安裝）：`tkinter`（GUI 視窗與動態 Canvas 繪圖）、`dataclasses`（模型組態封裝）、`unittest`（自動化物理驗證）、`math`、`argparse`
  - **第三方科學計算套件**：`numpy`（向量化陣列與軌跡運算）、`matplotlib`（透過 `FigureCanvasTkAgg` 嵌入雙子圖）、`pillow`（選用，供 `--capture-dir` 自動輸出視窗截圖）

### 3.2 安裝步驟與執行指令

於終端機切換至專案根目錄，依序執行下列指令完成套件安裝、單元測試與程式啟動：

```powershell
# 1. 安裝必要科學計算與繪圖套件
pip install numpy matplotlib pillow

# 2. 執行自動化守恆律、梯度對稱性與第二定律單調性單元測試（應顯示 Ran 3 tests ... OK）
python tests_basic.py

# 3. 啟動雙分頁互動模擬器主程式（預設開啟系統一；可加 --tab isobaric 直接開啟系統二）
python app.py
```

### 3.3 介面操作說明

1. **系統分頁切換（視窗頂部導覽列）**：點選 **`1. 絕熱雙隔間（孤立看 S｜溫度梯度）`** 或 **`2. 定壓恆溫活塞（定壓看 G｜動量梯度）`** 切換模擬系統。
2. **邊界參數、初態與傳遞係數設定（左側控制欄）**：
   - **系統一**：點擊 `左熱右冷`、`左冷右熱`、`劇烈溫差` 套用典型非平衡初態，或拖曳 `T1`、`T2` 滑桿自訂初溫（ $160\text{–}750\ \text{K}$ ），並切換隔板導熱係數 $k_T$。
   - **系統二**：點擊 `高壓膨脹 (P > P0)` 或 `低壓壓縮 (P < P0)` 釋放活塞，切換黏滯阻尼比 $\zeta$，或調整恆溫槽溫度 $T_0$（ $300\text{–}700\ \text{K}$ ）與外壓 $P_0$（ $80\text{–}360\ \text{kPa}$ ）。
3. **動態圖表模式與時間步進控制（左側欄底部）**：
   - **右下圖模式**：一鍵切換 `梯度平方熵產生`（預設）、`正確 vs 誤用`（判據適用性對照）與 `物理量收斂`（狀態變數時間平台）。
   - **模擬播放控制**：提供 `暫停 / 播放`、`單步`（單次推進 $0.22\ \text{s}$ 檢視離散演化）、`重設` 以及 `0.5× / 1× / 2×` 倍速切換。

---

## (4) 執行成果展示

### 4.1 系統一模擬成果與定量分析（剛性絕熱雙隔間：孤立邊界看 $S$）

![系統一：剛性絕熱雙隔間執行成果](previews/ui_tab1_isolated.png)

- **模擬組態**：雙室各封入 $n_1 = n_2 = 1.00\ \text{mol}$ 單原子氬氣（ $V_1 = V_2 = 15.0\ \text{L}$ ），初溫 $T_1(0) = 600.0\ \text{K}$（ $P_1 = 332.6\ \text{kPa}$， $v _ {\text{rms},1} = 612\ \text{m/s}$）、 $T_2(0) = 240.0\ \text{K}$（ $P_2 = 133.0\ \text{kPa}$， $v _ {\text{rms},2} = 387\ \text{m/s}$），導熱係數 $k_T = 3.0\ \text{W/K}$（對照虛線 $k_T = 1.0\ \text{W/K}$）。
- **時間序列定量計算結果**（總內能全程恆為 $U _ {\text{tot}} = 10,476.2\ \text{J}$，初態總熵 $S_0 = 307.34\ \text{J/K}$）：

| 時間 $t\ (\text{s})$ | 左室 $T_1\ (\text{K})$ | 右室 $T_2\ (\text{K})$ | 熵產生率 $\dot{S} _ {\text{gen}}\ (\text{W/K})$ | 正確判據 $\Delta S _ {\text{sys}}\ (\text{J/K})$ | 錯置判據 $-\Delta G _ {\text{sys}}/T _ {\text{eq}}\ (\text{J/K})$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0.00` | `600.0` | `240.0` | `2.700` | `0.000` | `0.000` |
| `2.08` ($\tau_T$) | `486.1` | `353.9` | `0.305` | `+2.218` | `-2.056` |
| `4.16` ($2\tau_T$) | `444.3` | `395.7` | `0.040` | `+2.489` | `-2.325` |
| `10.39` ($5\tau_T$) | `421.2` | `418.8` | `0.000` | `+2.531` | `-2.366` |
| `19.75` ($9.5\tau_T$) | `420.0` | `420.0` | `0.000` | `+2.531` | `-2.367` |

- **物理驗證結論**：約於 $t \approx 8.9\ \text{s}$ 三項複合收斂條件全數達標，兩室收斂至 $420.0\ \text{K}$（ $P _ {\text{eq}} = 232.8\ \text{kPa}$， $v _ {\text{rms,eq}} = 512\ \text{m/s}$）；快慢導熱雙路徑最終皆收斂至同一總熵極大值 $+2.531\ \text{J/K}$，而誤套定溫定壓判據 $-\Delta G _ {\text{sys}}/T _ {\text{eq}}$ 則反呈負值（ $-2.367\ \text{J/K}$ ），證實孤立邊界必須採用總熵判據。

### 4.2 系統二模擬成果與定量分析（定壓恆溫可動活塞：定溫定壓邊界看 $G$）

![系統二：定壓恆溫活塞執行成果](previews/ui_tab2_isobaric.png)

- **模擬組態**：封閉氬氣 $n = 1.00\ \text{mol}$，恆溫槽 $T_0 = 500.0\ \text{K}$（等溫分子速率固定 $v _ {\text{rms}} = 559\ \text{m/s}$），外部定壓 $P_0 = 200.0\ \text{kPa}$（平衡體積 $V _ {\text{eq}} = 20.79\ \text{L}$），高壓釋放初態 $V_0 = 9.35\ \text{L}$（初內壓 $444.4\ \text{kPa}$，初速 $v_p = 0$，初始可用能 $\Psi_0 = 1.033\ \text{kJ}$），阻尼比 $\zeta = 0.38$（對照虛線 $\zeta = 0.14$）。
- **時間序列定量計算結果**（ $m _ {\text{eff}} = 1.819$， $c = 3.179$， $\tau = 1.14\ \text{s}$）：

| 時間 $t\ (\text{s})$ | 氣缸體積 $V\ (\text{L})$ | 活塞速度 $v_p\ (\text{L/s})$ | 正確判據 $\Psi\ (\text{kJ})$ | 熵產生率 $\dot{S} _ {\text{gen}}\ (\text{W/K})$ | 錯置判據 $T_0\Delta S _ {\text{sys}}\ (\text{kJ})$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0.00` | `9.35` | `0.00` | `1.033` | `0.000` | `0.000` |
| `0.50` | `18.29` | `+21.57` | `0.456` | `2.959` | `+2.787` |
| `1.00` | `25.23` | `+5.83` | `0.114` | `0.216` | `+4.125` |
| `2.00` | `22.22` | `-6.12` | `0.044` | `0.238` | `+3.596` |
| `5.72` ($5\tau$) | `20.69` | `-0.01` | `0.000` | `0.000` | `+3.301` |
| `10.87` ($9.5\tau$) | `20.79` | `0.00` | `0.000` | `0.000` | `+3.320` |

- **物理驗證結論**：每當活塞高速運動（於 $t \approx 0.35\ \text{s}$ 達首波熵產生率峰值 $3.45\ \text{W/K}$），右上圖總可用能 $\Psi(t)$ 即同步階梯式下降；每經折返點（ $v_p = 0$ ）時 $\dot{S} _ {\text{gen}} = 0$、 $\Psi(t)$ 呈水平切線而絕不反彈，約 $5.75\ \text{s}$ 穩定收斂於 $\Psi = 0.000\ \text{kJ}$。反觀氣體自身熵項 $T_0\Delta S _ {\text{sys}}$ 隨體積膨脹與回縮先升至 $+4.125\ \text{kJ}$ 再回落至 $+3.320\ \text{kJ}$，因未計入恆溫槽熱交換熵變而不具單調性，不可作為定溫定壓系統之平衡判據。

### 4.3 自動化物理單元測試驗收（`tests_basic.py`）

| 單元測試項目 | 執行狀態 | 定量驗證標準與物理意涵 |
| :--- | :---: | :--- |
| 系統一內能守恆、氣體動力論與 $(\pm\Delta T)^2$ 對稱性 | `OK` | 全時步總內能誤差 $< 10^{-7}\ \text{J}$；正反溫差之 $\dot{S} _ {\text{gen}}$ 差異 $< 10^{-10}\ \text{W/K}$； $\Delta S _ {\text{sys}}$ 全程單調不減 |
| 系統二多阻尼比速度梯度耗散與單調收斂驗證 | `OK` | $\zeta \in \lbrace 0.18, 0.38, 1.45 \rbrace$ 全時步滿足 $\dot{S} _ {\text{gen}} \ge 0$ 與 $\Delta\Psi \le 0$，終態體積皆收斂至 $20.79 \pm 0.25\ \text{L}$ |
| 雙系統不同傳遞係數之雙路徑極限一致性驗證 | `OK` | 快／慢導熱路徑終態總熵差 $< 0.01\ \text{J/K}$；不同黏滯阻尼路徑終態殘餘可用能皆 $< 0.003\ \text{kJ}$ |

---

## (5) 程式架構說明

### 5.1 專案目錄結構

```text
term/
├── app.py           # 前台互動與動態視覺化層：自訂控制元件、Canvas 實驗動畫與 Matplotlib 雙子圖同步渲染
├── core_thermo.py   # 後台物理與數值核心層：氣體動力論速率、理想氣體狀態函數與 S / G 雙系統 ODE 求解器
├── tests_basic.py   # 自動化測試層：以 unittest 逐時步驗證能量守恆、梯度平方對稱性與可用能單調性
├── previews/        # 自動擷取之雙系統執行成果畫面（ui_tab1_isolated.png, ui_tab2_isobaric.png）
├── README.md        # 專案技術說明文件（同步備份於 read.md）
├── DEVELOPMENT.md   # 專題開發歷程、技術問題解決與原創貢獻紀錄
├── AI_USAGE.md      # AI 工具協作紀錄、對話脈絡與多層次驗證報告
└── 錄影講稿.md       # 成果展示影片口頭報告講稿
```

### 5.2 主程式控制流與條件分流架構圖（對應 `app.py` 實作）

```mermaid
flowchart TD
    Start["啟動 app.py：main() 建立 ThermoIndicatorApp，初始化 S 與 G 兩套 Model 並預跑對照虛線"] --> CondTab{"條件式一 (if / else)：_advance_active() 等 6 函式判斷 active_tab == 'isolated'？"}

    CondTab -->|"True (if 分頁一)"| StepS["if 區塊：呼叫 IsolatedTwoChamberModel.step_ode() 與 evaluate()，推進導熱 k_T、算 v_rms 與 (ΔT)² 熵產生率"]
    CondTab -->|"False (else 分頁二)"| StepG["else 區塊：呼叫 IsobaricBathPistonModel.step_ode() 與 evaluate()，以 RK2 解活塞動量與 (v_p)² 黏滯耗散"]

    StepS --> Merge["畫面同步更新 (_redraw)：依 active_tab 呼叫 _draw_isolated_canvas() 或 _draw_isobaric_canvas() 與 Readout.update_values()"]
    StepG --> Merge

    Merge --> CondChart{"條件式二 (if / elif / else)：_axes_*() 與 _redraw() 判斷 bottom_chart_mode？"}
    CondChart -->|"if 'sgen'"| PlotSgen["if 區塊：繪製梯度平方熵產生率 dS_gen/dt（預設模式）"]
    CondChart -->|"elif 'indicator'"| PlotInd["elif 區塊：繪製正確單調判據 vs. 邊界錯置誤用判據"]
    CondChart -->|"else ('state')"| PlotState["else 區塊：繪製溫度 T1, T2 或體積 V, 活塞速度 v_p 收斂平台"]

    PlotSgen --> CondLoop{"條件式三 (_tick)：self.playing 且 _cur_time_remaining() 尚未達 t_end？"}
    PlotInd --> CondLoop
    PlotState --> CondLoop
    CondLoop -->|"True"| NextTick["root.after(35, _tick) 排程 35 ms 後推進相位時鐘 _clock 並進入下一時步"]
    NextTick --> CondTab
    CondLoop -->|"False"| Pause["呼叫 _toggle_play() 自動暫停，維持平衡極值穩態畫面"]
```

#### 控制流三大條件判斷（`if` / `elif` / `else`）對應函式規格表

| 流程圖條件節點 | 實際條件判斷語法（`app.py`） | 執行該分流之函式與行號 | 各分支執行邏輯 |
| :--- | :--- | :--- | :--- |
| **條件式一（系統分頁路由）** | `if self.active_tab == "isolated":` ... `else:` | 共 **6 個函式**：`switch_tab()`（L553）、`_cur_time_remaining()`（L565）、`reset_current()`（L626）、`_advance_active()`（L643）、`_setup_axes()`（L695）、`_redraw()`（L1234） | `if` 分支：調用系統一 `IsolatedTwoChamberModel`（孤立邊界看 $S$）<br>`else` 分支：調用系統二 `IsobaricBathPistonModel`（定溫定壓邊界看 $G$） |
| **條件式二（右下圖表模式）** | `if self.bottom_chart_mode == "sgen":` ... `elif == "indicator":` ... `else:` | 共 **3 個函式**：`_axes_isolated()`（L750–810）、`_axes_isobaric()`（L871–940）、`_redraw()`（L1239–1247, L1268–1276） | `if "sgen"`：渲染梯度平方熵產生率曲線<br>`elif "indicator"`：同框渲染正確判據與邊界錯置誤用曲線<br>`else`（`"state"`）：渲染溫度或體積／活塞速度收斂曲線 |
| **條件式三（時間視窗終點）** | `if self.playing:` 與 `if self._cur_time_remaining() <= 1e-5:` | **`_tick()`**（L1296–1308）呼叫 `_cur_time_remaining()`（L564） | 未達 $t _ {\text{end}}$：透過 `root.after(35, _tick)` 排程下一時步<br>已達 $t _ {\text{end}}$：觸發 `_toggle_play()` 自動切換為穩態暫停 |

#### 跨模組資料流與理論原理實作對應說明

1. **物性基準與對照軌跡初始化**：`core_thermo.py` 預先定義 `R_GAS`、`M_ARGON_KG` 與 NIST 標準莫耳熵基準，並由 `@dataclass`（`ChamberConfig`、`IsobaricPistonConfig`）封裝兩系統邊界與初態參數。`ThermoIndicatorApp.__init__()` 初始化時，以固定亂數種子 `default_rng(11)` 建立 `60` 組無因次粒子初態向量，並調用 `simulate_trajectory()` 預先解出另一組傳遞係數（ $k_T = 1.0\ \text{W/K}$ 或 $\zeta = 0.14$）之完整時間序列供雙路徑比較。
2. **氣體動力論微觀速率計算與平滑粒子運動渲染**：後台 `evaluate()` 調用 `v_rms_m_per_s(T)` 計算真實分子方均根速率（m/s）回傳供數據表與平衡檢核使用；前台 `_tick()` 則依與 $v _ {\text{rms}}$ 完全同比例之無因次根號溫度增量 $\Delta\phi = 0.018\,m\sqrt{T/300}$ 對時間積分累積位移時鐘 `_clock`，再由 `_draw_isolated_canvas()` / `_draw_isobaric_canvas()` 套用三角波反射映射 `1.0 - np.abs(((_px0 + _pvx * clk) % 2.0) - 1.0)` 計算容器內彈性反彈座標，從而在不產生溫度變動瞬移跳格的前提下，忠實呈現分子熱運動快慢收斂。
3. **保守恆／保單調之子步數值積分與狀態函數評估**：每經過一個動畫步進（預設 $\Delta t = 0.05\ \text{s}$），`_advance_active()` 分流呼叫 `step_ode()`：系統一細分為 `8` 子步（ $h = 0.00625\ \text{s}$ ），僅對左室內能積分並以代數恆等式 `cur_U2 = U_tot - cur_U1` 硬性鎖定孤立總內能守恆；系統二細分為 `12` 子步（ $h \approx 0.00417\ \text{s}$ ），採用**二階 Runge-Kutta（RK2 中點法）**聯立求解 $dV/dt = v_p$ 與活塞動量方程，消除一階歐拉法於欠阻尼折返點之數值能量漂移，確保 $\Psi(t)$ 嚴格單調遞減。隨後由 `evaluate()` 計算 $\Delta S _ {\text{sys}}$、 $\Psi$、 $\dot{S} _ {\text{gen}}$ 及錯置判據數值，寫入歷史序列 `iso_hist` / `cp_hist`。
4. **局部增量圖表更新機制**：座標軸與靜態基準線僅於分頁或模式切換時由 `_setup_axes()` 建立一次；動態模擬期間 `_redraw()` 僅透過 `Line2D.set_data()` 更新曲線資料陣列並呼叫 `draw_idle()`，使 Canvas 實驗動畫、左欄讀數與右側雙圖維持約 `28 FPS` 同步流暢更新。

### 5.3 模組相依架構圖

```mermaid
flowchart TD
    UI["app.py：ThermoIndicatorApp 雙分頁三欄互動視覺化層"]
    Core["core_thermo.py：氣體動力論、狀態函數與輸送梯度核心引擎"]
    M1["IsolatedTwoChamberModel（孤立邊界看 S：8 子步守恆導熱與 (ΔT)² 熵產生）"]
    M2["IsobaricBathPistonModel（定溫定壓看 G：12 子步 RK2 動量積分與 (Δv)² 耗散）"]
    Tests["tests_basic.py：unittest 守恆律、梯度對稱性與雙路徑收斂測試"]

    UI --> Core
    Core --> M1
    Core --> M2
    Tests -->|"逐時步驗證內能守恆、(±ΔT)² 對稱、Ψ 單調不增"| Core
```

### 5.4 各模組類別與主要函式規格對照表

#### 1. `core_thermo.py`（物理模型與數值積分核心）
| 類別／函式名稱 | 功能規格與對應物理／數值原理實現 |
| :--- | :--- |
| `v_rms_m_per_s(T)` | 實現氣體動力論公式 $v _ {\text{rms}} = \sqrt{3RT/M _ {\text{Ar}}}$，將絕對溫度映射為單原子氬氣分子方均根速率（m/s）。 |
| `ideal_entropy_J_per_K(n, T, V, ...)` | 依 NIST 標準莫耳熵 $s^\circ$、定容熱容 $C_v$ 與莫耳體積 $V/n$ 計算理想氣體廣延絕對熵 $S(n, T, V)$。 |
| `IsolatedTwoChamberModel.s_gen_dot_W_per_K(T1, T2)` | 系統一：實現跨隔板傅立葉導熱之溫度梯度平方熵產生率 $\dot{S} _ {\text{gen}} = k_T(T_1 - T_2)^2/(T_1 T_2) \ge 0$。 |
| `IsolatedTwoChamberModel.step_ode(T1, T2, dt)` | 系統一：以 8 子步顯式時間步進求解雙室能量平衡 ODE，並以 $U_2 = U _ {\text{tot}} - U_1$ 代數消元確保總內能精確守恆。 |
| `IsolatedTwoChamberModel.evaluate(...)` / `simulate_trajectory(...)` | 系統一：評估即時溫度、壓力、 $v _ {\text{rms}}$、 $\Delta S _ {\text{sys}}$、錯置判據 $-\Delta G _ {\text{sys}}/T _ {\text{eq}}$、複合收斂旗標與對照導熱軌跡。 |
| `IsobaricBathPistonModel.phi_G_kJ(V)` / `total_availability_J(V, v_p)` | 系統二：實現等溫吉布斯位勢偏離泛函 $\Delta\Phi_G(V)$ 與含活塞動能之總可用能 $\Psi = \Delta\Phi_G + \frac{1}{2}m _ {\text{eff}}v_p^2$。 |
| `IsobaricBathPistonModel.s_gen_dot_W_per_K(v_p)` | 系統二：實現器壁潤滑薄層速度梯度平方熵產生率 $\dot{S} _ {\text{gen}} = (c/T_0)(v_p - v _ {\text{wall}})^2 \ge 0$（ $v _ {\text{wall}} = 0$ ）。 |
| `IsobaricBathPistonModel.step_ode(V, v_p, dt)` / `simulate_trajectory(...)` | 系統二：以 12 子步二階 Runge-Kutta（RK2 中點法）積分含牛頓黏滯阻尼之活塞動量方程組，並生成對照阻尼時間軌跡。 |

#### 2. `app.py`（互動控制與動態視覺化介面）
| 類別／函式名稱 | 功能規格與視覺化工程實現 |
| :--- | :--- |
| `Slider` / `Segmented` / `Readout` | 以 `tk.Canvas` 與 `tk.Frame` 封裝之深色扁平化滑桿、多段單選切換器與即時物理量數值讀數面板。 |
| `switch_tab()` / `reset_current()` / `_cur_time_remaining()` | 依據 `active_tab`（`if / else`）執行系統分頁切換、初態與對照虛線重設，以及視窗剩餘模擬時間計算。 |
| `_advance_active(dt)` / `_tick()` | `_tick()` 以 `35 ms` 週期積分根號溫度分子相位時鐘 `_clock` 並控管終點暫停；`_advance_active()` 調用後台 ODE 步進並累積時間序列。 |
| `_setup_axes()` / `_axes_isolated()` / `_axes_isobaric()` | 建立右側雙子圖座標系、 $5\tau$ 整定基準線與對照虛線，並依 `bottom_chart_mode`（`if / elif / else`）初始化三種分析圖層。 |
| `_redraw()` / `_draw_isolated_canvas()` / `_draw_isobaric_canvas()` | 以 `set_data()` + `draw_idle()` 局部刷新雙圖曲線，並即時渲染分子反射運動、導熱／黏滯剪力向量、消元式卡與複合平衡檢核燈。 |

#### 3. `tests_basic.py`（自動化物理驗證套件）
| 測試類別與方法 | 自動化物理與數值驗收規格 |
| :--- | :--- |
| `TestIsolatedHeatConduction.test_energy_conservation_kinetic_theory_and_temp_gradient_squared_sgen` | 檢驗正反溫差 $(\pm\Delta T)^2$ 熵產生率對稱性（精度 $10^{-10}$）、全時步內能守恆（精度 $10^{-7}\ \text{J}$）、總熵單調不減及終態 $v _ {\text{rms}}$ 一致性。 |
| `TestIsobaricMomentumPiston.test_velocity_gradient_squared_dissipation_and_same_gibbs_valley` | 檢驗欠阻尼至過阻尼（ $\zeta \in \lbrace 0.18, 0.38, 1.45 \rbrace$ ）全時步滿足 $\dot{S} _ {\text{gen}} \ge 0$、 $\Delta\Psi \le 0$ 並收斂至同一平衡體積 $V _ {\text{eq}}$。 |
| `TestIsobaricMomentumPiston.test_dual_path_trajectories_converge_to_same_limit` | 檢驗 $S$ 與 $G$ 雙系統於不同傳遞係數下之雙路徑軌跡最終皆收斂至同一熱力學平衡極值。 |

---

## (6) 參考資料來源

1. Smith, J. M., Van Ness, H. C., Abbott, M. M., & Swihart, M. T. (2018). *Introduction to Chemical Engineering Thermodynamics* (8th ed.). McGraw-Hill Education.（單相理想氣體熱力學性質、氣體動力論能量均分、控制體積熵平衡消元與 $S, G$ 平衡極值判據）
2. Bird, R. B., Stewart, W. E., & Lightfoot, E. N. (2002). *Transport Phenomena* (2nd ed.). Wiley. / Incropera, F. P., et al. (2011). *Fundamentals of Heat and Mass Transfer* (7th ed.). Wiley.（傅立葉熱傳導定律、菲克擴散定律、牛頓黏滯剪應力定律與不可逆熵產生率正定型式）
3. Seborg, D. E., Edgar, T. F., Mellichamp, D. A., & Doyle, F. J. (2016). *Process Dynamics and Control* (4th ed.). Wiley.（一階熱鬆弛時間常數、二階阻尼系統 $\zeta$ 動態響應分類與 $5\tau$ 1% 整定時間準則）
4. NIST Chemistry WebBook & CODATA (2019). *Thermophysical Properties of Fluid Systems — Argon (Ar)* ($M = 0.039948\ \text{kg/mol}$, $s^\circ = 154.84\ \text{J/(mol}\cdot\text{K)}$ at $298.15\ \text{K}, 1\ \text{bar}$) & *Molar Gas Constant* ($R = 8.314462618\ \text{J/(mol}\cdot\text{K)}$). https://webbook.nist.gov/
5. **OpenLyceum — CarnotHeatEngine**（GitHub 開源專案）：https://github.com/OpenLyceum/CarnotHeatEngine （僅參考其深色儀器配色與左控制、中裝置、右圖表之三欄版面視覺佈局；本專案之物理模型、數值求解器與 GUI 元件皆為獨立開發）
6. **Python 官方技術文件（`tkinter` / `NumPy` / `Matplotlib`）**：https://docs.python.org/3/library/tkinter.html 、 https://numpy.org/doc/ 、 https://matplotlib.org/stable/
