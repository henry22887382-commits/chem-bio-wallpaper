# 生態快照觀察紀錄（Tick 721,751）

- **快照檔案**：`src/ChemBio.Wallpaper/bin/Release/net10.0-windows/chembio_snapshot_T721607.json`（檔名標記 T721607，內部狀態 Tick `721,751`）
- **核心環境參數**：網格 `40×22`、`CarryingCapacity = 275`、`MutationRate = 0.0724`、`BaseReactionRate = 0.3985`、`InflowMultiplier = 2.1649`、`DisturbanceSensitivity = 0.6317`、`RandomSeed = 847920647`
- **質量守恆**：正常（誤差 `0`）。初始 `38,504` ＋累積流入 `102,797,449` －累積流出 `102,692,231` ＝預期 `143,722`；實際總計（自由池 `99,439` ＋碎屑 `1,221` ＋微群落 `18,576` ＋生物體內池 `21,744` ＋大分子結構 `2,742`）＝ `143,722`。

---

## 一、族群與演化現況

- **極端單一物種壟斷**：歷史累積誕生 `886,518` 隻生物、記錄 `1,209` 個物種，但目前存活 `274 / 275` 隻僅剩 **4 種**：
  - `sp-0152-F19D94`：**271 隻（98.9%）**，Gen `3056–3057`
  - `sp-0227-C117E8`：1 隻（0.4%，Age `183`，代謝 `2x3: [5, 7, 5, 3, 4, 4]`）
  - `sp-0217-660D9B`：1 隻（0.4%，Age `10`，代謝 `2x3: [5, 2, 5, 3, 4, 4]`）
  - `sp-0298-37647B`：1 隻（0.4%，Age `7`，外膜 `3x2: [8, 7, 1, 2, 5, 7]`，膜完整度僅 `0.038`）
- **結構與世代停滯**：所有 274 隻生物**皆停在 2 個器官、2 個大分子**，世代卡在 `3056–3057`。
- **數值長期溢滿**：全場能量中位數 `43.60 / 45.0`（最高 `44.37`），膜完整度中位數 `0.975 / 1.0`（最高 `0.980`）。
- **生死同步**：近期 64 筆事件為 `Lysis: 27`、`Division: 28`、`Cleavage: 9`；所有 `Lysis` 皆死於 `at age 241`。

---

## 二、優勢種 `sp-0152-F19D94` 構造與分子流

- **外膜 `org-envelope`**（`2x2: [8, 7, 1, 2]` ＝ `HC, TC, AB, CR`）
  - 能力：`Containment = 0.332`、`SelectiveExchange = 0.406`、`Biosynthesis = 0.418`、`ExternalHydrolysis = 0.520`
  - 反應 R1：`CR + EC → AB + CR`（`EnergyDelta = -0.65`，`BaseRate = 0.1915`）
  - 反應 R2：`AB + HC → AL + HC`（`EnergyDelta = +1.3876`，`BaseRate = 0.2028`）
- **代謝 `org-metabolism`**（`2x3: [5, 3, 5, 3, 4, 4]` ＝ `RM, EC, TM`）
  - 能力：`EnergyGeneration = 0.962`、`ReplicationThroughput = 0.540`
  - 反應 R1：`RM + AL → EC + RM`（`EnergyDelta = +3.64`，`BaseRate = 0.372`）
  - 反應 R2：`EC + AL → CR + TM`（`EnergyDelta = -0.78`，`BaseRate = 0.186`）
- **關鍵分子存量（自由池 / 體內總和）**：
  - `AllostericLigand` (AL, `6`)：`3,259 / 12`（全場最稀缺瓶頸，且外膜與代謝矩陣皆不含 `6`）
  - `TransmembraneCarrier` (TC, `7`)：`7,042 / 1,439`
  - `EnergyCarrier` (EC, `3`)：`13,782 / 2,504`
  - `RedoxMediator` (RM, `5`)：`14,866 / 3,091`

---

## 三、已驗證的 6 個系統問題

### 1. 能量不守恆且出現「零損耗永動機」
- 系統僅保證反應前後**分子數量**守恆（`Inputs.TotalCount == Outputs.TotalCount`），但 `EnergyDelta` 與 `MoleculeBiochemistryTable.cs` 中的 `BaseEnergyContent`（`AB=1.20, CR=1.00, EC=3.50, TM=1.55, RM=2.25, AL=1.30, TC=1.65, HC=1.85`）脫鉤，甚至正負相反：

| 反應 | `E_in` | `E_out` | 理論放熱 `E_in - E_out` | 實際 `EnergyDelta` | 差額 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 外膜 R1：`CR + EC → AB + CR` | 4.50 | 2.20 | `+2.30` | `-0.6500` | `-2.9500` |
| 外膜 R2：`AB + HC → AL + HC` | 3.05 | 3.15 | `-0.10` | `+1.3876` | `+1.4876` |
| 代謝 R1：`RM + AL → EC + RM` | 3.55 | 5.75 | `-2.20` | `+3.6400` | `+5.8400` |
| 代謝 R2：`EC + AL → CR + TM` | 4.80 | 2.55 | `+2.25` | `-0.7800` | `-3.0300` |

- **永動機閉環**：將「外膜 R1 ＋ 外膜 R2 ＋ 代謝 R1」相加，淨物質變化為 `0`（`EC → AB → AL → EC`），但每循環淨產出 **`+4.3776` 能量**。
- **無熱庫與單向生能**：`EvolutionWorldSimulation.cs:1666` 直接將 `rx.EnergyDelta * reactionEase` 加到 `org.EnergyReserve`，超額部分由 `MaxEnergyReserve = 45.0` 截斷蒸發；`Cleavage`（第 1750 行）也直接憑空補發 `extracted * 0.35` 能量給攻擊者，未從目標扣除。

### 2. 上帝視角敵我辨識＋免費圍毆鎖死突變
- `PerformInterSpeciesCleavage`（`EvolutionWorldSimulation.cs:1698`）直接以 `string.Equals(target.SpeciesId, attacker.SpeciesId)` 跳過同種，對所有不同 `SpeciesId` 的鄰居發動攻擊，**未使用任何化學受體或傳遞分子辨識**（`sp-0152` 雙器官皆無 `AllostericLigand`）。
- 攻擊成本僅 `0.22` 能量（第 1720 行），不消耗 `HC`、`TC` 或 `AL`；若搶下 2 個分子則補回 `+0.70` 能量，淨賺 `+0.48` 能量與 1 個分子。
- 結果：只要後代突變被判定為新 `SpeciesId`，立刻遭到周邊 `sp-0152` 圍毆（如快照中 `org-886507` / `sp-0298-37647B` 在 T721745–T721751 被多隻 `sp-0152` 連續 `Cleavage`，僅活 7 ticks 膜完整度即跌至 `0.038`）。

### 3. 硬寫壽命上限 241 ticks＋環境承載飽和
- `EvolutionWorldSimulation.cs:1306` 硬限制 `org.AgeTicks > 240`，導致近期死亡全數為排隊老死，而非淘汰或饑餓。
- 人口長期貼著 `CarryingCapacity = 275`，每死 1 隻即被滿能量的 `sp-0152` 立即分裂補位，新物種難以建立族群。

### 4. 能量上限過低，缺乏多器官演化誘因
- 2 個小矩陣即能讓能量穩定維持在 `43–44.4 / 45.0`；增加第 3 個器官只會拉高 `upkeep`（`organCost * 0.022`）、增加複製分子門檻，並因 `organCountChanged` 被判定為新物種而招致圍毆。

### 5. 微群落在主生態存活時形同死庫存
- 場內 `3,096` 個微群落鎖住 `18,576` 個分子（佔全宇宙 `12.9%`），且完全不含 `AL`、`TC`、`HC`。
- `EvolutionWorldSimulation.cs:2268` 僅在 `_organisms.Count == 0` 時才允許從微群落重生新生物，因此只要優勢種存活就無法藉此注入新多樣性。

### 6. 空間分佈高度偏左
- `GridX` 範圍 `0–39`，但生物平均位於 `13.7`（`x < 20` 左半區佔 `194 / 274`，即 `70.8%`；`x >= 30` 僅 `14` 隻），加劇突變體出生即貼臉遭圍毆的現象。

---

## 四、後續修正方向備忘

1. **熱力學修正**：反應 `EnergyDelta` 改由 `BaseEnergyContent` 嚴格推導（`ΔE = E_in - E_out - 損耗`），確保任何閉環淨收益 `≤ 0`；取消 `Cleavage` 無損生能。
2. **生化辨識修正**：移除 `SpeciesId` 字串比對，改以膜矩陣相似度／特定辨識分子判定敵我，並為辨識與水解攻擊加上真實分子消耗與能量門檻。
3. **打破鎖死**：放寬或移除硬性 `AgeTicks > 240`、改用自然衰老／擁擠懲罰，並允許微群落在低密度區獨立湧現新物種或將營養羽流分區配置。
