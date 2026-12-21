# ChemBioWallpaper 化學系統生物動態桌布

[![Platform](https://img.shields.io/badge/Platform-Windows%2010%2F11-0078D4?style=flat-square&logo=windows)](https://www.microsoft.com/windows)
[![.NET](https://img.shields.io/badge/.NET-10.0-512BD4?style=flat-square&logo=dotnet)](https://dotnet.microsoft.com/)
[![Dependencies](https://img.shields.io/badge/NuGet%20Packages-Zero-1F9D8A?style=flat-square)](ChemBioWallpaper.sln)
[![License](https://img.shields.io/badge/Mode-Local%20Simulation-2D3846?style=flat-square)](#)

一款原生、零第三方 NuGet 套件的 **Windows 10/11 系統生物學動態桌布**。  
將本機即時系統負載映射為化學流入與環境干擾，在桌布底層（`Progman` 子視窗、點擊穿透）即時演化 **三層架構 × 10 種生化功能分子** 的微觀生態，並附帶可從系統匣開啟的 **Lab 深石板暗底觀察台** 與離線參數尋優器 `ChemBio.Optimizer`。

---

## 核心特色

- **原生零相依 `.NET 10`**：不依賴 WebView、遊戲引擎或外部 NuGet 套件，純 C# / WPF / Win32 API 實作。
- **三層嚴格守恆系統**：`細胞（OrganismState） → 大分子群（Macromolecules） → 分子池（InternalPool 10 欄）`，所有物質進出、補膜與廢物轉化皆遵守質量守恆。
- **物理膜與廢物滲透壓**：細胞外膜由真實 `AB` 分子構成，磨損後直接轉化為受損小分子 `DM`（1/2 留胞內、1/2 釋胞外），需消耗胞內 `AB` 修補；`DM` 與失活能量載體 `SEC` 會增加滲透壓，須透過 `TC + EC` 主動排廢或 `SEC + RM → EC + RM` 充能回收。
- **熱力學約束**：偽化學反應的 `EnergyDelta` 嚴格由分子基礎能階與耗散損失決定，不存在零損耗永動閉環。
- **雙角色能量載體 `EC`**：游離 `EC` 為反應與主動排廢燃料（轉成 `SEC`）；嵌入大分子矩陣的結構 `EC` 則提升反應效率與錯誤率，不會自發衰變。
- **高幀率渲染管線**：深石板暗底半透明微螢光視覺風格，具備預乘 BGRA32 貼圖快取、背景濃度場快取、`LookaheadSnapshotBuffer` 預判平滑動態與 `RegionBlockLayout` 真實視野區塊渲染。
- **非阻塞背景迴圈**：模擬與渲染運行於獨立背景執行緒 `ChemBio.SimRenderLoop`，UI 主執行緒、系統匣與 Lab 觀察台維持流暢回應。
- **Windows 11 24H2/26100+ 桌布相容**：採用 `Progman` 子視窗掛載與 `WS_EX_LAYERED` 合成，點擊穿透且不遮擋桌面圖示。

---

## 系統架構

```mermaid
flowchart LR
    T["Windows 原生遙測<br/>CPU / RAM / 磁碟 / 網路 / 電源"] --> M["環境映射器<br/>DynamicEnvironmentMapper"]
    M --> W["三層 10 分子世界模擬<br/>EvolutionWorldSimulation"]
    C["化學規則與拓撲分析<br/>PseudoChemistryRules"] --> W
    W -->|"Lookahead Snapshot"| R["微螢光渲染器<br/>MathEnzymeWallpaperRenderer"]
    R --> H["Win32 桌布宿主<br/>WindowsWallpaperHost"]
    W -->|"1500ms 節流快照"| L["Lab 高級觀察台<br/>LabInspectorWindow"]
    O["離線尋優器<br/>ChemBio.Optimizer"] -->|"best_params.json"| H
```

---

## 10 種生化功能分子

| 編號 | 代號 | 角色定位 | 關鍵性質 |
| :---: | :---: | --- | --- |
| 1 | `AB` | 雙層膜建材 | 構成實體膜 `MembraneBarrierCount`，磨損轉為 `DM` |
| 2 | `CR` | 催化核心 | 驅動大分子反應網絡與代謝轉換 |
| 3 | `EC` | 高能載體 | 游離態供能（消耗後轉 `SEC`）；結構態提高效率與錯誤率 |
| 4 | `TM` | 模板單元 | 參與分子與細胞複製 |
| 5 | `RM` | 還原／再生單元 | 參與 `SEC + RM → EC + RM` 失活載體充能 |
| 6 | `AL` | 變構調節單元 | 調節反應切換與親和辨識 |
| 7 | `TC` | 跨膜門控單元 | 依 4 鄰格配對（如 `TC+AB`、`TC+EC`、`TC+TM`）決定通透與主動排廢 |
| 8 | `HC` | 裂解單元 | 影響大分子結構穩定與裂解行為 |
| 9 | `DM` | 受損分子 | 膜磨損與代謝產生的無用小分子，佔據滲透壓 |
| 10 | `SEC` | 失活能量載體 | 消耗後的 `EC`，佔據滲透壓，可經 `RM` 充能回復 |

---

## 專案結構

```text
chem-bio-wallpaper/
├── ChemBioWallpaper.sln
├── best_params.json                  # 離線尋優器產出之預設環境與演化參數
├── docs/
│   └── observations/                 # 實跑觀測紀錄
└── src/
    ├── ChemBio.Core/
    │   ├── Contracts/                # 共用介面與資料合約
    │   ├── Chemistry/                # 10 分子物化表、矩陣拓撲分析與反應規則
    │   ├── Environment/              # 系統遙測 → 化學流入與干擾映射
    │   └── World/                    # 二維網格、三層演化引擎與快照序列化
    ├── ChemBio.Optimizer/
    │   └── Search/                   # 多執行緒工作負載軌跡模擬與兩階段參數搜尋
    └── ChemBio.Wallpaper/
        ├── App.xaml(.cs)             # 啟動入口與 --smoke 驗證模式
        ├── Sensors/                  # Windows 低耗能原生遙測讀取
        ├── Host/                     # Progman/WorkerW 嵌入、系統匣與背景主迴圈
        ├── Rendering/                # 微螢光渲染器、快取與視野動態模組
        └── Lab/                      # 深石板暗底觀察台、大分子矩陣檢視與控制
```

---

## 建置與執行

### 需求
- Windows 10 / 11 (x64)
- [.NET 10 SDK](https://dotnet.microsoft.com/download)

### 建置
```powershell
dotnet build ChemBioWallpaper.sln -c Release
```

### 啟動動態桌布
```powershell
.\src\ChemBio.Wallpaper\bin\Release\net10.0-windows\ChemBio.Wallpaper.exe
```
啟動後會在右下角**系統匣**出現圖示，可從選單開啟 **Lab 觀察台**、暫停／恢復、重置宇宙或結束程式。  
程式啟動時會自動讀取工作目錄或執行檔同層的 `best_params.json`，日誌與自動存檔位於 `%LOCALAPPDATA%\ChemBioWallpaper\`。

### 快速冒煙測試（`--smoke`）
```powershell
dotnet run --no-build -c Release --project src/ChemBio.Wallpaper -- --smoke
dotnet run --no-build -c Release --project src/ChemBio.Optimizer -- --smoke
```

---

## 預設最佳參數（`best_params.json`｜E18 選擇壓力演化器 15 維尋優）

經 15 維 Halton 廣域探索 ＋ 兩階段線性插值至 `0.01` 精度，6 個獨立保留 seed × 600 ticks 驗證：`MaxDiff = 0`、`Bal = 100.0`、死亡周轉率 `28.3%`、膜完整度 `0.707`、`Gen ≥ 2` 佔比 `79.6%`（平均世代 `9.23`）、廢物佔比自然穩態下降（`dWaste = 0.00%`）、`MutationRate` 由 `0.22` 降至 `0.10`。

| 參數 | 數值 | 說明 |
| --- | :---: | --- |
| `GridWidth × GridHeight` | `32 × 18` | 世界模擬網格尺寸 |
| `BaseReactionRate` | `0.54` | 基礎反應速率 |
| `BaseDiffusionRate` | `0.87` | 基礎擴散速率 |
| `MutationRate` | `0.10` | 複製突變率 |
| `InflowMultiplier` | `2.13` | 外部環境流入倍率 |
| `DisturbanceSensitivity` | `0.74` | 系統負載干擾靈敏度 |
| `BaselineFreeScale` | `1.19` | 環境自由分子基底豐度 |
| `SporeGerminationScale` | `1.03` | 微菌落自然萌發速率 |
| `MembraneWearScale` | `0.35` | 膜 `AB` 損耗轉 `DM` 倍率 |
| `OsmoticPressureScale` | `0.43` | 滲透壓對膜壓力倍率 |
| `ActiveTransportCostScale` | `1.21` | `TC+EC` 主動搬運耗能倍率 |
| `UpkeepScale` | `0.87` | 實體 `EC → SEC` 基礎代謝倍率 |
| `SpatialGradientStrength` | `0.75` | 空間分子波動梯度強度 |
| `EcRiskRewardScale` | `2.21` | 結構 `EC` 效率與錯誤率權衡 |
| `CarryingCapacity` | `2048` | 記憶體保護用族群保險絲 |
| `RandomSeed` | `253617021` | 基準隨機種子 |

---

## Lab 觀察台功能

- 深石板暗底配色（`#141A21`–`#2D3846`），`1500 ms` 節流更新並提供「暫停更新／恢復更新」。
- 顯示即時環境脈衝、族群／物種數、10 分子總量、實體膜 `AB` 層數與廢物滲透壓佔比。
- 自動追蹤釘選目前存活的優勢細胞（不會因能量排名微小波動而跳窗），可手動點擊地圖或清單鎖定任意細胞。
- 大分子展開卡片保留展開狀態與垂直捲動位置，並以 `MatrixVisualBuilder` 視覺化 `n × m` 分子矩陣與耦合拓撲。
