namespace ChemBio.Core.Contracts;

public sealed record AppSettings
{
    public int TargetFps { get; init; } = 30;
    public double VisualIntensity { get; init; } = 0.85;
    public bool EnableWallpaperHost { get; init; } = true;
    public bool PauseOnBatteryLow { get; init; } = true;
    public double BatteryThreshold { get; init; } = 0.2;
    public SimulationParameters Simulation { get; init; } = new();
    public string? SnapshotSavePath { get; init; }
}

public interface IWallpaperRenderer : IDisposable
{
    void Initialize(int width, int height);
    void Render(WorldRenderSnapshot snapshot, EnvironmentPulse pulse, AppSettings settings);
    void Resize(int width, int height);
}

public interface IBgraFrameProvider
{
    int FrameWidth { get; }
    int FrameHeight { get; }
    bool TryCopyBgra32(byte[] destination, int strideBytes);
}

public interface ILabWindow
{
    void ShowLab(IWorldSimulation simulation, AppSettings settings);
    void UpdateStats(WorldStats stats, EnvironmentPulse pulse);
    event EventHandler<AppSettings>? SettingsChanged;
}

public interface IWallpaperHost : IDisposable
{
    bool IsAttached { get; }
    void Attach(IWallpaperRenderer renderer);
    void Detach();
    void PumpFrame(WorldRenderSnapshot snapshot, EnvironmentPulse pulse, AppSettings settings);
}

public interface IWallpaperApplicationHost : IWallpaperHost
{
    void RunApplication(
        IWorldSimulation simulation,
        ISystemTelemetryReader telemetryReader,
        IEnvironmentMapper environmentMapper,
        IWallpaperRenderer renderer,
        ILabWindow labWindow,
        AppSettings initialSettings,
        Action? shutdownAction = null);
}

public sealed record OptimizationResult(
    SimulationParameters BestParameters,
    double FitnessScore,
    int EvaluatedTrials,
    int TotalTicksSimulated,
    WorldStats FinalStats,
    string Summary);

public interface IOptimizerRunner
{
    OptimizationResult RunOptimization(
        SimulationParameters seedParameters,
        IChemistryRules chemistry,
        int trials,
        int ticksPerTrial);
}
