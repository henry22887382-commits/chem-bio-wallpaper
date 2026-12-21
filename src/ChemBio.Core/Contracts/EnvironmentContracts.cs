namespace ChemBio.Core.Contracts;

public sealed record HardwareProfile(
    int LogicalCoreCount,
    long TotalMemoryMb,
    int VirtualScreenWidth,
    int VirtualScreenHeight,
    int MonitorCount);

public enum PowerSourceKind : byte
{
    Unknown = 0,
    AC = 1,
    Battery = 2
}

public sealed record SystemTelemetrySample(
    DateTimeOffset Timestamp,
    double TotalCpuLoad,
    IReadOnlyList<double> PerCoreLoads,
    double MemoryUtilization,
    double DiskReadBytesPerSec,
    double DiskWriteBytesPerSec,
    double NetworkReceiveBytesPerSec,
    double NetworkSendBytesPerSec,
    PowerSourceKind PowerSource,
    double BatteryLevel,
    double CircadianPhase);

public enum InflowPattern : byte
{
    Uniform = 0,
    ThermalPlume = 1,
    PerimeterFlux = 2,
    PulseBurst = 3,
    CircadianWave = 4
}

public sealed record EnvironmentPulse(
    MoleculePool MoleculeInflow,
    InflowPattern Pattern,
    double DisturbanceIntensity,
    double ReactionEase,
    double DiffusionRate,
    double DominantHueShift,
    int ActiveHotspotCount);

public interface ISystemTelemetryReader
{
    HardwareProfile ReadHardwareProfile();
    SystemTelemetrySample ReadTelemetry();
}

public interface IEnvironmentMapper
{
    EnvironmentPulse MapToEnvironmentPulse(HardwareProfile hardware, SystemTelemetrySample telemetry);
}
