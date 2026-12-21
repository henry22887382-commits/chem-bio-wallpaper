using ChemBio.Core.Contracts;

namespace ChemBio.Core.Placeholders;

[TreeModule(Priority = 1)]
public sealed class PlaceholderTelemetryReader : ISystemTelemetryReader
{
    public HardwareProfile ReadHardwareProfile()
    {
        long memoryMb = Math.Max(1024, GC.GetGCMemoryInfo().TotalAvailableMemoryBytes / (1024 * 1024));
        return new HardwareProfile(
            LogicalCoreCount: Environment.ProcessorCount,
            TotalMemoryMb: memoryMb,
            VirtualScreenWidth: 1920,
            VirtualScreenHeight: 1080,
            MonitorCount: 1);
    }

    public SystemTelemetrySample ReadTelemetry()
    {
        var now = DateTimeOffset.Now;
        double circadian = ((now.Hour * 60) + now.Minute) / 1440.0;
        int cores = Math.Max(1, Environment.ProcessorCount);
        var perCore = new double[cores];
        for (int i = 0; i < cores; i++)
        {
            perCore[i] = 0.22 + ((i % 3) * 0.04);
        }

        return new SystemTelemetrySample(
            Timestamp: now,
            TotalCpuLoad: 0.25,
            PerCoreLoads: perCore,
            MemoryUtilization: 0.42,
            DiskReadBytesPerSec: 128_000,
            DiskWriteBytesPerSec: 64_000,
            NetworkReceiveBytesPerSec: 32_000,
            NetworkSendBytesPerSec: 16_000,
            PowerSource: PowerSourceKind.AC,
            BatteryLevel: 1.0,
            CircadianPhase: circadian);
    }
}

[TreeModule(Priority = 1)]
public sealed class PlaceholderEnvironmentMapper : IEnvironmentMapper
{
    public EnvironmentPulse MapToEnvironmentPulse(HardwareProfile hardware, SystemTelemetrySample telemetry)
    {
        ArgumentNullException.ThrowIfNull(hardware);
        ArgumentNullException.ThrowIfNull(telemetry);

        int energyInput = 4 + (int)Math.Round(telemetry.TotalCpuLoad * 8.0);
        int barrierInput = 4 + (int)Math.Round(telemetry.MemoryUtilization * 6.0);
        int catalyticInput = 3 + (int)Math.Round((1.0 - telemetry.TotalCpuLoad) * 4.0);
        int templateInput = 3 + (int)Math.Round(telemetry.CircadianPhase * 4.0);
        int redoxInput = 3 + (telemetry.PowerSource == PowerSourceKind.AC ? 3 : 1);

        var inflow = new MoleculePool(
            AmphiphilicBarrier: barrierInput,
            CatalyticResidue: catalyticInput,
            EnergyCarrier: energyInput,
            TemplateMonomer: templateInput,
            RedoxMediator: redoxInput,
            AllostericLigand: 3,
            TransmembraneCarrier: 2,
            HydrolyticCleaver: 2);

        return new EnvironmentPulse(
            MoleculeInflow: inflow,
            Pattern: telemetry.TotalCpuLoad > 0.6 ? InflowPattern.ThermalPlume : InflowPattern.CircadianWave,
            DisturbanceIntensity: Math.Clamp(0.15 + telemetry.TotalCpuLoad * 0.35, 0.05, 0.95),
            ReactionEase: telemetry.PowerSource == PowerSourceKind.AC ? 1.05 : 0.85,
            DiffusionRate: 0.18 + telemetry.MemoryUtilization * 0.12,
            DominantHueShift: telemetry.CircadianPhase * 360.0,
            ActiveHotspotCount: Math.Clamp(hardware.LogicalCoreCount / 4, 1, 6));
    }
}
