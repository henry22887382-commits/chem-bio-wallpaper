using ChemBio.Core;
using ChemBio.Core.Contracts;
using ChemBio.Core.Placeholders;

namespace ChemBio.Optimizer.Search;

internal enum WorkloadPhase : byte
{
    IdleStandby = 0,
    CompileGamePulse = 1,
    NetworkMultitask = 2,
    ExtremeShock = 3,
    NightBatteryRecovery = 4
}

internal readonly record struct WorkloadStep(
    int Tick,
    WorkloadPhase Phase,
    SystemTelemetrySample Telemetry,
    EnvironmentPulse Pulse,
    bool IsJumpShock = false);

internal static class WorkloadTrajectoryGenerator
{
    private const int PhaseCount = 5;

    public static HardwareProfile CreateReferenceHardwareProfile() =>
        new(
            LogicalCoreCount: 16,
            TotalMemoryMb: 32_768,
            VirtualScreenWidth: 2560,
            VirtualScreenHeight: 1440,
            MonitorCount: 2);

    public static IReadOnlyList<WorkloadStep> GenerateTrajectory(
        int ticksPerTrial,
        int baseSeed,
        bool calm = false)
    {
        int safeTicks = Math.Max(1, ticksPerTrial);
        var mapper = ModuleResolver.Resolve<IEnvironmentMapper, PlaceholderEnvironmentMapper>(
            typeof(WorkloadTrajectoryGenerator).Assembly,
            typeof(IEnvironmentMapper).Assembly);
        var hardware = CreateReferenceHardwareProfile();
        var phaseBounds = AllocatePhaseLengths(safeTicks);
        var steps = new WorkloadStep[safeTicks];
        var baseTime = new DateTimeOffset(2026, 1, 15, 8, 0, 0, TimeSpan.Zero);

        // Deterministic OU-like smooth drift state + occasional discrete shocks/jumps.
        var rng = new Random(unchecked(baseSeed ^ 0x51A7BEEF));
        double ouDisturbance = 0.0;
        double ouReactionEase = 0.0;
        double ouDiffusion = 0.0;
        double ouInflow = 0.0;
        int jumpCooldown = Math.Max(6, safeTicks / 8);
        int activeJumpTicks = 0;
        double jumpDisturbBoost = 0.0;
        double jumpEaseShift = 0.0;
        double jumpDiffShift = 0.0;
        double jumpInflowScale = 1.0;

        int tick = 0;
        for (int p = 0; p < PhaseCount && tick < safeTicks; p++)
        {
            var phase = (WorkloadPhase)p;
            int length = phaseBounds[p];
            for (int local = 0; local < length && tick < safeTicks; local++)
            {
                double progress = length <= 1 ? 0.5 : (double)local / (length - 1);
                var telemetry = BuildTelemetrySample(
                    phase,
                    progress,
                    tick,
                    hardware.LogicalCoreCount,
                    baseTime.AddSeconds(tick * 2),
                    baseSeed);
                var basePulse = mapper.MapToEnvironmentPulse(hardware, telemetry);

                // Smooth Ornstein-Uhlenbeck-like mean-reverting drift.
                ouDisturbance = StepOu(ouDisturbance, theta: 0.14, sigma: 0.055, rng);
                ouReactionEase = StepOu(ouReactionEase, theta: 0.12, sigma: 0.050, rng);
                ouDiffusion = StepOu(ouDiffusion, theta: 0.12, sigma: 0.045, rng);
                ouInflow = StepOu(ouInflow, theta: 0.10, sigma: 0.065, rng);

                bool isJumpShock = false;
                if (activeJumpTicks > 0)
                {
                    isJumpShock = true;
                    activeJumpTicks--;
                    if (activeJumpTicks == 0)
                    {
                        jumpDisturbBoost = 0.0;
                        jumpEaseShift = 0.0;
                        jumpDiffShift = 0.0;
                        jumpInflowScale = 1.0;
                    }
                }
                else if (safeTicks >= 30 && tick >= jumpCooldown && tick < safeTicks - Math.Max(10, safeTicks / 8))
                {
                    if (rng.NextDouble() < 0.045)
                    {
                        isJumpShock = true;
                        activeJumpTicks = rng.Next(4, 10);
                        jumpCooldown = tick + rng.Next(24, 52);

                        // Alternate between harsh disturbance spike and sudden scarcity/flux shift.
                        if (rng.NextDouble() < 0.65)
                        {
                            jumpDisturbBoost = 0.30 + (rng.NextDouble() * 0.45);
                            jumpEaseShift = -0.15 - (rng.NextDouble() * 0.18);
                            jumpDiffShift = 0.08 + (rng.NextDouble() * 0.20);
                            jumpInflowScale = 0.55 + (rng.NextDouble() * 0.35);
                        }
                        else
                        {
                            jumpDisturbBoost = 0.15 + (rng.NextDouble() * 0.25);
                            jumpEaseShift = 0.12 + (rng.NextDouble() * 0.16);
                            jumpDiffShift = -0.10 + (rng.NextDouble() * 0.28);
                            jumpInflowScale = 1.35 + (rng.NextDouble() * 0.55);
                        }
                    }
                }

                double inflowFactor = Math.Clamp((1.0 + ouInflow) * jumpInflowScale, 0.35, 2.15);
                var driftedInflow = ScaleInflow(basePulse.MoleculeInflow, inflowFactor);
                double driftedDisturbance = Math.Clamp(basePulse.DisturbanceIntensity + ouDisturbance + jumpDisturbBoost, 0.0, 1.45);
                double driftedEase = Math.Clamp(basePulse.ReactionEase + ouReactionEase + jumpEaseShift, 0.20, 1.85);
                double driftedDiffusion = Math.Clamp(basePulse.DiffusionRate + ouDiffusion + jumpDiffShift, 0.05, 1.40);
                double driftedHue = (basePulse.DominantHueShift + (ouInflow * 18.0) + 360.0) % 360.0;

                var pattern = isJumpShock ? InflowPattern.PulseBurst : basePulse.Pattern;
                int hotspots = isJumpShock
                    ? Math.Max(basePulse.ActiveHotspotCount, 3)
                    : basePulse.ActiveHotspotCount;

                var pulse = basePulse with
                {
                    MoleculeInflow = driftedInflow,
                    Pattern = pattern,
                    DisturbanceIntensity = driftedDisturbance,
                    ReactionEase = driftedEase,
                    DiffusionRate = driftedDiffusion,
                    DominantHueShift = driftedHue,
                    ActiveHotspotCount = hotspots
                };

                // Calm variant: same phase schedule, but no environmental change, noise or shocks.
                if (calm)
                {
                    pulse = basePulse with { DisturbanceIntensity = 0.0 };
                    isJumpShock = false;
                }

                steps[tick] = new WorkloadStep(tick, phase, telemetry, pulse, isJumpShock);
                tick++;
            }
        }

        return steps;
    }

    private static double StepOu(double current, double theta, double sigma, Random rng)
    {
        // Triangular zero-mean noise in [-1, 1] scaled by sigma.
        double noise = (rng.NextDouble() + rng.NextDouble()) - 1.0;
        double next = current - (theta * current) + (sigma * noise);
        return Math.Clamp(next, -0.45, 0.45);
    }

    private static MoleculePool ScaleInflow(MoleculePool source, double factor)
    {
        static int ScaleCount(int value, double f) =>
            value <= 0 ? 0 : Math.Max(0, (int)Math.Round(value * f, MidpointRounding.AwayFromZero));

        return new MoleculePool(
            AmphiphilicBarrier: ScaleCount(source.AmphiphilicBarrier, factor),
            CatalyticResidue: ScaleCount(source.CatalyticResidue, factor),
            EnergyCarrier: ScaleCount(source.EnergyCarrier, factor),
            TemplateMonomer: ScaleCount(source.TemplateMonomer, factor),
            RedoxMediator: ScaleCount(source.RedoxMediator, factor),
            AllostericLigand: ScaleCount(source.AllostericLigand, factor),
            TransmembraneCarrier: ScaleCount(source.TransmembraneCarrier, factor),
            HydrolyticCleaver: ScaleCount(source.HydrolyticCleaver, factor),
            DamagedMolecule: ScaleCount(source.DamagedMolecule, factor),
            SpentEnergyCarrier: ScaleCount(source.SpentEnergyCarrier, factor));
    }

    private static int[] AllocatePhaseLengths(int totalTicks)
    {
        if (totalTicks < PhaseCount)
        {
            var shortCounts = new int[PhaseCount];
            for (int i = 0; i < totalTicks; i++)
            {
                shortCounts[i] = 1;
            }

            return shortCounts;
        }

        double[] weights = [0.18, 0.22, 0.20, 0.16, 0.24];
        var counts = new int[PhaseCount];
        int assigned = 0;

        for (int i = 0; i < PhaseCount; i++)
        {
            counts[i] = Math.Max(1, (int)Math.Floor(totalTicks * weights[i]));
            assigned += counts[i];
        }

        int cursor = 0;
        while (assigned < totalTicks)
        {
            counts[cursor % PhaseCount]++;
            assigned++;
            cursor++;
        }

        while (assigned > totalTicks)
        {
            int idx = cursor % PhaseCount;
            if (counts[idx] > 1)
            {
                counts[idx]--;
                assigned--;
            }

            cursor++;
        }

        return counts;
    }

    private static SystemTelemetrySample BuildTelemetrySample(
        WorkloadPhase phase,
        double progress,
        int tick,
        int coreCount,
        DateTimeOffset timestamp,
        int baseSeed)
    {
        double phaseWave = Math.Sin((progress * Math.PI * 3.0) + (baseSeed * 0.13));
        double fastWave = Math.Sin((tick * 1.17) + (baseSeed * 0.07));
        double spikePulse = 0.5 + (0.5 * Math.Sin((progress * Math.PI * 5.0) + (tick * 0.45)));

        return phase switch
        {
            WorkloadPhase.IdleStandby => CreateIdleSample(progress, phaseWave, coreCount, timestamp),
            WorkloadPhase.CompileGamePulse => CreateCompileGameSample(progress, phaseWave, spikePulse, coreCount, timestamp),
            WorkloadPhase.NetworkMultitask => CreateNetworkMultitaskSample(progress, phaseWave, fastWave, coreCount, timestamp),
            WorkloadPhase.ExtremeShock => CreateExtremeShockSample(progress, fastWave, spikePulse, coreCount, timestamp),
            WorkloadPhase.NightBatteryRecovery => CreateNightBatterySample(progress, phaseWave, coreCount, timestamp),
            _ => CreateIdleSample(progress, phaseWave, coreCount, timestamp)
        };
    }

    private static SystemTelemetrySample CreateIdleSample(
        double progress,
        double wave,
        int coreCount,
        DateTimeOffset timestamp)
    {
        double cpu = Math.Clamp(0.11 + (0.03 * wave), 0.05, 0.20);
        var cores = BuildCoreLoads(coreCount, cpu, spread: 0.04, skewedHotCores: 0, wave);

        return new SystemTelemetrySample(
            Timestamp: timestamp,
            TotalCpuLoad: cpu,
            PerCoreLoads: cores,
            MemoryUtilization: Math.Clamp(0.31 + (0.03 * progress), 0.25, 0.38),
            DiskReadBytesPerSec: 48_000.0 + (20_000.0 * Math.Abs(wave)),
            DiskWriteBytesPerSec: 28_000.0 + (16_000.0 * Math.Abs(wave)),
            NetworkReceiveBytesPerSec: 18_000.0 + (10_000.0 * Math.Abs(wave)),
            NetworkSendBytesPerSec: 10_000.0 + (6_000.0 * Math.Abs(wave)),
            PowerSource: PowerSourceKind.AC,
            BatteryLevel: 1.0,
            CircadianPhase: 0.22 + (0.12 * progress));
    }

    private static SystemTelemetrySample CreateCompileGameSample(
        double progress,
        double wave,
        double spike,
        int coreCount,
        DateTimeOffset timestamp)
    {
        double cpu = Math.Clamp(0.72 + (0.18 * spike) + (0.06 * wave), 0.62, 0.96);
        var cores = BuildCoreLoads(coreCount, cpu, spread: 0.45, skewedHotCores: Math.Max(2, coreCount / 3), wave);

        return new SystemTelemetrySample(
            Timestamp: timestamp,
            TotalCpuLoad: cpu,
            PerCoreLoads: cores,
            MemoryUtilization: Math.Clamp(0.62 + (0.14 * progress) + (0.04 * wave), 0.55, 0.82),
            DiskReadBytesPerSec: 24_000_000.0 + (32_000_000.0 * spike),
            DiskWriteBytesPerSec: 65_000_000.0 + (115_000_000.0 * spike),
            NetworkReceiveBytesPerSec: 650_000.0 + (900_000.0 * Math.Abs(wave)),
            NetworkSendBytesPerSec: 380_000.0 + (550_000.0 * Math.Abs(wave)),
            PowerSource: PowerSourceKind.AC,
            BatteryLevel: 1.0,
            CircadianPhase: 0.36 + (0.14 * progress));
    }

    private static SystemTelemetrySample CreateNetworkMultitaskSample(
        double progress,
        double wave,
        double fastWave,
        int coreCount,
        DateTimeOffset timestamp)
    {
        double cpu = Math.Clamp(0.45 + (0.12 * wave) + (0.05 * fastWave), 0.32, 0.65);
        var cores = BuildCoreLoads(coreCount, cpu, spread: 0.24, skewedHotCores: Math.Max(1, coreCount / 4), fastWave);

        return new SystemTelemetrySample(
            Timestamp: timestamp,
            TotalCpuLoad: cpu,
            PerCoreLoads: cores,
            MemoryUtilization: Math.Clamp(0.58 + (0.12 * Math.Sin(progress * Math.PI)), 0.52, 0.74),
            DiskReadBytesPerSec: 6_000_000.0 + (9_000_000.0 * Math.Abs(wave)),
            DiskWriteBytesPerSec: 12_000_000.0 + (16_000_000.0 * Math.Abs(fastWave)),
            NetworkReceiveBytesPerSec: 75_000_000.0 + (90_000_000.0 * (0.5 + (0.5 * wave))),
            NetworkSendBytesPerSec: 28_000_000.0 + (45_000_000.0 * (0.5 + (0.5 * fastWave))),
            PowerSource: PowerSourceKind.AC,
            BatteryLevel: 1.0,
            CircadianPhase: 0.52 + (0.14 * progress));
    }

    private static SystemTelemetrySample CreateExtremeShockSample(
        double progress,
        double fastWave,
        double spike,
        int coreCount,
        DateTimeOffset timestamp)
    {
        bool burstOn = spike >= 0.35;
        double cpu = burstOn
            ? Math.Clamp(0.86 + (0.13 * Math.Abs(fastWave)), 0.80, 0.99)
            : Math.Clamp(0.45 + (0.25 * spike), 0.35, 0.75);
        var cores = BuildCoreLoads(coreCount, cpu, spread: 0.82, skewedHotCores: 2, fastWave);
        double ioScale = burstOn ? 1.0 : 0.25;

        return new SystemTelemetrySample(
            Timestamp: timestamp,
            TotalCpuLoad: cpu,
            PerCoreLoads: cores,
            MemoryUtilization: Math.Clamp(0.84 + (0.12 * spike), 0.78, 0.97),
            DiskReadBytesPerSec: (85_000_000.0 * ioScale) + (90_000_000.0 * spike),
            DiskWriteBytesPerSec: (140_000_000.0 * ioScale) + (120_000_000.0 * spike),
            NetworkReceiveBytesPerSec: (95_000_000.0 * ioScale) + (110_000_000.0 * Math.Abs(fastWave)),
            NetworkSendBytesPerSec: (65_000_000.0 * ioScale) + (80_000_000.0 * spike),
            PowerSource: burstOn ? PowerSourceKind.Battery : PowerSourceKind.AC,
            BatteryLevel: Math.Clamp(0.42 - (0.18 * progress), 0.20, 0.50),
            CircadianPhase: 0.68 + (0.10 * progress));
    }

    private static SystemTelemetrySample CreateNightBatterySample(
        double progress,
        double wave,
        int coreCount,
        DateTimeOffset timestamp)
    {
        double cpu = Math.Clamp(0.10 + (0.04 * (1.0 + wave) * 0.5), 0.06, 0.18);
        var cores = BuildCoreLoads(coreCount, cpu, spread: 0.06, skewedHotCores: 0, wave);
        double circadian = (0.80 + (0.30 * progress)) % 1.0;

        return new SystemTelemetrySample(
            Timestamp: timestamp,
            TotalCpuLoad: cpu,
            PerCoreLoads: cores,
            MemoryUtilization: Math.Clamp(0.42 - (0.10 * progress), 0.28, 0.45),
            DiskReadBytesPerSec: 45_000.0 + (45_000.0 * Math.Abs(wave)),
            DiskWriteBytesPerSec: 25_000.0 + (35_000.0 * Math.Abs(wave)),
            NetworkReceiveBytesPerSec: 20_000.0 + (30_000.0 * Math.Abs(wave)),
            NetworkSendBytesPerSec: 12_000.0 + (18_000.0 * Math.Abs(wave)),
            PowerSource: PowerSourceKind.Battery,
            BatteryLevel: Math.Clamp(0.38 + (0.48 * progress), 0.35, 0.90),
            CircadianPhase: circadian);
    }

    private static double[] BuildCoreLoads(
        int coreCount,
        double meanLoad,
        double spread,
        int skewedHotCores,
        double wave)
    {
        int count = Math.Max(1, coreCount);
        var loads = new double[count];

        for (int i = 0; i < count; i++)
        {
            double offset;
            if (skewedHotCores > 0)
            {
                offset = i < skewedHotCores
                    ? spread * 0.65
                    : -spread * 0.35;
            }
            else
            {
                double parity = (i % 2 == 0) ? 0.5 : -0.5;
                offset = parity * spread;
            }

            double ripple = 0.03 * wave * ((i % 3) - 1);
            loads[i] = Math.Clamp(meanLoad + offset + ripple, 0.01, 1.0);
        }

        return loads;
    }
}
