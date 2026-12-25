using ChemBio.Core.Contracts;

namespace ChemBio.Core.EnvMapping;

/// <summary>
/// Deterministic, zero-I/O mapper from static hardware profile and live system telemetry
/// to an 8-category <see cref="MoleculePool"/> environment pulse.
/// Stateful: <see cref="EnvironmentPulse.DisturbanceIntensity"/> depends on the preceding samples,
/// so the same sample sequence yields the same pulse sequence. Not thread-safe.
/// </summary>
[TreeModule(Priority = 10)]
public sealed class DynamicEnvironmentMapper : IEnvironmentMapper
{
    private const double MinReactionEase = 0.35;
    private const double MaxReactionEase = 1.85;
    private const double MinDiffusionRate = 0.05;
    private const double MaxDiffusionRate = 0.55;
    private const double BytesPerKb = 1024.0;
    private const double IoLogDenominator = 6.5;
    private const int DisturbanceWindowSamples = 30;

    private readonly double[] _changes = new double[DisturbanceWindowSamples];
    private int _nextChange;
    private double? _previousCpu;
    private double? _previousMemory;
    private double? _previousDisk;
    private double? _previousNetwork;

    public EnvironmentPulse MapToEnvironmentPulse(HardwareProfile hardware, SystemTelemetrySample telemetry)
    {
        ArgumentNullException.ThrowIfNull(hardware);
        ArgumentNullException.ThrowIfNull(telemetry);

        var (hardwareScale, maxHotspots) = ComputeHardwareBaseline(hardware);

        var (coreMean, coreImbalance, validCoreCount) = AnalyzePerCoreLoads(telemetry.PerCoreLoads);
        double cpuLoad = double.IsFinite(telemetry.TotalCpuLoad)
            ? SanitizeUnit(telemetry.TotalCpuLoad)
            : (validCoreCount > 0 ? coreMean : 0.0);

        double memUtil = SanitizeUnit(telemetry.MemoryUtilization);

        double diskReadLog = CompressBytesPerSec(telemetry.DiskReadBytesPerSec);
        double diskWriteLog = CompressBytesPerSec(telemetry.DiskWriteBytesPerSec);
        double diskActivity = 0.5 * (diskReadLog + diskWriteLog);

        double netRxLog = CompressBytesPerSec(telemetry.NetworkReceiveBytesPerSec);
        double netTxLog = CompressBytesPerSec(telemetry.NetworkSendBytesPerSec);
        double netActivity = 0.5 * (netRxLog + netTxLog);

        PowerSourceKind powerSource = Enum.IsDefined(telemetry.PowerSource)
            ? telemetry.PowerSource
            : PowerSourceKind.Unknown;
        double batteryLevel = SanitizeUnit(
            telemetry.BatteryLevel,
            fallback: powerSource == PowerSourceKind.AC ? 1.0 : 0.5);

        double circadian = NormalizeCircadianPhase(telemetry.CircadianPhase);
        double circadianWave = Math.Sin(circadian * 2.0 * Math.PI);
        double circadianDayArc = Math.Sin(circadian * Math.PI);

        var inflow = ComputeMoleculeInflow(
            hardwareScale,
            cpuLoad,
            coreImbalance,
            memUtil,
            diskReadLog,
            diskWriteLog,
            diskActivity,
            netRxLog,
            netTxLog,
            powerSource,
            batteryLevel,
            circadian,
            circadianDayArc);

        double disturbanceIntensity = UpdateDisturbance(
            double.IsFinite(telemetry.TotalCpuLoad) || validCoreCount > 0 ? cpuLoad : null,
            double.IsFinite(telemetry.MemoryUtilization) ? memUtil : null,
            double.IsFinite(telemetry.DiskReadBytesPerSec) && double.IsFinite(telemetry.DiskWriteBytesPerSec)
                ? diskActivity
                : null,
            double.IsFinite(telemetry.NetworkReceiveBytesPerSec) && double.IsFinite(telemetry.NetworkSendBytesPerSec)
                ? netActivity
                : null);

        double reactionEase = ComputeReactionEase(cpuLoad, coreImbalance, memUtil, powerSource, batteryLevel, circadianWave);
        double diffusionRate = ComputeDiffusionRate(cpuLoad, memUtil, netActivity, powerSource, batteryLevel, circadianWave);
        double dominantHueShift = ComputeDominantHueShift(circadian, cpuLoad, coreImbalance, netActivity);
        InflowPattern pattern = SelectInflowPattern(cpuLoad, coreImbalance, diskActivity, netActivity, circadianWave);

        double hotspotDrive = Math.Clamp(
            (0.45 * cpuLoad) + (0.35 * coreImbalance) + (0.20 * Math.Max(diskActivity, netActivity)),
            0.0,
            1.0);
        int activeHotspotCount = Math.Clamp(
            1 + (int)Math.Round(hotspotDrive * (maxHotspots - 1)),
            1,
            maxHotspots);

        return new EnvironmentPulse(
            MoleculeInflow: inflow,
            Pattern: pattern,
            DisturbanceIntensity: disturbanceIntensity,
            ReactionEase: reactionEase,
            DiffusionRate: diffusionRate,
            DominantHueShift: dominantHueShift,
            ActiveHotspotCount: activeHotspotCount);
    }

    // Largest sample-to-sample change among the four channels, averaged over a sliding window.
    // Samples not yet seen count as unchanged.
    private double UpdateDisturbance(double? cpu, double? memory, double? disk, double? network)
    {
        double change = Math.Max(
            Math.Max(TakeChange(ref _previousCpu, cpu), TakeChange(ref _previousMemory, memory)),
            Math.Max(TakeChange(ref _previousDisk, disk), TakeChange(ref _previousNetwork, network)));

        _changes[_nextChange] = change;
        _nextChange = (_nextChange + 1) % DisturbanceWindowSamples;

        // Summed afresh each time so a steady signal returns exactly to zero.
        double sum = 0.0;
        foreach (double value in _changes)
        {
            sum += value;
        }

        return sum / DisturbanceWindowSamples;
    }

    // A missing (non-finite) reading leaves the channel's last good value in place.
    private static double TakeChange(ref double? previous, double? current)
    {
        if (current is not double value)
        {
            return 0.0;
        }

        double change = previous is double last ? Math.Abs(value - last) : 0.0;
        previous = value;
        return change;
    }

    private static (double HardwareScale, int MaxHotspots) ComputeHardwareBaseline(HardwareProfile hardware)
    {
        int cores = Math.Max(1, hardware.LogicalCoreCount);
        long memoryMb = Math.Max(512L, hardware.TotalMemoryMb);
        int monitors = Math.Max(1, hardware.MonitorCount);

        double memoryGb = memoryMb / 1024.0;
        double coreScale = 0.65 + (0.35 * Math.Log2(cores + 1.0));
        double memScale = 0.70 + (0.22 * Math.Log2(memoryGb + 1.0));
        double monitorScale = 1.0 + (0.18 * Math.Log2(monitors));

        double hardwareScale = Math.Clamp(
            (0.50 * coreScale) + (0.35 * memScale) + (0.15 * monitorScale),
            0.75,
            3.0);

        double rawMaxHotspots = 1.0
            + (0.75 * Math.Log2(cores))
            + (1.20 * Math.Log2(monitors))
            + (0.40 * Math.Log2(Math.Max(1.0, memoryGb / 4.0) + 1.0));
        int maxHotspots = Math.Clamp((int)Math.Round(rawMaxHotspots), 2, 10);

        return (hardwareScale, maxHotspots);
    }

    private static MoleculePool ComputeMoleculeInflow(
        double hardwareScale,
        double cpuLoad,
        double coreImbalance,
        double memUtil,
        double diskReadLog,
        double diskWriteLog,
        double diskActivity,
        double netRxLog,
        double netTxLog,
        PowerSourceKind powerSource,
        double batteryLevel,
        double circadian,
        double circadianDayArc)
    {
        double acBonus = powerSource == PowerSourceKind.AC ? 1.0 : 0.35 * batteryLevel;

        // CPU total load + per-core imbalance drive energetic and redox turnover.
        double energyRaw = (2.2 + (5.2 * cpuLoad) + (2.4 * coreImbalance) + (0.8 * acBonus)) * hardwareScale;
        double redoxRaw = (1.6 + (3.2 * cpuLoad) + (2.6 * coreImbalance) + (0.9 * (1.0 - (Math.Abs(circadian - 0.5) * 2.0))) + (0.8 * acBonus)) * hardwareScale;

        // Memory utilization shifts the CatalyticResidue / HydrolyticCleaver balance toward cleavage under crowding.
        double memCrowding = Math.Pow(memUtil, 1.35);
        double catalyticRaw = (2.4 + (3.4 * (1.0 - (0.55 * memUtil))) + (1.0 - Math.Abs(memUtil - 0.45))) * hardwareScale;
        double hydrolyticRaw = (1.2 + (5.0 * memCrowding) + (1.2 * diskActivity)) * hardwareScale;

        // Disk read/write (log-compressed) drives structural barrier and template turnover.
        double barrierRaw = (2.4 + (3.8 * diskWriteLog) + (1.8 * diskReadLog) + (1.2 * memUtil)) * hardwareScale;
        double templateRaw = (1.8 + (3.4 * diskReadLog) + (2.4 * diskWriteLog) + circadianDayArc) * hardwareScale;

        // Network rx/tx (log-compressed) drives regulatory signaling and transmembrane transport.
        double ligandRaw = (1.4 + (4.2 * netRxLog) + (1.8 * netTxLog)) * hardwareScale;
        double carrierRaw = (1.4 + (4.0 * netTxLog) + (2.0 * netRxLog)) * hardwareScale;

        return new MoleculePool(
            AmphiphilicBarrier: ToNonNegativeInt(barrierRaw),
            CatalyticResidue: ToNonNegativeInt(catalyticRaw),
            EnergyCarrier: ToNonNegativeInt(energyRaw),
            TemplateMonomer: ToNonNegativeInt(templateRaw),
            RedoxMediator: ToNonNegativeInt(redoxRaw),
            AllostericLigand: ToNonNegativeInt(ligandRaw),
            TransmembraneCarrier: ToNonNegativeInt(carrierRaw),
            HydrolyticCleaver: ToNonNegativeInt(hydrolyticRaw));
    }

    private static double ComputeReactionEase(
        double cpuLoad,
        double coreImbalance,
        double memUtil,
        PowerSourceKind powerSource,
        double batteryLevel,
        double circadianWave)
    {
        double powerBase = powerSource switch
        {
            PowerSourceKind.AC => 1.15,
            PowerSourceKind.Battery => 0.50 + (0.45 * batteryLevel),
            _ => 0.90
        };

        double crowdingPenalty = Math.Max(0.0, memUtil - 0.70) * 0.65;
        double steadyComputeBoost = 0.18 * cpuLoad * (1.0 - coreImbalance);
        double rawEase = powerBase + steadyComputeBoost + (0.12 * circadianWave) - crowdingPenalty;

        return Math.Clamp(rawEase, MinReactionEase, MaxReactionEase);
    }

    private static double ComputeDiffusionRate(
        double cpuLoad,
        double memUtil,
        double netActivity,
        PowerSourceKind powerSource,
        double batteryLevel,
        double circadianWave)
    {
        double powerFactor = powerSource switch
        {
            PowerSourceKind.AC => 1.0,
            PowerSourceKind.Battery => 0.65 + (0.35 * batteryLevel),
            _ => 0.85
        };

        double rawDiffusion = (0.14
            + (0.16 * cpuLoad)
            + (0.11 * (1.0 - (memUtil * 0.45)))
            + (0.08 * netActivity)
            + (0.04 * circadianWave)) * powerFactor;

        return Math.Clamp(rawDiffusion, MinDiffusionRate, MaxDiffusionRate);
    }

    private static double ComputeDominantHueShift(
        double circadian,
        double cpuLoad,
        double coreImbalance,
        double netActivity)
    {
        double rawAngle = (circadian * 360.0) - 180.0 + (22.0 * (cpuLoad - netActivity)) + (10.0 * coreImbalance);
        double wrapped = (((rawAngle + 180.0) % 360.0) + 360.0) % 360.0 - 180.0;
        return Math.Clamp(wrapped, -180.0, 180.0);
    }

    private static InflowPattern SelectInflowPattern(
        double cpuLoad,
        double coreImbalance,
        double diskActivity,
        double netActivity,
        double circadianWave)
    {
        double peakIo = Math.Max(diskActivity, netActivity);
        double pulseBurstScore = (coreImbalance * 1.15)
            + (cpuLoad * coreImbalance * 0.55)
            + (Math.Max(0.0, peakIo - 0.50) * 0.80);
        double thermalPlumeScore = (cpuLoad * 1.05)
            + (coreImbalance * 0.25)
            - (coreImbalance > 0.45 ? 0.25 : 0.0);
        double perimeterFluxScore = (netActivity * 0.75)
            + (diskActivity * 0.55)
            + (Math.Abs(netActivity - diskActivity) * 0.15);
        double uniformScore = ((1.0 - cpuLoad) * 0.45)
            + ((1.0 - coreImbalance) * 0.25)
            + ((1.0 - peakIo) * 0.20)
            - (Math.Abs(circadianWave) * 0.35);
        double circadianWaveScore = 0.35
            + (0.35 * Math.Abs(circadianWave))
            + ((1.0 - cpuLoad) * 0.20);

        InflowPattern bestPattern = InflowPattern.CircadianWave;
        double bestScore = circadianWaveScore;

        if (pulseBurstScore > bestScore)
        {
            bestScore = pulseBurstScore;
            bestPattern = InflowPattern.PulseBurst;
        }

        if (thermalPlumeScore > bestScore)
        {
            bestScore = thermalPlumeScore;
            bestPattern = InflowPattern.ThermalPlume;
        }

        if (perimeterFluxScore > bestScore)
        {
            bestScore = perimeterFluxScore;
            bestPattern = InflowPattern.PerimeterFlux;
        }

        if (uniformScore > bestScore)
        {
            bestPattern = InflowPattern.Uniform;
        }

        return bestPattern;
    }

    private static (double Mean, double Imbalance, int ValidCount) AnalyzePerCoreLoads(IReadOnlyList<double>? loads)
    {
        if (loads is null || loads.Count == 0)
        {
            return (0.0, 0.0, 0);
        }

        int validCount = 0;
        double mean = 0.0;
        double m2 = 0.0;
        double min = double.PositiveInfinity;
        double max = double.NegativeInfinity;

        for (int i = 0; i < loads.Count; i++)
        {
            double raw = loads[i];
            if (!double.IsFinite(raw))
            {
                continue;
            }

            double val = Math.Clamp(raw, 0.0, 1.0);
            validCount++;

            double delta = val - mean;
            mean += delta / validCount;
            double delta2 = val - mean;
            m2 += delta * delta2;

            if (val < min)
            {
                min = val;
            }

            if (val > max)
            {
                max = val;
            }
        }

        if (validCount < 2)
        {
            return (mean, 0.0, validCount);
        }

        double stdDev = Math.Sqrt(Math.Max(0.0, m2 / validCount));
        double stdDevNorm = Math.Clamp(stdDev * 2.0, 0.0, 1.0);
        double range = Math.Clamp(max - min, 0.0, 1.0);
        double imbalance = Math.Clamp((0.60 * stdDevNorm) + (0.40 * range), 0.0, 1.0);

        return (mean, imbalance, validCount);
    }

    private static double SanitizeUnit(double value, double fallback = 0.0)
    {
        return double.IsFinite(value) ? Math.Clamp(value, 0.0, 1.0) : fallback;
    }

    private static double CompressBytesPerSec(double bytesPerSec)
    {
        if (!double.IsFinite(bytesPerSec) || bytesPerSec <= 0.0)
        {
            return 0.0;
        }

        return Math.Clamp(Math.Log10(1.0 + (bytesPerSec / BytesPerKb)) / IoLogDenominator, 0.0, 1.0);
    }

    private static double NormalizeCircadianPhase(double rawPhase)
    {
        if (!double.IsFinite(rawPhase))
        {
            return 0.5;
        }

        double wrapped = rawPhase - Math.Floor(rawPhase);
        return double.IsFinite(wrapped) ? Math.Clamp(wrapped, 0.0, 1.0) : 0.5;
    }

    private static int ToNonNegativeInt(double value)
    {
        if (!double.IsFinite(value) || value <= 0.0)
        {
            return 0;
        }

        return Math.Max(0, (int)Math.Round(value));
    }
}
