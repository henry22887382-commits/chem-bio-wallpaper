using System.Diagnostics;
using System.Net.NetworkInformation;
using System.Runtime.InteropServices;
using ChemBio.Core;
using ChemBio.Core.Contracts;

namespace ChemBio.Wallpaper.Sensors;

[TreeModule(Priority = 10)]
public sealed class WindowsTelemetryReader : ISystemTelemetryReader, IDisposable
{
    private const int SystemProcessorPerformanceInformationClass = 8;
    private const long FallbackMemoryMb = 8192;
    private const int FallbackScreenWidth = 1920;
    private const int FallbackScreenHeight = 1080;

    private readonly object _sync = new();
    private readonly int _coreCount;

    private bool _disposed;

    // CPU sampling state
    private bool _hasTotalCpuBaseline;
    private ulong _prevIdleTime;
    private ulong _prevKernelTime;
    private ulong _prevUserTime;
    private double _lastTotalCpuLoad;

    // Per-core sampling state
    private bool _perCoreSupported = true;
    private bool _hasPerCoreBaseline;
    private long[] _prevCoreIdleTimes;
    private long[] _prevCoreKernelTimes;
    private long[] _prevCoreUserTimes;
    private double[] _lastPerCoreLoads;
    private byte[] _perCoreBuffer = [];

    // Network sampling state
    private bool _hasNetworkBaseline;
    private long _prevNetworkTimestamp;
    private long _prevNetworkBytesReceived;
    private long _prevNetworkBytesSent;
    private double _lastNetworkRxBytesPerSec;
    private double _lastNetworkTxBytesPerSec;

    // Disk performance counters (lazy-initialized)
    private bool _diskCountersInitialized;
    private bool _diskCountersAvailable = true;
    private PerformanceCounter? _diskReadCounter;
    private PerformanceCounter? _diskWriteCounter;

    public WindowsTelemetryReader()
    {
        _coreCount = Math.Max(1, Environment.ProcessorCount);
        _prevCoreIdleTimes = new long[_coreCount];
        _prevCoreKernelTimes = new long[_coreCount];
        _prevCoreUserTimes = new long[_coreCount];
        _lastPerCoreLoads = new double[_coreCount];

        // Seed initial baselines with zero blocking so subsequent reads have real deltas.
        CaptureInitialBaselines();
    }

    public HardwareProfile ReadHardwareProfile()
    {
        int coreCount = Math.Max(1, Environment.ProcessorCount);
        long totalMemoryMb = ReadTotalMemoryMb();
        var (virtualWidth, virtualHeight, monitorCount) = ReadDisplayTopology();

        return new HardwareProfile(
            LogicalCoreCount: coreCount,
            TotalMemoryMb: totalMemoryMb,
            VirtualScreenWidth: virtualWidth,
            VirtualScreenHeight: virtualHeight,
            MonitorCount: monitorCount);
    }

    public SystemTelemetrySample ReadTelemetry()
    {
        var now = DateTimeOffset.Now;
        double circadianPhase = Math.Clamp(now.TimeOfDay.TotalHours / 24.0, 0.0, 1.0);
        double memoryUtilization = ReadMemoryUtilization();
        var (powerSource, batteryLevel) = ReadPowerStatus();

        double totalCpuLoad;
        double[] perCoreLoads;
        double diskReadBytesPerSec;
        double diskWriteBytesPerSec;
        double netRxBytesPerSec;
        double netTxBytesPerSec;

        lock (_sync)
        {
            totalCpuLoad = SampleTotalCpuLoadLocked();
            perCoreLoads = SamplePerCoreLoadsLocked(totalCpuLoad);
            (diskReadBytesPerSec, diskWriteBytesPerSec) = SampleDiskThroughputLocked();
            (netRxBytesPerSec, netTxBytesPerSec) = SampleNetworkThroughputLocked();
        }

        return new SystemTelemetrySample(
            Timestamp: now,
            TotalCpuLoad: totalCpuLoad,
            PerCoreLoads: perCoreLoads,
            MemoryUtilization: memoryUtilization,
            DiskReadBytesPerSec: diskReadBytesPerSec,
            DiskWriteBytesPerSec: diskWriteBytesPerSec,
            NetworkReceiveBytesPerSec: netRxBytesPerSec,
            NetworkSendBytesPerSec: netTxBytesPerSec,
            PowerSource: powerSource,
            BatteryLevel: batteryLevel,
            CircadianPhase: circadianPhase);
    }

    public void Dispose()
    {
        lock (_sync)
        {
            if (_disposed)
            {
                return;
            }

            _disposed = true;
            _diskCountersAvailable = false;

            try
            {
                _diskReadCounter?.Dispose();
            }
            catch
            {
                // Ignore counter disposal failures.
            }

            try
            {
                _diskWriteCounter?.Dispose();
            }
            catch
            {
                // Ignore counter disposal failures.
            }

            _diskReadCounter = null;
            _diskWriteCounter = null;
        }
    }

    private void CaptureInitialBaselines()
    {
        lock (_sync)
        {
            _ = SampleTotalCpuLoadLocked();
            _ = SamplePerCoreLoadsLocked(_lastTotalCpuLoad);
            _ = SampleNetworkThroughputLocked();
        }
    }

    private static long ReadTotalMemoryMb()
    {
        try
        {
            var status = new MEMORYSTATUSEX
            {
                dwLength = (uint)Marshal.SizeOf<MEMORYSTATUSEX>()
            };

            if (GlobalMemoryStatusEx(ref status) && status.ullTotalPhys > 0)
            {
                return Math.Max(1L, (long)(status.ullTotalPhys / (1024UL * 1024UL)));
            }
        }
        catch
        {
            // Fall through to fallback value.
        }

        return FallbackMemoryMb;
    }

    private static double ReadMemoryUtilization()
    {
        try
        {
            var status = new MEMORYSTATUSEX
            {
                dwLength = (uint)Marshal.SizeOf<MEMORYSTATUSEX>()
            };

            if (GlobalMemoryStatusEx(ref status))
            {
                return Math.Clamp(status.dwMemoryLoad / 100.0, 0.0, 1.0);
            }
        }
        catch
        {
            // Fall through to managed GC memory info fallback.
        }

        try
        {
            var gcInfo = GC.GetGCMemoryInfo();
            if (gcInfo.TotalAvailableMemoryBytes > 0)
            {
                return Math.Clamp((double)gcInfo.MemoryLoadBytes / gcInfo.TotalAvailableMemoryBytes, 0.0, 1.0);
            }
        }
        catch
        {
            // Fall through to zero.
        }

        return 0.0;
    }

    private static (int Width, int Height, int MonitorCount) ReadDisplayTopology()
    {
        int width = FallbackScreenWidth;
        int height = FallbackScreenHeight;
        int monitorCount = 1;

        try
        {
            var virtualScreen = System.Windows.Forms.SystemInformation.VirtualScreen;
            if (virtualScreen.Width > 0 && virtualScreen.Height > 0)
            {
                width = virtualScreen.Width;
                height = virtualScreen.Height;
            }
        }
        catch
        {
            // Keep default fallback screen dimensions.
        }

        try
        {
            int count = System.Windows.Forms.Screen.AllScreens.Length;
            if (count > 0)
            {
                monitorCount = count;
            }
        }
        catch
        {
            // Keep default fallback monitor count.
        }

        return (width, height, monitorCount);
    }

    private static (PowerSourceKind Source, double BatteryLevel) ReadPowerStatus()
    {
        try
        {
            if (GetSystemPowerStatus(out SYSTEM_POWER_STATUS status))
            {
                bool hasNoBattery = status.BatteryFlag != 255 && (status.BatteryFlag & 128) != 0;

                PowerSourceKind source = status.ACLineStatus switch
                {
                    1 => PowerSourceKind.AC,
                    0 => PowerSourceKind.Battery,
                    _ => hasNoBattery ? PowerSourceKind.AC : PowerSourceKind.Unknown
                };

                double batteryLevel;
                if (hasNoBattery)
                {
                    batteryLevel = 1.0;
                }
                else if (status.BatteryLifePercent <= 100)
                {
                    batteryLevel = Math.Clamp(status.BatteryLifePercent / 100.0, 0.0, 1.0);
                }
                else
                {
                    batteryLevel = 1.0;
                }

                return (source, batteryLevel);
            }
        }
        catch
        {
            // Fall back to AC with full battery level.
        }

        return (PowerSourceKind.AC, 1.0);
    }

    private double SampleTotalCpuLoadLocked()
    {
        try
        {
            if (!GetSystemTimes(out FILETIME idleFt, out FILETIME kernelFt, out FILETIME userFt))
            {
                return _lastTotalCpuLoad;
            }

            ulong idle = FileTimeToUInt64(idleFt);
            ulong kernel = FileTimeToUInt64(kernelFt);
            ulong user = FileTimeToUInt64(userFt);

            if (!_hasTotalCpuBaseline)
            {
                _prevIdleTime = idle;
                _prevKernelTime = kernel;
                _prevUserTime = user;
                _hasTotalCpuBaseline = true;
                return _lastTotalCpuLoad;
            }

            // On Windows, kernel time includes idle time.
            ulong idleDelta = idle >= _prevIdleTime ? idle - _prevIdleTime : 0UL;
            ulong kernelDelta = kernel >= _prevKernelTime ? kernel - _prevKernelTime : 0UL;
            ulong userDelta = user >= _prevUserTime ? user - _prevUserTime : 0UL;
            ulong totalDelta = kernelDelta + userDelta;

            if (totalDelta > 0UL)
            {
                _prevIdleTime = idle;
                _prevKernelTime = kernel;
                _prevUserTime = user;

                ulong busyDelta = totalDelta >= idleDelta ? totalDelta - idleDelta : 0UL;
                _lastTotalCpuLoad = Math.Clamp((double)busyDelta / totalDelta, 0.0, 1.0);
            }
        }
        catch
        {
            // Keep last valid sample on transient failures.
        }

        return _lastTotalCpuLoad;
    }

    private double[] SamplePerCoreLoadsLocked(double fallbackCpuLoad)
    {
        if (!_perCoreSupported)
        {
            return CreateFilledCoreLoads(_coreCount, fallbackCpuLoad);
        }

        try
        {
            int structSize = Marshal.SizeOf<SYSTEM_PROCESSOR_PERFORMANCE_INFORMATION>();
            int requiredBytes = _coreCount * structSize;
            if (_perCoreBuffer.Length < requiredBytes)
            {
                _perCoreBuffer = new byte[requiredBytes];
            }

            int status;
            int returnLength;
            GCHandle pin = GCHandle.Alloc(_perCoreBuffer, GCHandleType.Pinned);
            try
            {
                IntPtr bufferPtr = pin.AddrOfPinnedObject();
                status = NtQuerySystemInformation(
                    SystemProcessorPerformanceInformationClass,
                    bufferPtr,
                    _perCoreBuffer.Length,
                    out returnLength);
            }
            finally
            {
                pin.Free();
            }

            if (status != 0 || returnLength < structSize)
            {
                // Disable per-core native query only when API is unsupported/denied; fall back cleanly.
                if (status != unchecked((int)0xC0000004))
                {
                    _perCoreSupported = false;
                }

                return CreateFilledCoreLoads(_coreCount, fallbackCpuLoad);
            }

            int returnedCores = Math.Min(_coreCount, returnLength / structSize);
            var span = MemoryMarshal.Cast<byte, SYSTEM_PROCESSOR_PERFORMANCE_INFORMATION>(
                _perCoreBuffer.AsSpan(0, returnedCores * structSize));

            if (!_hasPerCoreBaseline)
            {
                for (int i = 0; i < returnedCores; i++)
                {
                    _prevCoreIdleTimes[i] = span[i].IdleTime;
                    _prevCoreKernelTimes[i] = span[i].KernelTime;
                    _prevCoreUserTimes[i] = span[i].UserTime;
                    _lastPerCoreLoads[i] = fallbackCpuLoad;
                }

                for (int i = returnedCores; i < _coreCount; i++)
                {
                    _lastPerCoreLoads[i] = fallbackCpuLoad;
                }

                _hasPerCoreBaseline = true;
                return (double[])_lastPerCoreLoads.Clone();
            }

            for (int i = 0; i < returnedCores; i++)
            {
                long idle = span[i].IdleTime;
                long kernel = span[i].KernelTime;
                long user = span[i].UserTime;

                long idleDelta = idle >= _prevCoreIdleTimes[i] ? idle - _prevCoreIdleTimes[i] : 0L;
                long kernelDelta = kernel >= _prevCoreKernelTimes[i] ? kernel - _prevCoreKernelTimes[i] : 0L;
                long userDelta = user >= _prevCoreUserTimes[i] ? user - _prevCoreUserTimes[i] : 0L;
                long totalDelta = kernelDelta + userDelta;

                if (totalDelta > 0L)
                {
                    _prevCoreIdleTimes[i] = idle;
                    _prevCoreKernelTimes[i] = kernel;
                    _prevCoreUserTimes[i] = user;

                    long busyDelta = totalDelta >= idleDelta ? totalDelta - idleDelta : 0L;
                    _lastPerCoreLoads[i] = Math.Clamp((double)busyDelta / totalDelta, 0.0, 1.0);
                }
            }

            for (int i = returnedCores; i < _coreCount; i++)
            {
                _lastPerCoreLoads[i] = fallbackCpuLoad;
            }

            return (double[])_lastPerCoreLoads.Clone();
        }
        catch
        {
            _perCoreSupported = false;
            return CreateFilledCoreLoads(_coreCount, fallbackCpuLoad);
        }
    }

    private (double ReadBytesPerSec, double WriteBytesPerSec) SampleDiskThroughputLocked()
    {
        if (_disposed || !_diskCountersAvailable)
        {
            return (0.0, 0.0);
        }

        try
        {
            if (!_diskCountersInitialized)
            {
                _diskCountersInitialized = true;
                _diskReadCounter = new PerformanceCounter("PhysicalDisk", "Disk Read Bytes/sec", "_Total", readOnly: true);
                _diskWriteCounter = new PerformanceCounter("PhysicalDisk", "Disk Write Bytes/sec", "_Total", readOnly: true);

                // First NextValue() primes the counter baseline and returns 0.
                _ = _diskReadCounter.NextValue();
                _ = _diskWriteCounter.NextValue();
                return (0.0, 0.0);
            }

            double readRate = _diskReadCounter is not null ? _diskReadCounter.NextValue() : 0.0;
            double writeRate = _diskWriteCounter is not null ? _diskWriteCounter.NextValue() : 0.0;

            return (
                double.IsFinite(readRate) && readRate > 0.0 ? readRate : 0.0,
                double.IsFinite(writeRate) && writeRate > 0.0 ? writeRate : 0.0);
        }
        catch
        {
            _diskCountersAvailable = false;
            try { _diskReadCounter?.Dispose(); } catch { }
            try { _diskWriteCounter?.Dispose(); } catch { }
            _diskReadCounter = null;
            _diskWriteCounter = null;
            return (0.0, 0.0);
        }
    }

    private (double RxBytesPerSec, double TxBytesPerSec) SampleNetworkThroughputLocked()
    {
        try
        {
            long nowTicks = Stopwatch.GetTimestamp();
            long totalRx = 0;
            long totalTx = 0;

            foreach (NetworkInterface ni in NetworkInterface.GetAllNetworkInterfaces())
            {
                if (ni.NetworkInterfaceType is NetworkInterfaceType.Loopback or NetworkInterfaceType.Tunnel)
                {
                    continue;
                }

                try
                {
                    IPInterfaceStatistics stats = ni.GetIPStatistics();
                    if (stats.BytesReceived > 0)
                    {
                        totalRx += stats.BytesReceived;
                    }

                    if (stats.BytesSent > 0)
                    {
                        totalTx += stats.BytesSent;
                    }
                }
                catch
                {
                    // Skip adapters that do not expose IP statistics.
                }
            }

            if (!_hasNetworkBaseline)
            {
                _prevNetworkTimestamp = nowTicks;
                _prevNetworkBytesReceived = totalRx;
                _prevNetworkBytesSent = totalTx;
                _hasNetworkBaseline = true;
                return (_lastNetworkRxBytesPerSec, _lastNetworkTxBytesPerSec);
            }

            double elapsedSeconds = (double)(nowTicks - _prevNetworkTimestamp) / Stopwatch.Frequency;
            if (elapsedSeconds >= 0.005)
            {
                long rxDelta = totalRx >= _prevNetworkBytesReceived ? totalRx - _prevNetworkBytesReceived : 0L;
                long txDelta = totalTx >= _prevNetworkBytesSent ? totalTx - _prevNetworkBytesSent : 0L;

                _prevNetworkTimestamp = nowTicks;
                _prevNetworkBytesReceived = totalRx;
                _prevNetworkBytesSent = totalTx;

                _lastNetworkRxBytesPerSec = rxDelta / elapsedSeconds;
                _lastNetworkTxBytesPerSec = txDelta / elapsedSeconds;
            }
        }
        catch
        {
            // Keep last valid network throughput on transient failures.
        }

        return (_lastNetworkRxBytesPerSec, _lastNetworkTxBytesPerSec);
    }

    private static double[] CreateFilledCoreLoads(int count, double value)
    {
        var result = new double[count];
        Array.Fill(result, Math.Clamp(value, 0.0, 1.0));
        return result;
    }

    private static ulong FileTimeToUInt64(FILETIME ft)
    {
        return ((ulong)ft.dwHighDateTime << 32) | ft.dwLowDateTime;
    }

    [DllImport("kernel32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool GlobalMemoryStatusEx(ref MEMORYSTATUSEX lpBuffer);

    [DllImport("kernel32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool GetSystemTimes(
        out FILETIME lpIdleTime,
        out FILETIME lpKernelTime,
        out FILETIME lpUserTime);

    [DllImport("kernel32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool GetSystemPowerStatus(out SYSTEM_POWER_STATUS lpSystemPowerStatus);

    [DllImport("ntdll.dll")]
    private static extern int NtQuerySystemInformation(
        int systemInformationClass,
        IntPtr systemInformation,
        int systemInformationLength,
        out int returnLength);

    [StructLayout(LayoutKind.Sequential)]
    private struct FILETIME
    {
        public uint dwLowDateTime;
        public uint dwHighDateTime;
    }

    [StructLayout(LayoutKind.Sequential)]
    private struct MEMORYSTATUSEX
    {
        public uint dwLength;
        public uint dwMemoryLoad;
        public ulong ullTotalPhys;
        public ulong ullAvailPhys;
        public ulong ullTotalPageFile;
        public ulong ullAvailPageFile;
        public ulong ullTotalVirtual;
        public ulong ullAvailVirtual;
        public ulong ullAvailExtendedVirtual;
    }

    [StructLayout(LayoutKind.Sequential)]
    private struct SYSTEM_POWER_STATUS
    {
        public byte ACLineStatus;
        public byte BatteryFlag;
        public byte BatteryLifePercent;
        public byte SystemStatusFlag;
        public int BatteryLifeTime;
        public int BatteryFullLifeTime;
    }

    [StructLayout(LayoutKind.Sequential)]
    private struct SYSTEM_PROCESSOR_PERFORMANCE_INFORMATION
    {
        public long IdleTime;
        public long KernelTime;
        public long UserTime;
        public long DpcTime;
        public long InterruptTime;
        public uint InterruptCount;
    }
}
