using System.Diagnostics;
using System.IO;
using System.Runtime.InteropServices;
using System.Text;
using System.Text.Json;
using ChemBio.Core;
using ChemBio.Core.Contracts;
using ChemBio.Core.Placeholders;
using Drawing = System.Drawing;
using Drawing2D = System.Drawing.Drawing2D;
using WinForms = System.Windows.Forms;
using WpfThreading = System.Windows.Threading;

namespace ChemBio.Wallpaper.Host;

[TreeModule(Priority = 10)]
public sealed class WindowsWallpaperHost : IWallpaperApplicationHost
{
    private const long TelemetryIntervalMs = 800;
    private const long LabUpdateIntervalMs = 250;
    private const long AutosaveIntervalMs = 60_000;
    private const long ErrorLogThrottleMs = 5_000;

    private static readonly JsonSerializerOptions ParamsJsonOptions = new()
    {
        PropertyNameCaseInsensitive = true
    };

    private readonly bool _isSmokeMode;
    private readonly object _simLock = new();
    private readonly object _renderLock = new();

    private IWallpaperRenderer? _renderer;
    private WallpaperSurfaceWindow? _surface;

    private IWorldSimulation? _simulation;
    private ISystemTelemetryReader? _telemetryReader;
    private IEnvironmentMapper? _environmentMapper;
    private ILabWindow? _labWindow;
    private IChemistryRules? _chemistry;
    private Action? _shutdownAction;

    private volatile AppSettings _settings = new();
    private HardwareProfile _hardware = new(1, 4096, 1920, 1080, 1);
    private volatile SystemTelemetrySample? _latestTelemetry;
    private volatile EnvironmentPulse _latestPulse = CreateFallbackPulse();
    private WorldRenderSnapshot? _latestSnapshot;
    private WorldStats? _latestStats;

    private WpfThreading.DispatcherTimer? _timer;
    private CancellationTokenSource? _bgCts;
    private Thread? _bgThread;
    private int _frameReady;
    private int _forceRender;
    private WinForms.NotifyIcon? _notifyIcon;
    private WinForms.ContextMenuStrip? _trayMenu;
    private WinForms.ToolStripMenuItem? _pauseMenuItem;
    private WinForms.ToolStripMenuItem? _startupMenuItem;
    private Drawing.Icon? _trayIcon;

    private volatile bool _isPaused;
    private volatile bool _isAttached;
    private bool _isRunningApp;
    private volatile bool _simulationReady;
    private volatile bool _shutdownRequested;
    private volatile bool _disposed;

    private long _lastTelemetryTimestamp;
    private long _lastLabTimestamp;
    private long _lastAutosaveTimestamp;
    private long _lastTickErrorLogTimestamp;
    private long _lastBgErrorLogTimestamp;
    private int _screenWidth = 1920;
    private int _screenHeight = 1080;

    public bool IsAttached
    {
        get => _isAttached;
        private set => _isAttached = value;
    }

    internal WallpaperSurfaceWindow? SurfaceWindow => _surface;

    public WindowsWallpaperHost()
        : this(DetectSmokeMode())
    {
    }

    internal WindowsWallpaperHost(bool isSmokeMode)
    {
        _isSmokeMode = isSmokeMode;
    }

    public void Attach(IWallpaperRenderer renderer)
    {
        ArgumentNullException.ThrowIfNull(renderer);

        if (_disposed)
        {
            HostLogger.Warn("Attach ignored because WindowsWallpaperHost is already disposed.");
            return;
        }

        if (IsAttached)
        {
            Detach();
        }

        lock (_renderLock)
        {
            _renderer = renderer;
        }

        var virtualScreen = GetSafeVirtualScreen();
        _screenWidth = Math.Max(1, virtualScreen.Width);
        _screenHeight = Math.Max(1, virtualScreen.Height);

        if (_isSmokeMode)
        {
            IsAttached = true;
            HostLogger.Info("Attach skipped real Win32 surface window (--smoke mode).");
            return;
        }

        try
        {
            var placement = WorkerWHelper.ResolvePlacement();
            _surface = new WallpaperSurfaceWindow(placement, virtualScreen);
            IsAttached = true;
            HostLogger.Info($"Attach completed: mode={placement.Mode}, visible={_surface.IsWindowVisibleNow}, layered={_surface.HasLayeredExStyle}, zOrderVerified={_surface.ZOrderVerified}");
        }
        catch (Exception ex)
        {
            HostLogger.Error("Attach failed while creating WallpaperSurfaceWindow.", ex);
            _surface?.Dispose();
            _surface = null;
            IsAttached = false;
        }
    }

    public void Detach()
    {
        DesktopPlacement? previousPlacement = _surface?.Placement;

        try
        {
            _surface?.Dispose();
        }
        catch (Exception ex)
        {
            HostLogger.Warn($"Surface dispose during Detach threw: {ex.Message}");
        }
        finally
        {
            lock (_renderLock)
            {
                _renderer = null;
            }

            _surface = null;
            IsAttached = false;
        }

        if (previousPlacement is { } placement && !_isSmokeMode)
        {
            WorkerWHelper.RefreshDesktop(placement);
            HostLogger.Info("Detach completed and desktop refresh triggered.");
        }
    }

    public void PumpFrame(WorldRenderSnapshot snapshot, EnvironmentPulse pulse, AppSettings settings)
    {
        ArgumentNullException.ThrowIfNull(snapshot);
        ArgumentNullException.ThrowIfNull(pulse);
        ArgumentNullException.ThrowIfNull(settings);

        if (_disposed || !IsAttached)
        {
            return;
        }

        lock (_renderLock)
        {
            if (_disposed || !IsAttached || _renderer is null)
            {
                return;
            }

            if (!_isSmokeMode && _surface is not null && !_surface.IsDisposed)
            {
                var currentScreen = GetSafeVirtualScreen();
                bool displayChanged = _surface.ConsumeDisplayChangedFlag();
                if (displayChanged ||
                    currentScreen.Left != _surface.VirtualBounds.Left ||
                    currentScreen.Top != _surface.VirtualBounds.Top ||
                    currentScreen.Width != _surface.VirtualBounds.Width ||
                    currentScreen.Height != _surface.VirtualBounds.Height)
                {
                    _surface.UpdateBounds(currentScreen);
                    _screenWidth = Math.Max(1, currentScreen.Width);
                    _screenHeight = Math.Max(1, currentScreen.Height);
                    _renderer.Resize(_screenWidth, _screenHeight);
                }
            }

            _renderer.Render(snapshot, pulse, settings);

            if (!_isSmokeMode && _surface is not null && !_surface.IsDisposed)
            {
                _surface.PresentFrame(_renderer as IBgraFrameProvider, _screenWidth, _screenHeight);
            }
        }
    }

    public void RunApplication(
        IWorldSimulation simulation,
        ISystemTelemetryReader telemetryReader,
        IEnvironmentMapper environmentMapper,
        IWallpaperRenderer renderer,
        ILabWindow labWindow,
        AppSettings initialSettings,
        Action? shutdownAction = null)
    {
        ArgumentNullException.ThrowIfNull(simulation);
        ArgumentNullException.ThrowIfNull(telemetryReader);
        ArgumentNullException.ThrowIfNull(environmentMapper);
        ArgumentNullException.ThrowIfNull(renderer);
        ArgumentNullException.ThrowIfNull(labWindow);
        ArgumentNullException.ThrowIfNull(initialSettings);

        if (_disposed)
        {
            HostLogger.Warn("RunApplication ignored because WindowsWallpaperHost is already disposed.");
            return;
        }

        _simulation = simulation;
        _telemetryReader = telemetryReader;
        _environmentMapper = environmentMapper;
        _labWindow = labWindow;
        _settings = initialSettings;
        _shutdownAction = shutdownAction;
        _isRunningApp = true;

        try
        {
            HostLogger.Info($"RunApplication start: os={Environment.OSVersion.VersionString}, pid={Environment.ProcessId}, x64={Environment.Is64BitProcess}, baseDir='{AppContext.BaseDirectory}'");

            // E3.4: Initialize tray icon FIRST before any potentially slow telemetry, IO, or Win32 Attach calls.
            InitializeTrayIcon();

            // Load best_params.json if present (working directory first, then AppContext.BaseDirectory).
            _settings = LoadBestParamsIfPresent(_settings);
            _settings = ApplyDeviceSeed(_settings);

            // Resolve chemistry & initialize simulation, then try resuming autosave snapshot.
            _chemistry = ModuleResolver.Resolve<IChemistryRules, PlaceholderChemistryRules>(
                typeof(WindowsWallpaperHost).Assembly,
                typeof(IChemistryRules).Assembly);
            lock (_simLock)
            {
                simulation.Initialize(_settings.Simulation, _chemistry);
                _simulationReady = true;
                TryLoadAutosaveSnapshot(simulation, _chemistry);
                Volatile.Write(ref _latestSnapshot, simulation.GetRenderSnapshot());
                Volatile.Write(ref _latestStats, simulation.GetStats());
            }

            // Subscribe to live Lab setting changes.
            labWindow.SettingsChanged += OnLabSettingsChanged;

            // Read initial hardware profile & telemetry safely.
            SampleInitialTelemetry(telemetryReader, environmentMapper);

            // Initialize renderer and attach desktop wallpaper surface (E5.5: continue even if Attach fails).
            var virtualScreen = GetSafeVirtualScreen();
            _screenWidth = Math.Max(1, virtualScreen.Width);
            _screenHeight = Math.Max(1, virtualScreen.Height);
            try
            {
                renderer.Initialize(_screenWidth, _screenHeight);
            }
            catch (Exception ex)
            {
                HostLogger.Error("renderer.Initialize failed; continuing host loop.", ex);
            }

            if (_settings.EnableWallpaperHost)
            {
                try
                {
                    Attach(renderer);
                    if (!IsAttached)
                    {
                        HostLogger.Warn("Wallpaper Attach returned IsAttached=false; continuing simulation, tray icon, and Lab loop (E5.5).");
                    }
                    else
                    {
                        Interlocked.Exchange(ref _forceRender, 1);
                    }
                }
                catch (Exception ex)
                {
                    HostLogger.Error("Attach failed; continuing simulation, tray icon, and Lab loop (E5.5).", ex);
                }
            }
            else
            {
                HostLogger.Info("EnableWallpaperHost is false; running simulation and Lab without desktop surface.");
            }

            long now = Stopwatch.GetTimestamp();
            _lastTelemetryTimestamp = now;
            _lastLabTimestamp = 0;
            _lastAutosaveTimestamp = now;

            StartBackgroundLoop();
            StartDispatcherLoop();
            HostLogger.Info($"RunApplication initialized successfully (TargetFps={_settings.TargetFps}, Attached={IsAttached}, Screen={_screenWidth}x{_screenHeight}).");
        }
        catch (Exception ex)
        {
            HostLogger.Error("Unhandled exception during RunApplication startup.", ex);
            // E5.5: Ensure simulation/Lab heartbeat starts even if an earlier optional step failed.
            try
            {
                if (_bgThread is null && !_disposed)
                {
                    StartBackgroundLoop();
                }

                if (_timer is null && !_disposed)
                {
                    StartDispatcherLoop();
                }
            }
            catch (Exception timerEx)
            {
                HostLogger.Error("Failed to start fallback background/DispatcherTimer loop after startup error.", timerEx);
            }
        }
    }

    public void Dispose()
    {
        if (_disposed)
        {
            return;
        }

        _disposed = true;
        HostLogger.Info("WindowsWallpaperHost.Dispose called.");

        try
        {
            if (_timer is not null)
            {
                _timer.Stop();
                _timer.Tick -= OnFrameTimerTick;
                _timer = null;
            }
        }
        catch (Exception ex)
        {
            HostLogger.Warn($"Timer cleanup failed: {ex.Message}");
        }

        try
        {
            if (_labWindow is not null)
            {
                _labWindow.SettingsChanged -= OnLabSettingsChanged;
            }
        }
        catch (Exception ex)
        {
            HostLogger.Warn($"Lab event detach failed: {ex.Message}");
        }

        StopBackgroundLoop();

        if (_isRunningApp && _simulationReady && _simulation is not null && !_isSmokeMode)
        {
            SaveAutosaveSnapshot(forceLog: true);
        }

        Detach();
        DisposeTrayIcon();
    }

    private void InitializeTrayIcon()
    {
        try
        {
            var menu = new WinForms.ContextMenuStrip();

            var openLabItem = new WinForms.ToolStripMenuItem("開啟 Lab 觀察室");
            openLabItem.Click += (_, _) => OpenLabWindow();

            var pauseItem = new WinForms.ToolStripMenuItem("暫停演化")
            {
                Checked = _isPaused
            };
            pauseItem.Click += (_, _) => TogglePause();

            var resetItem = new WinForms.ToolStripMenuItem("重置宇宙");
            resetItem.Click += (_, _) => ResetUniverse();

            var startupItem = new WinForms.ToolStripMenuItem("開機自動啟動")
            {
                Checked = StartupRegistry.IsEnabled()
            };
            startupItem.Click += (_, _) => ToggleAutoStartup();

            var saveItem = new WinForms.ToolStripMenuItem("立即儲存生態快照");
            saveItem.Click += (_, _) => SaveAutosaveSnapshot(forceLog: true);

            var exitItem = new WinForms.ToolStripMenuItem("結束程式");
            exitItem.Click += (_, _) => RequestShutdown();

            menu.Items.Add(openLabItem);
            menu.Items.Add(pauseItem);
            menu.Items.Add(resetItem);
            menu.Items.Add(startupItem);
            menu.Items.Add(saveItem);
            menu.Items.Add(new WinForms.ToolStripSeparator());
            menu.Items.Add(exitItem);

            menu.Opening += (_, _) =>
            {
                try
                {
                    pauseItem.Checked = _isPaused;
                    pauseItem.Text = _isPaused ? "繼續演化" : "暫停演化";
                    startupItem.Checked = StartupRegistry.IsEnabled();
                }
                catch (Exception ex)
                {
                    HostLogger.Warn($"Tray menu opening refresh failed: {ex.Message}");
                }
            };

            _trayIcon = CreateBiochemicalHexIcon();
            var notifyIcon = new WinForms.NotifyIcon
            {
                Icon = _trayIcon,
                Text = "ChemBio Wallpaper 生化活體桌布",
                ContextMenuStrip = menu,
                Visible = true
            };
            notifyIcon.DoubleClick += (_, _) => OpenLabWindow();

            _trayMenu = menu;
            _pauseMenuItem = pauseItem;
            _startupMenuItem = startupItem;
            _notifyIcon = notifyIcon;

            HostLogger.Info("InitializeTrayIcon completed (NotifyIcon visible=true).");
        }
        catch (Exception ex)
        {
            HostLogger.Error("InitializeTrayIcon failed.", ex);
        }
    }

    private void DisposeTrayIcon()
    {
        try
        {
            if (_notifyIcon is not null)
            {
                _notifyIcon.Visible = false;
                _notifyIcon.Dispose();
                _notifyIcon = null;
            }
        }
        catch (Exception ex)
        {
            HostLogger.Warn($"NotifyIcon dispose failed: {ex.Message}");
        }

        try
        {
            _trayMenu?.Dispose();
            _trayMenu = null;
            _pauseMenuItem = null;
            _startupMenuItem = null;
        }
        catch (Exception ex)
        {
            HostLogger.Warn($"ContextMenuStrip dispose failed: {ex.Message}");
        }

        try
        {
            _trayIcon?.Dispose();
            _trayIcon = null;
        }
        catch (Exception ex)
        {
            HostLogger.Warn($"Tray icon dispose failed: {ex.Message}");
        }
    }

    private void StartBackgroundLoop()
    {
        if (_bgThread is not null || _disposed)
        {
            return;
        }

        var cts = new CancellationTokenSource();
        _bgCts = cts;
        var thread = new Thread(() => RunBackgroundLoop(cts.Token))
        {
            IsBackground = true,
            Name = "ChemBio.SimRenderLoop"
        };
        _bgThread = thread;
        thread.Start();
        HostLogger.Info("Background simulation/render loop started.");
    }

    private void StopBackgroundLoop()
    {
        CancellationTokenSource? cts = _bgCts;
        Thread? thread = _bgThread;
        _bgCts = null;
        _bgThread = null;

        if (cts is not null)
        {
            try
            {
                cts.Cancel();
            }
            catch (Exception ex)
            {
                HostLogger.Warn($"Background loop cancellation threw: {ex.Message}");
            }
        }

        if (thread is not null && thread.IsAlive)
        {
            try
            {
                if (!thread.Join(1500))
                {
                    HostLogger.Warn("Background simulation/render loop did not exit within 1500 ms.");
                }
            }
            catch (Exception ex)
            {
                HostLogger.Warn($"Background loop join threw: {ex.Message}");
            }
        }

        try
        {
            cts?.Dispose();
        }
        catch (Exception ex)
        {
            HostLogger.Warn($"Background CancellationTokenSource dispose threw: {ex.Message}");
        }
    }

    private void RunBackgroundLoop(CancellationToken token)
    {
        long lastHeartbeatTick = -1;

        while (!token.IsCancellationRequested && !_disposed && !_shutdownRequested)
        {
            long loopStart = Stopwatch.GetTimestamp();
            AppSettings settings = _settings;
            EnvironmentPulse pulse = _latestPulse;
            SystemTelemetrySample? telemetry = _latestTelemetry;

            try
            {
                bool pausedByBattery =
                    settings.PauseOnBatteryLow &&
                    telemetry is not null &&
                    telemetry.PowerSource == PowerSourceKind.Battery &&
                    telemetry.BatteryLevel >= 0.0 &&
                    telemetry.BatteryLevel <= settings.BatteryThreshold;

                bool shouldStep = !_isPaused && !pausedByBattery;
                bool forceRender = Interlocked.Exchange(ref _forceRender, 0) == 1;

                WorldRenderSnapshot? snapshot = null;
                WorldStats? stats = null;
                double simMs = 0.0;

                if (_simulationReady && _simulation is { } sim)
                {
                    long simStart = Stopwatch.GetTimestamp();
                    lock (_simLock)
                    {
                        if (token.IsCancellationRequested || _disposed || _shutdownRequested)
                        {
                            break;
                        }

                        if (shouldStep)
                        {
                            sim.Step(pulse);
                        }

                        if (shouldStep || forceRender || Volatile.Read(ref _latestSnapshot) is null)
                        {
                            snapshot = sim.GetRenderSnapshot();
                            Volatile.Write(ref _latestSnapshot, snapshot);
                        }
                        else
                        {
                            snapshot = Volatile.Read(ref _latestSnapshot);
                        }

                        stats = sim.GetStats();
                        Volatile.Write(ref _latestStats, stats);
                    }

                    simMs = ElapsedMilliseconds(simStart, Stopwatch.GetTimestamp());
                }

                if (!token.IsCancellationRequested && !_disposed && !_shutdownRequested &&
                    (shouldStep || forceRender) && IsAttached && snapshot is not null)
                {
                    lock (_renderLock)
                    {
                        if (IsAttached && _renderer is { } renderer && !token.IsCancellationRequested && !_disposed)
                        {
                            renderer.Render(snapshot, pulse, settings);
                            Interlocked.Exchange(ref _frameReady, 1);
                        }
                    }
                }

                double frameMs = ElapsedMilliseconds(loopStart, Stopwatch.GetTimestamp());
                if (stats is not null &&
                    stats.Tick != lastHeartbeatTick &&
                    (stats.Tick == 1 || stats.Tick == 10 || stats.Tick == 30 || (stats.Tick > 30 && stats.Tick % 300 == 0)))
                {
                    lastHeartbeatTick = stats.Tick;
                    HostLogger.Info($"Heartbeat: tick={stats.Tick}, orgs={stats.ActiveOrganismCount}, frameMs={frameMs:F1}, simMs={simMs:F1}");
                }
            }
            catch (Exception ex)
            {
                long now = Stopwatch.GetTimestamp();
                if (ElapsedMilliseconds(_lastBgErrorLogTimestamp, now) >= ErrorLogThrottleMs)
                {
                    _lastBgErrorLogTimestamp = now;
                    HostLogger.Error("Background simulation/render loop caught exception (loop continues).", ex);
                }
            }

            double frameIntervalMs = 1000.0 / Math.Clamp(settings.TargetFps, 1, 60);
            double elapsedMs = ElapsedMilliseconds(loopStart, Stopwatch.GetTimestamp());
            int sleepMs = elapsedMs < frameIntervalMs
                ? Math.Max(1, (int)(frameIntervalMs - elapsedMs))
                : 1;

            if (token.WaitHandle.WaitOne(sleepMs))
            {
                break;
            }
        }

        HostLogger.Info("Background simulation/render loop exited.");
    }

    private void StartDispatcherLoop()
    {
        var timer = new WpfThreading.DispatcherTimer(WpfThreading.DispatcherPriority.Background)
        {
            Interval = ComputeTimerInterval(_settings.TargetFps)
        };
        timer.Tick += OnFrameTimerTick;
        timer.Start();
        _timer = timer;
    }

    private void OnFrameTimerTick(object? sender, EventArgs e)
    {
        if (_disposed || _shutdownRequested)
        {
            return;
        }

        try
        {
            long now = Stopwatch.GetTimestamp();

            // 1. Telemetry refresh (~800ms), decoupled from render cadence.
            if (ElapsedMilliseconds(_lastTelemetryTimestamp, now) >= TelemetryIntervalMs)
            {
                _lastTelemetryTimestamp = now;
                RefreshTelemetry();
            }

            // 2. Non-blocking frame presentation of the latest background-rendered frame.
            if (Interlocked.Exchange(ref _frameReady, 0) == 1 && IsAttached && !_isSmokeMode && _surface is not null && !_surface.IsDisposed)
            {
                if (Monitor.TryEnter(_renderLock))
                {
                    try
                    {
                        if (IsAttached && _renderer is not null && _surface is not null && !_surface.IsDisposed)
                        {
                            var currentScreen = GetSafeVirtualScreen();
                            bool displayChanged = _surface.ConsumeDisplayChangedFlag();
                            if (displayChanged ||
                                currentScreen.Left != _surface.VirtualBounds.Left ||
                                currentScreen.Top != _surface.VirtualBounds.Top ||
                                currentScreen.Width != _surface.VirtualBounds.Width ||
                                currentScreen.Height != _surface.VirtualBounds.Height)
                            {
                                _surface.UpdateBounds(currentScreen);
                                _screenWidth = Math.Max(1, currentScreen.Width);
                                _screenHeight = Math.Max(1, currentScreen.Height);
                                _renderer.Resize(_screenWidth, _screenHeight);
                                Interlocked.Exchange(ref _forceRender, 1);
                            }

                            _surface.PresentFrame(_renderer as IBgraFrameProvider, _screenWidth, _screenHeight);
                        }
                    }
                    finally
                    {
                        Monitor.Exit(_renderLock);
                    }
                }
                else
                {
                    // Background thread is currently rendering; pick up the frame next tick without stalling UI.
                    Interlocked.Exchange(ref _frameReady, 1);
                }
            }

            // 3. Lab stats update (~250ms) from cached snapshot (never blocks UI on simulation lock).
            if (_simulationReady && _labWindow is not null &&
                ElapsedMilliseconds(_lastLabTimestamp, now) >= LabUpdateIntervalMs)
            {
                var stats = Volatile.Read(ref _latestStats);
                if (stats is not null)
                {
                    _lastLabTimestamp = now;
                    _labWindow.UpdateStats(stats, _latestPulse);
                }
            }

            // 4. Autosave snapshot (~60s).
            if (_simulationReady && _simulation is not null &&
                ElapsedMilliseconds(_lastAutosaveTimestamp, now) >= AutosaveIntervalMs)
            {
                if (SaveAutosaveSnapshot(forceLog: false))
                {
                    _lastAutosaveTimestamp = now;
                }
            }
        }
        catch (Exception ex)
        {
            long now = Stopwatch.GetTimestamp();
            if (ElapsedMilliseconds(_lastTickErrorLogTimestamp, now) >= ErrorLogThrottleMs)
            {
                _lastTickErrorLogTimestamp = now;
                HostLogger.Error("OnFrameTimerTick caught exception (host continues running).", ex);
            }
        }
    }

    private void SampleInitialTelemetry(ISystemTelemetryReader telemetryReader, IEnvironmentMapper environmentMapper)
    {
        try
        {
            _hardware = telemetryReader.ReadHardwareProfile();
            _latestTelemetry = telemetryReader.ReadTelemetry();
            _latestPulse = environmentMapper.MapToEnvironmentPulse(_hardware, _latestTelemetry);
            HostLogger.Info($"Initial telemetry read: cores={_hardware.LogicalCoreCount}, memMb={_hardware.TotalMemoryMb}, monitors={_hardware.MonitorCount}, virtual={_hardware.VirtualScreenWidth}x{_hardware.VirtualScreenHeight}, pattern={_latestPulse.Pattern}");
        }
        catch (Exception ex)
        {
            HostLogger.Error("Initial telemetry sampling failed; using safe fallback pulse.", ex);
            _latestPulse = CreateFallbackPulse();
        }
    }

    private void RefreshTelemetry()
    {
        if (_telemetryReader is null || _environmentMapper is null)
        {
            return;
        }

        try
        {
            var sample = _telemetryReader.ReadTelemetry();
            _latestTelemetry = sample;
            _latestPulse = _environmentMapper.MapToEnvironmentPulse(_hardware, sample);
        }
        catch (Exception ex)
        {
            HostLogger.Warn($"Telemetry refresh failed: {ex.Message}");
        }
    }

    private void OpenLabWindow()
    {
        try
        {
            if (_labWindow is null || _simulation is null)
            {
                HostLogger.Warn("OpenLabWindow ignored because Lab or simulation is unavailable.");
                return;
            }

            _labWindow.ShowLab(_simulation, _settings);
        }
        catch (Exception ex)
        {
            HostLogger.Error("OpenLabWindow failed.", ex);
        }
    }

    private void TogglePause()
    {
        _isPaused = !_isPaused;
        if (_pauseMenuItem is not null)
        {
            _pauseMenuItem.Checked = _isPaused;
            _pauseMenuItem.Text = _isPaused ? "繼續演化" : "暫停演化";
        }

        HostLogger.Info($"Simulation pause toggled: isPaused={_isPaused}");
    }

    private void ResetUniverse()
    {
        try
        {
            if (_simulation is null)
            {
                return;
            }

            WorldStats stats;
            lock (_simLock)
            {
                _simulation.Reset(_settings.Simulation);
                Volatile.Write(ref _latestSnapshot, _simulation.GetRenderSnapshot());
                stats = _simulation.GetStats();
                Volatile.Write(ref _latestStats, stats);
            }

            Interlocked.Exchange(ref _forceRender, 1);
            _labWindow?.UpdateStats(stats, _latestPulse);
            HostLogger.Info("Universe reset via tray menu.");
        }
        catch (Exception ex)
        {
            HostLogger.Error("ResetUniverse failed.", ex);
        }
    }

    private void ToggleAutoStartup()
    {
        try
        {
            bool target = !StartupRegistry.IsEnabled();
            bool ok = StartupRegistry.SetEnabled(target);
            if (_startupMenuItem is not null)
            {
                _startupMenuItem.Checked = StartupRegistry.IsEnabled();
            }

            if (!ok)
            {
                HostLogger.Warn($"ToggleAutoStartup({target}) did not complete cleanly.");
            }
        }
        catch (Exception ex)
        {
            HostLogger.Error("ToggleAutoStartup failed.", ex);
        }
    }

    private void RequestShutdown()
    {
        if (_shutdownRequested)
        {
            return;
        }

        _shutdownRequested = true;
        HostLogger.Info("Shutdown requested via tray menu.");
        Dispose();

        try
        {
            _shutdownAction?.Invoke();
        }
        catch (Exception ex)
        {
            HostLogger.Error("Shutdown action threw exception.", ex);
        }
    }

    private void OnLabSettingsChanged(object? sender, AppSettings updatedSettings)
    {
        try
        {
            if (updatedSettings is null)
            {
                return;
            }

            int oldFps = _settings.TargetFps;
            _settings = updatedSettings;

            if (_timer is not null && oldFps != updatedSettings.TargetFps)
            {
                _timer.Interval = ComputeTimerInterval(updatedSettings.TargetFps);
            }

            HostLogger.Info($"Settings updated from Lab: TargetFps={updatedSettings.TargetFps}, VisualIntensity={updatedSettings.VisualIntensity:F2}, PauseOnBatteryLow={updatedSettings.PauseOnBatteryLow}");
        }
        catch (Exception ex)
        {
            HostLogger.Error("OnLabSettingsChanged failed.", ex);
        }
    }

    private string ResolveAutosavePath() =>
        string.IsNullOrWhiteSpace(_settings.SnapshotSavePath)
            ? HostLogger.AutosavePath
            : _settings.SnapshotSavePath;

    private bool SaveAutosaveSnapshot(bool forceLog)
    {
        if (_simulation is null)
        {
            return false;
        }

        try
        {
            string? json;
            WorldStats? stats = null;
            if (forceLog)
            {
                lock (_simLock)
                {
                    json = _simulation.ExportSnapshotJson();
                    stats = _simulation.GetStats();
                }
            }
            else
            {
                if (!Monitor.TryEnter(_simLock))
                {
                    return false;
                }

                try
                {
                    json = _simulation.ExportSnapshotJson();
                }
                finally
                {
                    Monitor.Exit(_simLock);
                }
            }

            if (string.IsNullOrWhiteSpace(json))
            {
                HostLogger.Warn("ExportSnapshotJson returned empty content; skipping autosave.");
                return true;
            }

            string path = ResolveAutosavePath();
            string? dir = Path.GetDirectoryName(path);
            if (!string.IsNullOrWhiteSpace(dir))
            {
                Directory.CreateDirectory(dir);
            }

            string tempPath = path + ".tmp";
            File.WriteAllText(tempPath, json, Encoding.UTF8);
            File.Move(tempPath, path, overwrite: true);

            if (forceLog && stats is not null)
            {
                HostLogger.Info($"Saved autosave snapshot to '{path}' (Tick={stats.Tick}, Molecules={stats.TotalMolecules}, Bytes={json.Length}).");
            }

            return true;
        }
        catch (Exception ex)
        {
            HostLogger.Error("SaveAutosaveSnapshot failed.", ex);
            return true;
        }
    }

    private void TryLoadAutosaveSnapshot(IWorldSimulation simulation, IChemistryRules chemistry)
    {
        string path = ResolveAutosavePath();
        if (!File.Exists(path))
        {
            HostLogger.Info($"No autosave snapshot found at '{path}'; starting fresh universe.");
            return;
        }

        try
        {
            string json = File.ReadAllText(path, Encoding.UTF8);
            if (string.IsNullOrWhiteSpace(json))
            {
                HostLogger.Warn($"Autosave file '{path}' is empty; starting fresh universe.");
                return;
            }

            simulation.ImportSnapshotJson(json);
            var stats = simulation.GetStats();
            HostLogger.Info($"Resumed universe from autosave '{path}' (Tick={stats.Tick}, Molecules={stats.TotalMolecules}, Organisms={stats.ActiveOrganismCount}).");
        }
        catch (Exception ex)
        {
            HostLogger.Warn($"Failed to import autosave '{path}'; falling back to fresh universe. Error: {ex.Message}");
            try
            {
                simulation.Initialize(_settings.Simulation, chemistry);
            }
            catch (Exception reinitEx)
            {
                HostLogger.Error("Re-initialization after autosave failure also failed.", reinitEx);
            }
        }
    }

    private static AppSettings LoadBestParamsIfPresent(AppSettings settings)
    {
        string[] candidates =
        [
            Path.Combine(Directory.GetCurrentDirectory(), "best_params.json"),
            Path.Combine(AppContext.BaseDirectory, "best_params.json")
        ];

        foreach (string candidate in candidates.Distinct(StringComparer.OrdinalIgnoreCase))
        {
            if (!File.Exists(candidate))
            {
                continue;
            }

            try
            {
                string json = File.ReadAllText(candidate, Encoding.UTF8);
                var loaded = JsonSerializer.Deserialize<SimulationParameters>(json, ParamsJsonOptions);
                if (loaded is not null && loaded.GridWidth > 0 && loaded.GridHeight > 0 && loaded.CarryingCapacity > 0)
                {
                    HostLogger.Info($"Loaded best_params.json from '{candidate}' (Grid={loaded.GridWidth}x{loaded.GridHeight}, Cap={loaded.CarryingCapacity}, Seed={loaded.RandomSeed}).");
                    return settings with { Simulation = loaded };
                }

                HostLogger.Warn($"best_params.json at '{candidate}' had invalid dimensions; ignoring.");
            }
            catch (Exception ex)
            {
                HostLogger.Warn($"Failed to load best_params.json from '{candidate}': {ex.Message}");
            }
        }

        HostLogger.Info("No valid best_params.json found; using default SimulationParameters.");
        return settings;
    }

    // Each computer starts its own universe; a resumed autosave keeps the seed stored in it.
    private static AppSettings ApplyDeviceSeed(AppSettings settings)
    {
        try
        {
            if (DeviceSeed.TryCompute() is int seed)
            {
                HostLogger.Info($"World seed from device id: {seed}.");
                return settings with { Simulation = settings.Simulation with { RandomSeed = seed } };
            }

            HostLogger.Warn("No device id found; keeping the seed from the parameters.");
        }
        catch (Exception ex)
        {
            HostLogger.Warn($"Could not read the device id; keeping the seed from the parameters: {ex.Message}");
        }

        return settings;
    }

    private static TimeSpan ComputeTimerInterval(int targetFps)
    {
        int clamped = Math.Clamp(targetFps, 1, 60);
        // Slightly finer timer interval so Stopwatch gating stays smooth without busy-spinning.
        double ms = Math.Clamp(1000.0 / clamped * 0.5, 8.0, 250.0);
        return TimeSpan.FromMilliseconds(ms);
    }

    private static double ElapsedMilliseconds(long startTimestamp, long endTimestamp)
    {
        if (startTimestamp <= 0 || endTimestamp <= startTimestamp)
        {
            return double.MaxValue;
        }

        return (endTimestamp - startTimestamp) * 1000.0 / Stopwatch.Frequency;
    }

    private static Drawing.Rectangle GetSafeVirtualScreen()
    {
        try
        {
            var rect = WinForms.SystemInformation.VirtualScreen;
            if (rect.Width > 0 && rect.Height > 0)
            {
                return rect;
            }
        }
        catch (Exception ex)
        {
            HostLogger.Warn($"SystemInformation.VirtualScreen lookup failed: {ex.Message}");
        }

        return new Drawing.Rectangle(0, 0, 1920, 1080);
    }

    private static EnvironmentPulse CreateFallbackPulse() => new(
        MoleculeInflow: MoleculePool.Empty,
        Pattern: InflowPattern.Uniform,
        DisturbanceIntensity: 0.1,
        ReactionEase: 0.5,
        DiffusionRate: 0.2,
        DominantHueShift: 0.0,
        ActiveHotspotCount: 1);

    private static bool DetectSmokeMode()
    {
        try
        {
            return Environment.GetCommandLineArgs()
                .Any(arg => string.Equals(arg, "--smoke", StringComparison.OrdinalIgnoreCase));
        }
        catch
        {
            return false;
        }
    }

    private static Drawing.Icon CreateBiochemicalHexIcon()
    {
        const int size = 32;
        using var bmp = new Drawing.Bitmap(size, size, Drawing.Imaging.PixelFormat.Format32bppArgb);
        using (var g = Drawing.Graphics.FromImage(bmp))
        {
            g.SmoothingMode = Drawing2D.SmoothingMode.AntiAlias;
            g.Clear(Drawing.Color.Transparent);

            // Deep midnight circular membrane badge for contrast on both light and dark taskbars.
            using (var bgBrush = new Drawing.SolidBrush(Drawing.Color.FromArgb(245, 11, 20, 32)))
            {
                g.FillEllipse(bgBrush, 1.5f, 1.5f, size - 3f, size - 3f);
            }

            // Dual-tone hexagon ring (cyan outer chemical lattice).
            var hexPoints = new Drawing.PointF[6];
            const float cx = 16f;
            const float cy = 16f;
            const float radius = 10.5f;
            for (int i = 0; i < 6; i++)
            {
                double angle = (Math.PI / 3.0 * i) - (Math.PI / 2.0);
                hexPoints[i] = new Drawing.PointF(
                    cx + (float)(Math.Cos(angle) * radius),
                    cy + (float)(Math.Sin(angle) * radius));
            }

            using (var hexPen = new Drawing.Pen(Drawing.Color.FromArgb(255, 56, 189, 248), 2.3f))
            {
                hexPen.LineJoin = Drawing2D.LineJoin.Round;
                g.DrawPolygon(hexPen, hexPoints);
            }

            // Inner bond spokes + emerald cellular nucleus.
            using (var bondPen = new Drawing.Pen(Drawing.Color.FromArgb(215, 52, 211, 153), 1.4f))
            {
                for (int i = 0; i < 6; i += 2)
                {
                    g.DrawLine(bondPen, cx, cy, hexPoints[i].X, hexPoints[i].Y);
                }
            }

            using (var coreBrush = new Drawing.SolidBrush(Drawing.Color.FromArgb(255, 52, 211, 153)))
            {
                g.FillEllipse(coreBrush, cx - 4.0f, cy - 4.0f, 8.0f, 8.0f);
            }

            using (var highlightBrush = new Drawing.SolidBrush(Drawing.Color.FromArgb(235, 224, 242, 254)))
            {
                g.FillEllipse(highlightBrush, cx - 1.8f, cy - 2.0f, 2.8f, 2.8f);
            }
        }

        IntPtr hIcon = bmp.GetHicon();
        try
        {
            using var tempIcon = Drawing.Icon.FromHandle(hIcon);
            return (Drawing.Icon)tempIcon.Clone();
        }
        finally
        {
            _ = DestroyIcon(hIcon);
        }
    }

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool DestroyIcon(IntPtr hIcon);
}
