using System.Runtime.InteropServices;
using System.Windows;
using ChemBio.Core;
using ChemBio.Core.Contracts;
using ChemBio.Core.Placeholders;
using ChemBio.Wallpaper.Placeholders;

namespace ChemBio.Wallpaper;

public partial class App : System.Windows.Application
{
    private IWallpaperHost? _host;
    private IWallpaperRenderer? _renderer;

    protected override void OnStartup(StartupEventArgs e)
    {
        base.OnStartup(e);

        var chemistry = ModuleResolver.Resolve<IChemistryRules, PlaceholderChemistryRules>(typeof(App).Assembly);
        var telemetryReader = ModuleResolver.Resolve<ISystemTelemetryReader, PlaceholderTelemetryReader>(typeof(App).Assembly);
        var environmentMapper = ModuleResolver.Resolve<IEnvironmentMapper, PlaceholderEnvironmentMapper>(typeof(App).Assembly);
        var simulation = ModuleResolver.Resolve<IWorldSimulation, PlaceholderWorldSimulation>(typeof(App).Assembly);
        _renderer = ModuleResolver.Resolve<IWallpaperRenderer, PlaceholderWallpaperRenderer>(typeof(App).Assembly);
        _host = ModuleResolver.Resolve<IWallpaperHost, PlaceholderWallpaperHost>(typeof(App).Assembly);
        var labWindow = ModuleResolver.Resolve<ILabWindow, PlaceholderLabWindow>(typeof(App).Assembly);

        var settings = new AppSettings();

        if (e.Args.Any(arg => string.Equals(arg, "--smoke", StringComparison.OrdinalIgnoreCase)))
        {
            int exitCode = RunSmokeCheck(chemistry, telemetryReader, environmentMapper, simulation, _renderer, _host, settings);
            Shutdown(exitCode);
            return;
        }

        if (_host is IWallpaperApplicationHost appHost)
        {
            ShutdownMode = ShutdownMode.OnExplicitShutdown;
            appHost.RunApplication(
                simulation,
                telemetryReader,
                environmentMapper,
                _renderer,
                labWindow,
                settings,
                () => Dispatcher.BeginInvoke(() => Shutdown(0)));
            return;
        }

        var hardware = telemetryReader.ReadHardwareProfile();
        var telemetry = telemetryReader.ReadTelemetry();
        var pulse = environmentMapper.MapToEnvironmentPulse(hardware, telemetry);

        simulation.Initialize(settings.Simulation, chemistry);
        _renderer.Initialize(hardware.VirtualScreenWidth, hardware.VirtualScreenHeight);
        if (settings.EnableWallpaperHost)
        {
            _host.Attach(_renderer);
            _host.PumpFrame(simulation.GetRenderSnapshot(), pulse, settings);
        }

        labWindow.ShowLab(simulation, settings);

        var shellWindow = new Window
        {
            Title = "ChemBioWallpaper (Skeleton)",
            Width = 420,
            Height = 200,
            WindowStartupLocation = WindowStartupLocation.CenterScreen,
            Content = new System.Windows.Controls.TextBlock
            {
                Text = "ChemBioWallpaper skeleton host is ready.",
                HorizontalAlignment = System.Windows.HorizontalAlignment.Center,
                VerticalAlignment = VerticalAlignment.Center
            }
        };

        MainWindow = shellWindow;
        shellWindow.Show();
    }

    protected override void OnExit(ExitEventArgs e)
    {
        _host?.Dispose();
        _renderer?.Dispose();
        base.OnExit(e);
    }

    private static int RunSmokeCheck(
        IChemistryRules chemistry,
        ISystemTelemetryReader telemetryReader,
        IEnvironmentMapper environmentMapper,
        IWorldSimulation simulation,
        IWallpaperRenderer renderer,
        IWallpaperHost host,
        AppSettings settings)
    {
        EnsureConsoleAttached();

        var hardware = telemetryReader.ReadHardwareProfile();
        var telemetry = telemetryReader.ReadTelemetry();
        var pulse = environmentMapper.MapToEnvironmentPulse(hardware, telemetry);

        simulation.Initialize(settings.Simulation, chemistry);
        renderer.Initialize(hardware.VirtualScreenWidth, hardware.VirtualScreenHeight);
        host.Attach(renderer);

        for (int i = 0; i < 15; i++)
        {
            simulation.Step(pulse);
            host.PumpFrame(simulation.GetRenderSnapshot(), pulse, settings);
        }

        var snapshot = simulation.GetRenderSnapshot();
        var stats = snapshot.Stats;
        bool conserved = stats.TotalMolecules == stats.ExpectedConservedMolecules;

        string json = simulation.ExportSnapshotJson();
        var verifier = ModuleResolver.Resolve<IWorldSimulation, PlaceholderWorldSimulation>(typeof(App).Assembly);
        verifier.ImportSnapshotJson(json);
        var reloadedStats = verifier.GetStats();

        bool snapshotVerified =
            !string.IsNullOrWhiteSpace(json) &&
            reloadedStats.Tick == stats.Tick &&
            reloadedStats.TotalMolecules == stats.TotalMolecules &&
            reloadedStats.TotalMacromolecules == stats.TotalMacromolecules &&
            reloadedStats.TotalOrgans == stats.TotalOrgans &&
            reloadedStats.ActiveOrganismCount == stats.ActiveOrganismCount;

        Console.WriteLine(
            $"[Wallpaper --smoke] Tick={stats.Tick}, Molecules={stats.TotalMolecules} (Expected={stats.ExpectedConservedMolecules}, Conserved={conserved}), " +
            $"Macromolecules={stats.TotalMacromolecules}, Organs={stats.TotalOrgans}, Organisms={stats.ActiveOrganismCount}, " +
            $"Species={stats.DistinctSpeciesCount}, SnapshotVerified={snapshotVerified}");

        host.Detach();
        return conserved && snapshotVerified ? 0 : 1;
    }

    private static void EnsureConsoleAttached()
    {
        if (!Console.IsOutputRedirected)
        {
            _ = AttachConsole(AttachParentProcess);
        }
    }

    private const int AttachParentProcess = -1;

    [DllImport("kernel32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool AttachConsole(int dwProcessId);
}
