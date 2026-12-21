using System.Windows;
using ChemBio.Core;
using ChemBio.Core.Contracts;
using WpfThreading = System.Windows.Threading;

namespace ChemBio.Wallpaper.Lab;

[TreeModule(Priority = 10)]
public sealed class LabWindowService : ILabWindow
{
    private LabInspectorWindow? _window;
    private IWorldSimulation? _simulation;
    private AppSettings _settings = new();
    private WorldStats? _latestStats;
    private EnvironmentPulse? _latestPulse;

    public event EventHandler<AppSettings>? SettingsChanged;

    public bool IsOpen => _window is not null && _window.IsLoaded;

    public void ShowLab(IWorldSimulation simulation, AppSettings settings)
    {
        ArgumentNullException.ThrowIfNull(simulation);
        ArgumentNullException.ThrowIfNull(settings);

        _simulation = simulation;
        _settings = settings;

        RunOnUiThread(() =>
        {
            if (_window is null)
            {
                var window = new LabInspectorWindow();
                window.SettingsChanged += OnWindowSettingsChanged;
                window.Closed += OnWindowClosed;
                window.BindSession(_simulation, _settings, _latestStats, _latestPulse);
                _window = window;
                window.Show();
                return;
            }

            _window.BindSession(_simulation, _settings, _latestStats, _latestPulse);
            if (_window.WindowState == WindowState.Minimized)
            {
                _window.WindowState = WindowState.Normal;
            }

            if (!_window.IsVisible)
            {
                _window.Show();
            }

            _window.Activate();
        });
    }

    public void UpdateStats(WorldStats stats, EnvironmentPulse pulse)
    {
        ArgumentNullException.ThrowIfNull(stats);
        ArgumentNullException.ThrowIfNull(pulse);

        _latestStats = stats;
        _latestPulse = pulse;

        var window = _window;
        if (window is null)
        {
            return;
        }

        if (window.Dispatcher.CheckAccess())
        {
            window.PushStats(stats, pulse);
        }
        else
        {
            _ = window.Dispatcher.BeginInvoke(() =>
            {
                if (ReferenceEquals(_window, window))
                {
                    window.PushStats(stats, pulse);
                }
            }, WpfThreading.DispatcherPriority.Background);
        }
    }

    internal void CloseLab()
    {
        var window = _window;
        if (window is null)
        {
            return;
        }

        if (window.Dispatcher.CheckAccess())
        {
            window.Close();
        }
        else
        {
            window.Dispatcher.Invoke(window.Close);
        }
    }

    private void OnWindowSettingsChanged(object? sender, AppSettings updatedSettings)
    {
        _settings = updatedSettings;
        SettingsChanged?.Invoke(this, updatedSettings);
    }

    private void OnWindowClosed(object? sender, EventArgs e)
    {
        if (sender is LabInspectorWindow window)
        {
            window.SettingsChanged -= OnWindowSettingsChanged;
            window.Closed -= OnWindowClosed;
            window.CleanupResources();
            if (ReferenceEquals(_window, window))
            {
                _window = null;
            }
        }
    }

    private static void RunOnUiThread(Action action)
    {
        var appDispatcher = System.Windows.Application.Current?.Dispatcher;
        if (appDispatcher is not null && !appDispatcher.CheckAccess())
        {
            _ = appDispatcher.BeginInvoke(action);
            return;
        }

        action();
    }
}
