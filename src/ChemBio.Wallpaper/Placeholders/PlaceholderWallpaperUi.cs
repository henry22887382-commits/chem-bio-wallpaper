using ChemBio.Core;
using ChemBio.Core.Contracts;

namespace ChemBio.Wallpaper.Placeholders;

[TreeModule(Priority = 1)]
public sealed class PlaceholderWallpaperRenderer : IWallpaperRenderer
{
    public int Width { get; private set; }
    public int Height { get; private set; }
    public long LastRenderedTick { get; private set; } = -1;

    public void Initialize(int width, int height)
    {
        Width = Math.Max(1, width);
        Height = Math.Max(1, height);
    }

    public void Render(WorldRenderSnapshot snapshot, EnvironmentPulse pulse, AppSettings settings)
    {
        ArgumentNullException.ThrowIfNull(snapshot);
        LastRenderedTick = snapshot.Tick;
    }

    public void Resize(int width, int height)
    {
        Width = Math.Max(1, width);
        Height = Math.Max(1, height);
    }

    public void Dispose()
    {
    }
}

[TreeModule(Priority = 1)]
public sealed class PlaceholderWallpaperHost : IWallpaperHost
{
    private IWallpaperRenderer? _renderer;

    public bool IsAttached { get; private set; }

    public void Attach(IWallpaperRenderer renderer)
    {
        _renderer = renderer;
        IsAttached = true;
    }

    public void Detach()
    {
        IsAttached = false;
        _renderer = null;
    }

    public void PumpFrame(WorldRenderSnapshot snapshot, EnvironmentPulse pulse, AppSettings settings)
    {
        if (!IsAttached || _renderer is null) return;
        _renderer.Render(snapshot, pulse, settings);
    }

    public void Dispose()
    {
        Detach();
    }
}

[TreeModule(Priority = 1)]
public sealed class PlaceholderLabWindow : ILabWindow
{
    public event EventHandler<AppSettings>? SettingsChanged;

    public void ShowLab(IWorldSimulation simulation, AppSettings settings)
    {
        SettingsChanged?.Invoke(this, settings);
    }

    public void UpdateStats(WorldStats stats, EnvironmentPulse pulse)
    {
    }
}
