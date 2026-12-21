using System.IO;
using System.Text;
using System.Windows;
using System.Windows.Threading;
using ChemBio.Core;
using ChemBio.Core.Contracts;
using ChemBio.Core.Placeholders;
using Microsoft.Win32;
using WpfControls = System.Windows.Controls;
using WpfInput = System.Windows.Input;
using WpfMedia = System.Windows.Media;
using WpfMediaImaging = System.Windows.Media.Imaging;
using WpfShapes = System.Windows.Shapes;

namespace ChemBio.Wallpaper.Lab;

public partial class LabInspectorWindow : Window
{
    private const double EnergyReserveDisplayMax = 45.0;
    private const int CellPixelSize = 16;
    private static readonly TimeSpan RefreshInterval = TimeSpan.FromMilliseconds(1500);

    private IWorldSimulation? _simulation;
    private IChemistryRules? _chemistry;
    private AppSettings _settings = new();
    private WorldStats? _lastStats;
    private EnvironmentPulse? _lastPulse;
    private WorldRenderSnapshot? _lastSnapshot;

    private bool _suppressSettingsEvents;
    private bool _suppressSelectionEvents;
    private bool _autoTrackDominant = true;
    private bool _isDisplayPaused;
    private DateTime _lastRefreshUtc = DateTime.MinValue;
    private string? _selectedOrganismId;
    private string? _autoTrackedOrganismId;
    private string? _lastInspectedOrganismId;
    private string? _renderedOrganismStructureKey;
    private string? _lastExpandedSeedOrganismId;
    private long _lastEventSignatureTick = -1;
    private int _lastEventSignatureCount = -1;
    private string? _lastEventSignatureLastSummary;
    private string? _lastSpeciesSignature;
    private string? _lastOrganismListSignature;
    private bool _isCleanedUp;

    private WpfMediaImaging.WriteableBitmap? _mapBitmap;
    private byte[] _mapPixels = [];
    private int _mapBitmapGridW;
    private int _mapBitmapGridH;

    private readonly List<InflowBarRow> _inflowRows = new(10);
    private readonly List<WorldBreakdownRow> _worldBreakdownRows = new(10);
    private readonly List<PoolChipRefs> _selectedPoolChips = new(10);
    private readonly HashSet<string> _expandedMacromoleculeKeys = new(StringComparer.Ordinal);
    private readonly List<(string OrganismId, double CenterX, double CenterY, double HitRadius)> _mapHitTargets = [];

    private readonly WpfMedia.SolidColorBrush _hotspotStrokeBrush =
        LabPalette.CreateFrozenBrush(WpfMedia.Color.FromArgb(205, 232, 198, 76));
    private readonly WpfMedia.SolidColorBrush _selectedRingBrush =
        LabPalette.CreateFrozenBrush(WpfMedia.Color.FromArgb(245, 220, 228, 238));
    private readonly WpfMedia.SolidColorBrush _cellGridBrush =
        LabPalette.CreateFrozenBrush(WpfMedia.Color.FromArgb(30, 154, 167, 184));

    public event EventHandler<AppSettings>? SettingsChanged;

    public LabInspectorWindow()
    {
        InitializeComponent();
        BuildStaticUiElements();
        WireEvents();
    }

    internal void BindSession(
        IWorldSimulation simulation,
        AppSettings settings,
        WorldStats? cachedStats,
        EnvironmentPulse? cachedPulse)
    {
        ArgumentNullException.ThrowIfNull(simulation);
        ArgumentNullException.ThrowIfNull(settings);

        _simulation = simulation;
        _chemistry = ModuleResolver.Resolve<IChemistryRules, PlaceholderChemistryRules>(
            typeof(LabInspectorWindow).Assembly,
            simulation.GetType().Assembly);

        ApplySettingsToControls(settings);

        if (cachedPulse is not null)
        {
            _lastPulse = cachedPulse;
        }

        _lastRefreshUtc = DateTime.UtcNow;
        RenderLatestFromSimulation(cachedStats);
    }

    internal void ApplySettingsToControls(AppSettings settings)
    {
        _settings = settings;
        _suppressSettingsEvents = true;
        try
        {
            int clampedFps = Math.Clamp(settings.TargetFps, 5, 60);
            double clampedIntensity = Math.Clamp(settings.VisualIntensity, 0.2, 1.0);
            double clampedThreshold = Math.Clamp(settings.BatteryThreshold, 0.05, 0.50);

            FpsSlider.Value = clampedFps;
            FpsValueText.Text = $"{clampedFps} FPS";

            IntensitySlider.Value = clampedIntensity;
            IntensityValueText.Text = clampedIntensity.ToString("F2");

            BatteryPauseCheckBox.IsChecked = settings.PauseOnBatteryLow;
            BatteryThresholdSlider.Value = clampedThreshold;
            BatteryThresholdSlider.IsEnabled = settings.PauseOnBatteryLow;
            BatteryThresholdText.Text = $"{Math.Round(clampedThreshold * 100.0):0}%";
        }
        finally
        {
            _suppressSettingsEvents = false;
        }
    }

    internal void PushStats(WorldStats stats, EnvironmentPulse pulse)
    {
        if (_isCleanedUp)
        {
            return;
        }

        _lastStats = stats;
        _lastPulse = pulse;

        if (_isDisplayPaused)
        {
            return;
        }

        DateTime now = DateTime.UtcNow;
        if ((now - _lastRefreshUtc) < RefreshInterval)
        {
            return;
        }

        _lastRefreshUtc = now;
        UpdateEnvironmentAndStats(stats, pulse);

        if (_simulation is not null)
        {
            var snapshot = SafeGetRenderSnapshot(_simulation);
            if (snapshot is not null)
            {
                _lastSnapshot = snapshot;
                RenderSnapshot(snapshot, pulse);
            }
        }
    }

    internal void TriggerResetWithoutConfirmation()
    {
        ExecuteResetUniverse();
    }

    internal void CleanupResources()
    {
        if (_isCleanedUp)
        {
            return;
        }

        _isCleanedUp = true;
        UnwireEvents();

        WorldMapImage.Source = null;
        WorldMapOverlay.Children.Clear();
        MacromoleculesContainerPanel.Children.Clear();
        DominantSpeciesPanel.Children.Clear();
        OrganismListBox.ItemsSource = null;
        EventsListBox.ItemsSource = null;

        _mapBitmap = null;
        _mapPixels = [];
        _mapBitmapGridW = 0;
        _mapBitmapGridH = 0;
        _mapHitTargets.Clear();
        _expandedMacromoleculeKeys.Clear();
        _selectedOrganismId = null;
        _autoTrackedOrganismId = null;
        _lastInspectedOrganismId = null;
        _renderedOrganismStructureKey = null;
        _lastExpandedSeedOrganismId = null;
        _lastSnapshot = null;
        _lastStats = null;
        _lastPulse = null;
        _simulation = null;
        _chemistry = null;
        SettingsChanged = null;
    }

    private void RenderLatestFromSimulation(WorldStats? fallbackStats)
    {
        if (_simulation is null)
        {
            return;
        }

        WorldRenderSnapshot? snapshot = SafeGetRenderSnapshot(_simulation);
        if (snapshot is not null)
        {
            _lastSnapshot = snapshot;
            _lastStats = snapshot.Stats;
            RenderSnapshot(snapshot, _lastPulse);
        }
        else if (fallbackStats is not null && _lastPulse is not null)
        {
            _lastStats = fallbackStats;
            UpdateEnvironmentAndStats(fallbackStats, _lastPulse);
        }
        else if (fallbackStats is not null)
        {
            _lastStats = fallbackStats;
            UpdateStatsSection(fallbackStats);
        }
    }

    private void BuildStaticUiElements()
    {
        ConfigureRatioBarHost(DisturbanceBarHost, DisturbanceBarFill);
        ConfigureRatioBarHost(ReactionEaseBarHost, ReactionEaseBarFill);
        ConfigureRatioBarHost(DiffusionBarHost, DiffusionBarFill);
        ConfigureRatioBarHost(SelectedEnergyBarHost, SelectedEnergyBarFill);
        ConfigureRatioBarHost(SelectedIntegrityBarHost, SelectedIntegrityBarFill);
        ConfigureRatioBarHost(SelectedWasteBarHost, SelectedWasteBarFill);

        // Build 10-class molecule inflow bars
        InflowBarsPanel.Children.Clear();
        _inflowRows.Clear();
        foreach (var kind in LabPalette.OrderedMoleculeKinds)
        {
            var spec = LabPalette.GetMolecule(kind);
            var rowGrid = new WpfControls.Grid { Margin = new Thickness(0, 1.5, 0, 1.5) };
            rowGrid.ColumnDefinitions.Add(new WpfControls.ColumnDefinition { Width = new GridLength(86) });
            rowGrid.ColumnDefinitions.Add(new WpfControls.ColumnDefinition { Width = new GridLength(1, GridUnitType.Star) });
            rowGrid.ColumnDefinitions.Add(new WpfControls.ColumnDefinition { Width = new GridLength(36) });

            var labelStack = new WpfControls.StackPanel
            {
                Orientation = System.Windows.Controls.Orientation.Horizontal,
                VerticalAlignment = System.Windows.VerticalAlignment.Center,
                ToolTip = $"{spec.Symbol} · {spec.ChineseName}\n色碼: {spec.HexColor}"
            };

            labelStack.Children.Add(new WpfShapes.Rectangle
            {
                Width = 7,
                Height = 7,
                RadiusX = 1.5,
                RadiusY = 1.5,
                Fill = spec.Brush,
                Margin = new Thickness(0, 0, 5, 0),
                VerticalAlignment = System.Windows.VerticalAlignment.Center
            });

            labelStack.Children.Add(new WpfControls.TextBlock
            {
                Text = spec.Symbol,
                FontFamily = LabPalette.MonoFont,
                FontSize = 9.5,
                FontWeight = FontWeights.Bold,
                Foreground = spec.Brush,
                Width = 26
            });

            labelStack.Children.Add(new WpfControls.TextBlock
            {
                Text = ShortChineseLabel(kind),
                FontSize = 9.5,
                Foreground = LabPalette.TextSecondaryBrush,
                VerticalAlignment = System.Windows.VerticalAlignment.Center
            });

            WpfControls.Grid.SetColumn(labelStack, 0);
            rowGrid.Children.Add(labelStack);

            var barHost = new WpfControls.Grid
            {
                Height = 6,
                Background = LabPalette.BarTrackBrush,
                VerticalAlignment = System.Windows.VerticalAlignment.Center,
                Margin = new Thickness(2, 0, 6, 0),
                ClipToBounds = true
            };
            var fill = new WpfControls.Border
            {
                Background = spec.Brush,
                CornerRadius = new CornerRadius(2),
                Opacity = 0.88
            };
            ConfigureRatioBarHost(barHost, fill);
            WpfControls.Grid.SetColumn(barHost, 1);
            rowGrid.Children.Add(barHost);

            var valText = new WpfControls.TextBlock
            {
                Text = "0",
                FontFamily = LabPalette.MonoFont,
                FontSize = 9.5,
                Foreground = LabPalette.TextPrimaryBrush,
                HorizontalAlignment = System.Windows.HorizontalAlignment.Right,
                VerticalAlignment = System.Windows.VerticalAlignment.Center
            };
            WpfControls.Grid.SetColumn(valText, 2);
            rowGrid.Children.Add(valText);

            InflowBarsPanel.Children.Add(rowGrid);
            _inflowRows.Add(new InflowBarRow
            {
                Kind = kind,
                Symbol = spec.Symbol,
                DisplayName = spec.ChineseName,
                HexColor = spec.HexColor,
                ColorBrush = spec.Brush,
                FillBar = fill,
                ValueText = valText,
                BarHost = barHost
            });
        }

        // Build world-level stacked bar & 10-class breakdown legend (2x5)
        WorldStackedBar.Children.Clear();
        WorldBreakdownGrid.Children.Clear();
        _worldBreakdownRows.Clear();
        foreach (var kind in LabPalette.OrderedMoleculeKinds)
        {
            var spec = LabPalette.GetMolecule(kind);
            var seg = new WpfControls.Border
            {
                Height = 8,
                Width = 0,
                Background = spec.Brush,
                ToolTip = $"{spec.Symbol} · {spec.ChineseName}"
            };
            WorldStackedBar.Children.Add(seg);

            var cell = new WpfControls.DockPanel
            {
                Margin = new Thickness(0, 1.5, 6, 1.5),
                ToolTip = $"{spec.Symbol} · {spec.ChineseName}"
            };
            var left = new WpfControls.StackPanel { Orientation = System.Windows.Controls.Orientation.Horizontal };
            left.Children.Add(new WpfShapes.Ellipse
            {
                Width = 6,
                Height = 6,
                Fill = spec.Brush,
                Margin = new Thickness(0, 0, 4, 0),
                VerticalAlignment = System.Windows.VerticalAlignment.Center
            });
            left.Children.Add(new WpfControls.TextBlock
            {
                Text = spec.Symbol,
                FontFamily = LabPalette.MonoFont,
                FontSize = 9.5,
                Foreground = spec.Brush
            });
            cell.Children.Add(left);

            var val = new WpfControls.TextBlock
            {
                Text = "0",
                FontFamily = LabPalette.MonoFont,
                FontSize = 9.5,
                Foreground = LabPalette.TextSecondaryBrush,
                HorizontalAlignment = System.Windows.HorizontalAlignment.Right
            };
            cell.Children.Add(val);
            WorldBreakdownGrid.Children.Add(cell);

            _worldBreakdownRows.Add(new WorldBreakdownRow
            {
                Kind = kind,
                Segment = seg,
                ValueText = val
            });
        }

        // Build selected cell InternalPool 2x5 chip grid (all 10 classes)
        SelectedPoolGrid.Children.Clear();
        _selectedPoolChips.Clear();
        foreach (var kind in LabPalette.OrderedMoleculeKinds)
        {
            var spec = LabPalette.GetMolecule(kind);
            bool isWaste = kind is FunctionalMoleculeKind.DamagedMolecule or FunctionalMoleculeKind.SpentEnergyCarrier;
            var chip = new WpfControls.Border
            {
                Background = isWaste ? spec.DimFillBrush : LabPalette.InsetBrush,
                BorderBrush = spec.BorderBrush,
                BorderThickness = new Thickness(0.8),
                CornerRadius = new CornerRadius(3),
                Padding = new Thickness(6, 3, 6, 3),
                Margin = new Thickness(2),
                ToolTip = $"{spec.Symbol} · {spec.ChineseName}\n色碼: {spec.HexColor}"
            };

            var dp = new WpfControls.DockPanel();
            var sym = new WpfControls.StackPanel { Orientation = System.Windows.Controls.Orientation.Horizontal };
            sym.Children.Add(new WpfShapes.Ellipse
            {
                Width = 6,
                Height = 6,
                Fill = spec.Brush,
                Margin = new Thickness(0, 0, 4, 0),
                VerticalAlignment = System.Windows.VerticalAlignment.Center
            });
            sym.Children.Add(new WpfControls.TextBlock
            {
                Text = spec.Symbol,
                FontFamily = LabPalette.MonoFont,
                FontSize = 9,
                FontWeight = FontWeights.Bold,
                Foreground = spec.Brush
            });
            dp.Children.Add(sym);

            var countText = new WpfControls.TextBlock
            {
                Text = "0",
                FontFamily = LabPalette.MonoFont,
                FontSize = 9.5,
                Foreground = LabPalette.TextPrimaryBrush,
                HorizontalAlignment = System.Windows.HorizontalAlignment.Right
            };
            dp.Children.Add(countText);

            chip.Child = dp;
            SelectedPoolGrid.Children.Add(chip);
            _selectedPoolChips.Add(new PoolChipRefs { Kind = kind, CountText = countText });
        }

        // Build bottom compact 10-class legend
        MoleculeLegendPanel.Children.Clear();
        foreach (var kind in LabPalette.OrderedMoleculeKinds)
        {
            var spec = LabPalette.GetMolecule(kind);
            var item = new WpfControls.StackPanel
            {
                Orientation = System.Windows.Controls.Orientation.Horizontal,
                Margin = new Thickness(6, 0, 0, 0),
                ToolTip = $"{spec.Symbol} · {spec.ChineseName}"
            };
            item.Children.Add(new WpfShapes.Rectangle
            {
                Width = 7,
                Height = 7,
                RadiusX = 1.5,
                RadiusY = 1.5,
                Fill = spec.Brush,
                Margin = new Thickness(0, 0, 3, 0),
                VerticalAlignment = System.Windows.VerticalAlignment.Center
            });
            item.Children.Add(new WpfControls.TextBlock
            {
                Text = $"{spec.Symbol} {ShortChineseLabel(kind)}",
                FontFamily = LabPalette.MonoFont,
                FontSize = 9,
                Foreground = LabPalette.TextMutedBrush
            });
            MoleculeLegendPanel.Children.Add(item);
        }
    }

    private void WireEvents()
    {
        FpsSlider.ValueChanged += OnControlSettingChanged;
        IntensitySlider.ValueChanged += OnControlSettingChanged;
        BatteryPauseCheckBox.Checked += OnBatteryPauseToggled;
        BatteryPauseCheckBox.Unchecked += OnBatteryPauseToggled;
        BatteryThresholdSlider.ValueChanged += OnControlSettingChanged;
        PauseRefreshButton.Click += OnPauseRefreshButtonClick;
        ResetButton.Click += OnResetButtonClick;
        ExportButton.Click += OnExportButtonClick;
        AutoTrackButton.Click += OnAutoTrackButtonClick;
        OrganismListBox.SelectionChanged += OnOrganismListSelectionChanged;
        MapViewportGrid.MouseLeftButtonDown += OnMapMouseLeftButtonDown;
        MapViewportGrid.SizeChanged += OnMapViewportSizeChanged;
        WorldStackedBar.SizeChanged += OnWorldStackedBarSizeChanged;
        Closed += OnWindowClosed;
    }

    private void UnwireEvents()
    {
        FpsSlider.ValueChanged -= OnControlSettingChanged;
        IntensitySlider.ValueChanged -= OnControlSettingChanged;
        BatteryPauseCheckBox.Checked -= OnBatteryPauseToggled;
        BatteryPauseCheckBox.Unchecked -= OnBatteryPauseToggled;
        BatteryThresholdSlider.ValueChanged -= OnControlSettingChanged;
        PauseRefreshButton.Click -= OnPauseRefreshButtonClick;
        ResetButton.Click -= OnResetButtonClick;
        ExportButton.Click -= OnExportButtonClick;
        AutoTrackButton.Click -= OnAutoTrackButtonClick;
        OrganismListBox.SelectionChanged -= OnOrganismListSelectionChanged;
        MapViewportGrid.MouseLeftButtonDown -= OnMapMouseLeftButtonDown;
        MapViewportGrid.SizeChanged -= OnMapViewportSizeChanged;
        WorldStackedBar.SizeChanged -= OnWorldStackedBarSizeChanged;
        Closed -= OnWindowClosed;
    }

    private void OnWindowClosed(object? sender, EventArgs e)
    {
        CleanupResources();
    }

    private void OnPauseRefreshButtonClick(object sender, RoutedEventArgs e)
    {
        _isDisplayPaused = !_isDisplayPaused;
        if (_isDisplayPaused)
        {
            PauseRefreshButton.Content = "恢復更新";
            PauseRefreshButton.Style = (Style)FindResource("WarningButton");
            SetStatus("已暫停觀察台畫面更新 · 背景模擬持續進行");
        }
        else
        {
            PauseRefreshButton.Content = "暫停更新";
            PauseRefreshButton.Style = (Style)FindResource("LabButton");
            _lastRefreshUtc = DateTime.UtcNow;
            RenderLatestFromSimulation(_lastStats);
            SetStatus("已恢復觀察台畫面更新 · 每 1500 ms 節流刷新");
        }
    }

    private void OnControlSettingChanged(object sender, RoutedPropertyChangedEventArgs<double> e)
    {
        if (_suppressSettingsEvents || _isCleanedUp)
        {
            return;
        }

        EmitSettingsChanged();
    }

    private void OnBatteryPauseToggled(object sender, RoutedEventArgs e)
    {
        if (_suppressSettingsEvents || _isCleanedUp)
        {
            return;
        }

        BatteryThresholdSlider.IsEnabled = BatteryPauseCheckBox.IsChecked == true;
        EmitSettingsChanged();
    }

    private void EmitSettingsChanged()
    {
        int fps = Math.Clamp((int)Math.Round(FpsSlider.Value), 5, 60);
        double intensity = Math.Clamp(Math.Round(IntensitySlider.Value, 2), 0.2, 1.0);
        bool pauseOnBattery = BatteryPauseCheckBox.IsChecked == true;
        double threshold = Math.Clamp(Math.Round(BatteryThresholdSlider.Value, 2), 0.05, 0.50);

        FpsValueText.Text = $"{fps} FPS";
        IntensityValueText.Text = intensity.ToString("F2");
        BatteryThresholdText.Text = $"{Math.Round(threshold * 100.0):0}%";
        BatteryThresholdSlider.IsEnabled = pauseOnBattery;

        _settings = _settings with
        {
            TargetFps = fps,
            VisualIntensity = intensity,
            PauseOnBatteryLow = pauseOnBattery,
            BatteryThreshold = threshold
        };

        SettingsChanged?.Invoke(this, _settings);
        string batteryState = pauseOnBattery ? $"開 {threshold * 100:0}%" : "關";
        SetStatus($"已套用設定 · {fps} FPS · 視覺強度 {intensity:F2} · 低電量暫停 {batteryState}");
    }

    private void OnResetButtonClick(object sender, RoutedEventArgs e)
    {
        if (_simulation is null)
        {
            return;
        }

        var confirm = System.Windows.MessageBox.Show(
            this,
            "確定要以目前的模擬參數重置整個生態宇宙嗎？\n尚未匯出的演化進度將會遺失。",
            "確認重置宇宙",
            MessageBoxButton.YesNo,
            MessageBoxImage.Warning,
            MessageBoxResult.No);

        if (confirm != MessageBoxResult.Yes)
        {
            return;
        }

        ExecuteResetUniverse();
    }

    private void ExecuteResetUniverse()
    {
        if (_simulation is null)
        {
            return;
        }

        try
        {
            _simulation.Reset(_settings.Simulation);
            _selectedOrganismId = null;
            _autoTrackedOrganismId = null;
            _lastInspectedOrganismId = null;
            _autoTrackDominant = true;
            _renderedOrganismStructureKey = null;
            _lastExpandedSeedOrganismId = null;
            _expandedMacromoleculeKeys.Clear();
            _lastEventSignatureTick = -1;
            _lastEventSignatureCount = -1;
            _lastSpeciesSignature = null;
            _lastOrganismListSignature = null;
            _lastRefreshUtc = DateTime.UtcNow;
            UpdateAutoTrackVisuals();

            var snapshot = SafeGetRenderSnapshot(_simulation);
            if (snapshot is not null)
            {
                _lastSnapshot = snapshot;
                _lastStats = snapshot.Stats;
                RenderSnapshot(snapshot, _lastPulse);
            }

            SetStatus($"宇宙已重置 · 種子 {_settings.Simulation.RandomSeed} · 網格 {_settings.Simulation.GridWidth}×{_settings.Simulation.GridHeight}");
        }
        catch (Exception ex)
        {
            SetStatus($"重置宇宙失敗：{ex.Message}", isError: true);
        }
    }

    private void OnExportButtonClick(object sender, RoutedEventArgs e)
    {
        if (_simulation is null)
        {
            SetStatus("目前無作用中的模擬實例，無法匯出快照", isError: true);
            return;
        }

        var dialog = new Microsoft.Win32.SaveFileDialog
        {
            Title = "匯出生態宇宙 JSON 快照",
            Filter = "JSON 快照檔 (*.json)|*.json|所有檔案 (*.*)|*.*",
            DefaultExt = ".json",
            FileName = $"chembio_snapshot_T{_lastStats?.Tick ?? 0}.json"
        };

        if (dialog.ShowDialog(this) != true)
        {
            return;
        }

        try
        {
            string json = _simulation.ExportSnapshotJson();
            File.WriteAllText(dialog.FileName, json, Encoding.UTF8);
            SetStatus($"已匯出 JSON 快照至：{dialog.FileName}");
        }
        catch (Exception ex)
        {
            SetStatus($"匯出快照失敗：{ex.Message}", isError: true);
        }
    }

    private void OnAutoTrackButtonClick(object sender, RoutedEventArgs e)
    {
        _autoTrackDominant = !_autoTrackDominant;
        if (_autoTrackDominant)
        {
            _selectedOrganismId = null;
            _autoTrackedOrganismId = null;
        }
        else if (_selectedOrganismId is null && _autoTrackedOrganismId is not null)
        {
            _selectedOrganismId = _autoTrackedOrganismId;
        }

        UpdateAutoTrackVisuals();
        if (_lastSnapshot is not null)
        {
            SelectAndRenderInspector(_lastSnapshot);
            DrawMapOverlay(_lastSnapshot, _lastPulse);
            UpdateOrganismListSelectionVisual(ResolveInspectedOrganism(_lastSnapshot)?.OrganismId);
        }
    }

    private void OnOrganismListSelectionChanged(object sender, WpfControls.SelectionChangedEventArgs e)
    {
        if (_suppressSelectionEvents || _isCleanedUp)
        {
            return;
        }

        if (OrganismListBox.SelectedItem is OrganismListItem item)
        {
            LockOnOrganism(item.OrganismId);
        }
    }

    private void OnMapMouseLeftButtonDown(object sender, WpfInput.MouseButtonEventArgs e)
    {
        if (_lastSnapshot is null || _mapHitTargets.Count == 0)
        {
            return;
        }

        var pos = e.GetPosition(WorldMapOverlay);
        string? bestId = null;
        double bestDistSq = double.MaxValue;

        foreach (var target in _mapHitTargets)
        {
            double dx = pos.X - target.CenterX;
            double dy = pos.Y - target.CenterY;
            double distSq = (dx * dx) + (dy * dy);
            double limitSq = target.HitRadius * target.HitRadius;
            if (distSq <= limitSq && distSq < bestDistSq)
            {
                bestDistSq = distSq;
                bestId = target.OrganismId;
            }
        }

        if (bestId is null)
        {
            double viewW = Math.Max(1.0, WorldMapOverlay.ActualWidth);
            double viewH = Math.Max(1.0, WorldMapOverlay.ActualHeight);
            int gx = Math.Clamp((int)(pos.X / viewW * _lastSnapshot.GridWidth), 0, Math.Max(0, _lastSnapshot.GridWidth - 1));
            int gy = Math.Clamp((int)(pos.Y / viewH * _lastSnapshot.GridHeight), 0, Math.Max(0, _lastSnapshot.GridHeight - 1));

            bestId = _lastSnapshot.Organisms
                .Where(o => o.GridX == gx && o.GridY == gy)
                .OrderByDescending(o => o.EnergyReserve)
                .Select(o => o.OrganismId)
                .FirstOrDefault();
        }

        if (bestId is not null)
        {
            LockOnOrganism(bestId);
        }
    }

    private void OnMapViewportSizeChanged(object sender, SizeChangedEventArgs e)
    {
        if (_lastSnapshot is not null && !_isCleanedUp)
        {
            DrawMapOverlay(_lastSnapshot, _lastPulse);
        }
    }

    private void OnWorldStackedBarSizeChanged(object sender, SizeChangedEventArgs e)
    {
        if (_lastStats is not null && !_isCleanedUp)
        {
            UpdateWorldStackedBar(_lastStats.TotalMoleculeBreakdown);
        }
    }

    private void LockOnOrganism(string organismId)
    {
        _selectedOrganismId = organismId;
        _autoTrackedOrganismId = organismId;
        _autoTrackDominant = false;
        UpdateAutoTrackVisuals();

        if (_lastSnapshot is not null)
        {
            SelectAndRenderInspector(_lastSnapshot);
            DrawMapOverlay(_lastSnapshot, _lastPulse);
            UpdateOrganismListSelectionVisual(_selectedOrganismId);
            SetStatus($"已鎖定檢視細胞：{organismId}");
        }
    }

    private void UpdateAutoTrackVisuals()
    {
        if (_autoTrackDominant)
        {
            AutoTrackButton.Content = "自動追蹤：開";
            TrackingModeText.Text = "自動追蹤優勢細胞";
            TrackingModeText.Foreground = LabPalette.SuccessBrush;
            TrackingModeBadge.Background = LabPalette.SuccessBgBrush;
            TrackingModeBadge.BorderBrush = LabPalette.SuccessBrush;
        }
        else
        {
            AutoTrackButton.Content = "自動追蹤：關";
            TrackingModeText.Text = "手動鎖定檢視";
            TrackingModeText.Foreground = LabPalette.WarningBrush;
            TrackingModeBadge.Background = LabPalette.WarningBgBrush;
            TrackingModeBadge.BorderBrush = LabPalette.WarningBrush;
        }
    }

    private void UpdateEnvironmentAndStats(WorldStats stats, EnvironmentPulse pulse)
    {
        UpdatePulseSection(pulse);
        UpdateStatsSection(stats);
    }

    private void UpdatePulseSection(EnvironmentPulse pulse)
    {
        InflowPatternText.Text = LabPalette.GetInflowPatternLabel(pulse.Pattern);
        InflowPatternText.ToolTip = $"流入模式：{pulse.Pattern}";

        int maxInflow = 1;
        for (int i = 0; i < _inflowRows.Count; i++)
        {
            int c = pulse.MoleculeInflow.GetCount(_inflowRows[i].Kind);
            if (c > maxInflow)
            {
                maxInflow = c;
            }
        }

        for (int i = 0; i < _inflowRows.Count; i++)
        {
            var row = _inflowRows[i];
            int count = Math.Max(0, pulse.MoleculeInflow.GetCount(row.Kind));
            row.ValueText.Text = count.ToString();
            SetRatioBar(row.BarHost, (double)count / maxInflow);
        }

        DisturbanceValueText.Text = pulse.DisturbanceIntensity.ToString("F2");
        SetRatioBar(DisturbanceBarHost, Math.Clamp(pulse.DisturbanceIntensity, 0.0, 1.0));

        ReactionEaseValueText.Text = $"{pulse.ReactionEase:F2}×";
        SetRatioBar(ReactionEaseBarHost, Math.Clamp((pulse.ReactionEase - 0.35) / 1.50, 0.0, 1.0));

        DiffusionValueText.Text = pulse.DiffusionRate.ToString("F3");
        SetRatioBar(DiffusionBarHost, Math.Clamp((pulse.DiffusionRate - 0.05) / 0.50, 0.0, 1.0));

        HotspotCountText.Text = pulse.ActiveHotspotCount.ToString();
        HueShiftText.Text = $"{(pulse.DominantHueShift >= 0 ? "+" : "")}{pulse.DominantHueShift:F1}°";
        HueShiftSwatch.Background = LabPalette.CreateFrozenBrush(
            LabPalette.HsvToColor(195.0 + pulse.DominantHueShift, 0.72, 0.86));
    }

    private void UpdateStatsSection(WorldStats stats)
    {
        HeaderTickText.Text = $"T+{stats.Tick:D6}";

        long delta = stats.TotalMolecules - stats.ExpectedConservedMolecules;
        bool conserved = delta == 0;

        TotalMoleculesText.Text = stats.TotalMolecules.ToString("N0");
        string sign = delta >= 0 ? "+" : "";
        ConservationDeltaText.Text = $"{stats.ExpectedConservedMolecules:N0} · Δ {sign}{delta}";
        ConservationDeltaText.ToolTip = $"實際總數：{stats.TotalMolecules:N0}\n預期守恆：{stats.ExpectedConservedMolecules:N0}\n差值：{sign}{delta}";

        if (conserved)
        {
            ConservedBadgeText.Text = "守恆";
            ConservedBadgeText.Foreground = LabPalette.SuccessBrush;
            ConservedBadge.Background = LabPalette.SuccessBgBrush;
            ConservedBadge.BorderBrush = LabPalette.SuccessBrush;
            ConservationDeltaText.Foreground = LabPalette.SuccessBrush;

            HeaderConservedText.Text = "守恆";
            HeaderConservedText.Foreground = LabPalette.SuccessBrush;
            HeaderConservedBadge.Background = LabPalette.SuccessBgBrush;
            HeaderConservedBadge.BorderBrush = LabPalette.SuccessBrush;
        }
        else
        {
            string diff = $"Δ {sign}{delta}";
            ConservedBadgeText.Text = diff;
            ConservedBadgeText.Foreground = LabPalette.DangerBrush;
            ConservedBadge.Background = LabPalette.DangerBgBrush;
            ConservedBadge.BorderBrush = LabPalette.DangerBrush;
            ConservationDeltaText.Foreground = LabPalette.DangerBrush;

            HeaderConservedText.Text = $"不守恆 {diff}";
            HeaderConservedText.Foreground = LabPalette.DangerBrush;
            HeaderConservedBadge.Background = LabPalette.DangerBgBrush;
            HeaderConservedBadge.BorderBrush = LabPalette.DangerBrush;
        }

        TotalMacromoleculesText.Text = stats.TotalMacromolecules.ToString("N0");
        TotalOrgansText.Text = stats.TotalOrgans.ToString("N0");
        TotalColoniesText.Text = stats.TotalMicroColonies.ToString("N0");
        TotalOrganismsText.Text = stats.ActiveOrganismCount.ToString("N0");
        TotalSpeciesText.Text = stats.DistinctSpeciesCount.ToString("N0");
        TotalDebrisText.Text = stats.TotalDebris.ToString("F1");

        UpdateWorldStackedBar(stats.TotalMoleculeBreakdown);
    }

    private void UpdateWorldStackedBar(MoleculePool breakdown)
    {
        double total = Math.Max(1.0, breakdown.TotalCount);
        double hostWidth = WorldStackedBar.ActualWidth;
        if (hostWidth <= 1.0)
        {
            hostWidth = 250.0;
        }

        for (int i = 0; i < _worldBreakdownRows.Count; i++)
        {
            var row = _worldBreakdownRows[i];
            int count = Math.Max(0, breakdown.GetCount(row.Kind));
            row.ValueText.Text = count.ToString("N0");
            row.Segment.Width = hostWidth * (count / total);
        }
    }

    private void RenderSnapshot(WorldRenderSnapshot snapshot, EnvironmentPulse? pulse)
    {
        MapDimensionText.Text = $"{snapshot.GridWidth} × {snapshot.GridHeight}";
        UpdateStatsSection(snapshot.Stats);
        if (pulse is not null)
        {
            UpdatePulseSection(pulse);
        }

        RenderWorldMapBitmap(snapshot);
        DrawMapOverlay(snapshot, pulse);
        UpdateDominantSpeciesChips(snapshot);
        UpdateOrganismList(snapshot);
        UpdateEventsFeed(snapshot);
        SelectAndRenderInspector(snapshot);
    }

    private void RenderWorldMapBitmap(WorldRenderSnapshot snapshot)
    {
        int gw = Math.Max(1, snapshot.GridWidth);
        int gh = Math.Max(1, snapshot.GridHeight);
        int pxW = gw * CellPixelSize;
        int pxH = gh * CellPixelSize;

        if (_mapBitmap is null || _mapBitmapGridW != gw || _mapBitmapGridH != gh)
        {
            _mapBitmapGridW = gw;
            _mapBitmapGridH = gh;
            _mapBitmap = new WpfMediaImaging.WriteableBitmap(pxW, pxH, 96, 96, WpfMedia.PixelFormats.Bgra32, null);
            _mapPixels = new byte[pxW * pxH * 4];
            WorldMapImage.Source = _mapBitmap;
        }

        double maxDensity = 1.0;
        for (int i = 0; i < snapshot.Cells.Count; i++)
        {
            if (snapshot.Cells[i].EnergyDensity > maxDensity)
            {
                maxDensity = snapshot.Cells[i].EnergyDensity;
            }
        }

        int stride = pxW * 4;
        // Dark slate baseline #141A21
        for (int i = 0; i < _mapPixels.Length; i += 4)
        {
            _mapPixels[i] = 33;     // B
            _mapPixels[i + 1] = 26; // G
            _mapPixels[i + 2] = 20; // R
            _mapPixels[i + 3] = 255;
        }

        for (int i = 0; i < snapshot.Cells.Count; i++)
        {
            var cell = snapshot.Cells[i];
            if ((uint)cell.X >= (uint)gw || (uint)cell.Y >= (uint)gh)
            {
                continue;
            }

            double norm = Math.Clamp(cell.EnergyDensity / maxDensity, 0.0, 1.0);
            double intensity = Math.Sqrt(norm);
            var domColor = cell.DominantMolecule == FunctionalMoleculeKind.None
                ? WpfMedia.Color.FromRgb(28, 36, 46)
                : LabPalette.GetMolecule(cell.DominantMolecule).Color;

            double debrisTint = Math.Clamp(cell.DebrisMass / 25.0, 0.0, 0.42);
            double colonyBoost = Math.Min(0.26, cell.MicroColonyCount * 0.07);

            double baseR = 20.0 + (domColor.R * (0.08 + intensity * 0.48)) + (debrisTint * 70.0);
            double baseG = 26.0 + (domColor.G * (0.08 + intensity * 0.48)) + (colonyBoost * 68.0);
            double baseB = 33.0 + (domColor.B * (0.08 + intensity * 0.48)) + (colonyBoost * 48.0);

            byte cr = (byte)Math.Clamp(baseR, 0, 255);
            byte cg = (byte)Math.Clamp(baseG, 0, 255);
            byte cb = (byte)Math.Clamp(baseB, 0, 255);

            byte borderR = (byte)Math.Clamp(baseR * 0.78 + 10, 0, 255);
            byte borderG = (byte)Math.Clamp(baseG * 0.78 + 12, 0, 255);
            byte borderB = (byte)Math.Clamp(baseB * 0.78 + 16, 0, 255);

            int startX = cell.X * CellPixelSize;
            int startY = cell.Y * CellPixelSize;

            for (int py = 0; py < CellPixelSize; py++)
            {
                bool isEdgeY = py == 0;
                int rowOffset = (startY + py) * stride;
                for (int px = 0; px < CellPixelSize; px++)
                {
                    int idx = rowOffset + ((startX + px) * 4);
                    bool isEdge = isEdgeY || px == 0;
                    _mapPixels[idx] = isEdge ? borderB : cb;
                    _mapPixels[idx + 1] = isEdge ? borderG : cg;
                    _mapPixels[idx + 2] = isEdge ? borderR : cr;
                    _mapPixels[idx + 3] = 255;
                }
            }

            if (cell.MicroColonyCount > 0)
            {
                int dots = Math.Min(cell.MicroColonyCount, 4);
                for (int d = 0; d < dots; d++)
                {
                    int dx = startX + 3 + (d * 3);
                    int dy = startY + CellPixelSize - 4;
                    if (dx + 1 < pxW && dy + 1 < pxH)
                    {
                        SetPixel(dx, dy, stride, 232, 198, 76);
                        SetPixel(dx + 1, dy, stride, 232, 198, 76);
                    }
                }
            }
        }

        _mapBitmap.WritePixels(new Int32Rect(0, 0, pxW, pxH), _mapPixels, stride, 0);
    }

    private void SetPixel(int x, int y, int stride, byte r, byte g, byte b)
    {
        int idx = (y * stride) + (x * 4);
        _mapPixels[idx] = b;
        _mapPixels[idx + 1] = g;
        _mapPixels[idx + 2] = r;
        _mapPixels[idx + 3] = 255;
    }

    private void DrawMapOverlay(WorldRenderSnapshot snapshot, EnvironmentPulse? pulse)
    {
        WorldMapOverlay.Children.Clear();
        _mapHitTargets.Clear();

        double viewW = WorldMapOverlay.ActualWidth;
        double viewH = WorldMapOverlay.ActualHeight;
        if (viewW < 8.0 || viewH < 8.0 || snapshot.GridWidth <= 0 || snapshot.GridHeight <= 0)
        {
            return;
        }

        double cellW = viewW / snapshot.GridWidth;
        double cellH = viewH / snapshot.GridHeight;

        if (snapshot.GridWidth <= 40 && snapshot.GridHeight <= 24)
        {
            for (int x = 1; x < snapshot.GridWidth; x++)
            {
                WorldMapOverlay.Children.Add(new WpfShapes.Line
                {
                    X1 = x * cellW,
                    Y1 = 0,
                    X2 = x * cellW,
                    Y2 = viewH,
                    Stroke = _cellGridBrush,
                    StrokeThickness = 0.6,
                    IsHitTestVisible = false
                });
            }

            for (int y = 1; y < snapshot.GridHeight; y++)
            {
                WorldMapOverlay.Children.Add(new WpfShapes.Line
                {
                    X1 = 0,
                    Y1 = y * cellH,
                    X2 = viewW,
                    Y2 = y * cellH,
                    Stroke = _cellGridBrush,
                    StrokeThickness = 0.6,
                    IsHitTestVisible = false
                });
            }
        }

        int hotspotCount = Math.Min(pulse?.ActiveHotspotCount ?? 0, snapshot.Cells.Count);
        if (hotspotCount > 0)
        {
            var topHotspots = snapshot.Cells
                .OrderByDescending(c => c.EnergyDensity)
                .Take(hotspotCount);

            foreach (var hs in topHotspots)
            {
                double x = hs.X * cellW + 1.5;
                double y = hs.Y * cellH + 1.5;
                var box = new WpfShapes.Rectangle
                {
                    Width = Math.Max(2.0, cellW - 3.0),
                    Height = Math.Max(2.0, cellH - 3.0),
                    Stroke = _hotspotStrokeBrush,
                    StrokeThickness = 1.2,
                    StrokeDashArray = new WpfMedia.DoubleCollection { 3, 2 },
                    RadiusX = 2,
                    RadiusY = 2,
                    IsHitTestVisible = false
                };
                WpfControls.Canvas.SetLeft(box, x);
                WpfControls.Canvas.SetTop(box, y);
                WorldMapOverlay.Children.Add(box);
            }
        }

        string? resolvedSelectedId = ResolveInspectedOrganism(snapshot)?.OrganismId;

        for (int i = 0; i < snapshot.Organisms.Count; i++)
        {
            var org = snapshot.Organisms[i];
            var macros = GetCellMacromolecules(org);
            double normX = NormalizeCoord(org.PositionX, org.GridX, snapshot.GridWidth);
            double normY = NormalizeCoord(org.PositionY, org.GridY, snapshot.GridHeight);
            double cx = normX * viewW;
            double cy = normY * viewH;

            bool isSelected = resolvedSelectedId is not null &&
                              string.Equals(org.OrganismId, resolvedSelectedId, StringComparison.Ordinal);

            double radius = 4.2 + Math.Clamp(org.EnergyReserve / EnergyReserveDisplayMax, 0.0, 1.0) * 3.8;
            double hue = org.ActiveProfile?.VisualMotif.PrimaryHue ?? 195.0;
            var color = LabPalette.HsvToColor(hue, 0.72, 0.90);
            var fill = LabPalette.CreateFrozenBrush(color);

            if (isSelected)
            {
                double ringR = radius + 4.5;
                var ring = new WpfShapes.Ellipse
                {
                    Width = ringR * 2.0,
                    Height = ringR * 2.0,
                    Stroke = _selectedRingBrush,
                    StrokeThickness = 1.6,
                    StrokeDashArray = new WpfMedia.DoubleCollection { 2.5, 1.5 },
                    IsHitTestVisible = false
                };
                WpfControls.Canvas.SetLeft(ring, cx - ringR);
                WpfControls.Canvas.SetTop(ring, cy - ringR);
                WorldMapOverlay.Children.Add(ring);
            }

            var dot = new WpfShapes.Ellipse
            {
                Width = radius * 2.0,
                Height = radius * 2.0,
                Fill = fill,
                Stroke = isSelected ? _selectedRingBrush : LabPalette.BackgroundBrush,
                StrokeThickness = isSelected ? 1.5 : 1.0,
                ToolTip = $"{org.SpeciesName} · {org.OrganismId}\n" +
                          $"世代 G{org.Generation} · 大分子 {macros.Count}\n" +
                          $"膜 AB {org.MembraneBarrierCount} 層 · 完整度 {Math.Clamp(org.BoundaryIntegrity, 0.0, 1.0) * 100:F0}%\n" +
                          $"能量 {org.EnergyReserve:F1} · 座標 {org.GridX},{org.GridY}\n點擊鎖定檢視"
            };
            WpfControls.Canvas.SetLeft(dot, cx - radius);
            WpfControls.Canvas.SetTop(dot, cy - radius);
            WorldMapOverlay.Children.Add(dot);

            _mapHitTargets.Add((org.OrganismId, cx, cy, Math.Max(12.0, radius + 5.0)));
        }
    }

    private void UpdateDominantSpeciesChips(WorldRenderSnapshot snapshot)
    {
        SpeciesCountHintText.Text = $"{snapshot.DominantSpecies.Count} 種";

        string? activeSpeciesId = ResolveInspectedOrganism(snapshot)?.SpeciesId;
        var sb = new StringBuilder();
        for (int i = 0; i < snapshot.DominantSpecies.Count && i < 12; i++)
        {
            var s = snapshot.DominantSpecies[i];
            sb.Append(s.SpeciesId).Append(':').Append(s.PopulationCount).Append(';');
        }

        sb.Append('|').Append(activeSpeciesId);
        string signature = sb.ToString();
        if (string.Equals(signature, _lastSpeciesSignature, StringComparison.Ordinal))
        {
            return;
        }

        _lastSpeciesSignature = signature;
        DominantSpeciesPanel.Children.Clear();

        if (snapshot.DominantSpecies.Count == 0)
        {
            DominantSpeciesPanel.Children.Add(new WpfControls.TextBlock
            {
                Text = "尚無優勢譜系",
                FontSize = 10,
                Foreground = LabPalette.TextMutedBrush,
                Margin = new Thickness(2, 2, 0, 2)
            });
            return;
        }

        for (int i = 0; i < snapshot.DominantSpecies.Count && i < 10; i++)
        {
            var sp = snapshot.DominantSpecies[i];
            bool isSelected = string.Equals(sp.SpeciesId, activeSpeciesId, StringComparison.Ordinal);
            var swatchBrush = LabPalette.CreateFrozenBrush(
                LabPalette.HsvToColor(sp.RepresentativeMotif.PrimaryHue, 0.72, 0.88));

            var chipContent = new WpfControls.StackPanel { Orientation = System.Windows.Controls.Orientation.Horizontal };
            chipContent.Children.Add(new WpfShapes.Ellipse
            {
                Width = 7,
                Height = 7,
                Fill = swatchBrush,
                Margin = new Thickness(0, 0, 5, 0),
                VerticalAlignment = System.Windows.VerticalAlignment.Center
            });
            chipContent.Children.Add(new WpfControls.TextBlock
            {
                Text = $"{sp.SpeciesName} ×{sp.PopulationCount}",
                FontSize = 10,
                Foreground = isSelected ? LabPalette.AccentCyanBrush : LabPalette.TextPrimaryBrush
            });

            string capturedSpeciesId = sp.SpeciesId;
            var btn = new WpfControls.Button
            {
                Style = (Style)FindResource("LabButton"),
                Content = chipContent,
                Padding = new Thickness(7, 2, 7, 2),
                Margin = new Thickness(0, 0, 5, 0),
                BorderBrush = isSelected ? LabPalette.AccentCyanBrush : LabPalette.BorderBrush,
                Background = isSelected ? LabPalette.CreateFrozenBrush(WpfMedia.Color.FromArgb(40, 76, 184, 232)) : LabPalette.CardBrush,
                ToolTip = $"{sp.SpeciesName} · {sp.SpeciesId}\n個體數: {sp.PopulationCount}\n平均能量: {sp.AverageEnergyReserve:F1}\n平均完整度: {sp.AverageBoundaryIntegrity * 100:F0}%\n點擊檢視此譜系能量最高細胞"
            };
            btn.Click += (_, _) =>
            {
                if (_lastSnapshot is null)
                {
                    return;
                }

                var best = _lastSnapshot.Organisms
                    .Where(o => string.Equals(o.SpeciesId, capturedSpeciesId, StringComparison.Ordinal))
                    .OrderByDescending(o => o.EnergyReserve)
                    .FirstOrDefault();
                if (best is not null)
                {
                    LockOnOrganism(best.OrganismId);
                }
            };

            DominantSpeciesPanel.Children.Add(btn);
        }
    }

    private void UpdateOrganismList(WorldRenderSnapshot snapshot)
    {
        var sorted = snapshot.Organisms
            .OrderByDescending(o => o.EnergyReserve)
            .ThenByDescending(o => GetCellMacromolecules(o).Count)
            .Take(32)
            .ToList();

        string? selectedId = ResolveInspectedOrganism(snapshot)?.OrganismId;
        var sb = new StringBuilder(sorted.Count * 16);
        foreach (var o in sorted)
        {
            sb.Append(o.OrganismId).Append(':').Append((int)Math.Round(o.EnergyReserve * 2.0)).Append(';');
        }

        sb.Append('|').Append(selectedId);
        string sig = sb.ToString();
        if (string.Equals(sig, _lastOrganismListSignature, StringComparison.Ordinal))
        {
            return;
        }

        _lastOrganismListSignature = sig;
        var items = sorted.Select(o => new OrganismListItem(
            o.OrganismId,
            o.SpeciesId,
            o.SpeciesName,
            o.Generation,
            o.GridX,
            o.GridY,
            o.EnergyReserve,
            o.BoundaryIntegrity,
            GetCellMacromolecules(o).Count,
            LabPalette.CreateFrozenBrush(LabPalette.HsvToColor(o.ActiveProfile?.VisualMotif.PrimaryHue ?? 195.0, 0.72, 0.88)),
            string.Equals(o.OrganismId, selectedId, StringComparison.Ordinal))).ToList();

        _suppressSelectionEvents = true;
        try
        {
            OrganismListBox.ItemsSource = items;
            OrganismListBox.SelectedItem = items.FirstOrDefault(i => i.IsSelected);
        }
        finally
        {
            _suppressSelectionEvents = false;
        }
    }

    private void UpdateOrganismListSelectionVisual(string? organismId)
    {
        if (OrganismListBox.ItemsSource is not IEnumerable<OrganismListItem> items)
        {
            return;
        }

        _suppressSelectionEvents = true;
        try
        {
            OrganismListBox.SelectedItem = organismId is null
                ? null
                : items.FirstOrDefault(i => string.Equals(i.OrganismId, organismId, StringComparison.Ordinal));
        }
        finally
        {
            _suppressSelectionEvents = false;
        }
    }

    private void UpdateEventsFeed(WorldRenderSnapshot snapshot)
    {
        var events = snapshot.RecentEvents;
        EventsCountText.Text = $"{events.Count} 筆";

        long latestTick = events.Count > 0 ? events[^1].Tick : -1;
        string? latestSummary = events.Count > 0 ? events[^1].Summary : null;
        if (latestTick == _lastEventSignatureTick &&
            events.Count == _lastEventSignatureCount &&
            string.Equals(latestSummary, _lastEventSignatureLastSummary, StringComparison.Ordinal))
        {
            return;
        }

        _lastEventSignatureTick = latestTick;
        _lastEventSignatureCount = events.Count;
        _lastEventSignatureLastSummary = latestSummary;

        var items = new List<EventLogItem>(events.Count);
        for (int i = events.Count - 1; i >= 0; i--)
        {
            var ev = events[i];
            var (label, fg, bg) = LabPalette.GetEventStyle(ev.EventKind);
            items.Add(new EventLogItem(
                ev.Tick,
                $"T+{ev.Tick:D5}",
                ev.EventKind,
                label,
                fg,
                bg,
                ev.SpeciesId,
                ev.Summary));
        }

        EventsListBox.ItemsSource = items;
    }

    private void SelectAndRenderInspector(WorldRenderSnapshot snapshot)
    {
        var org = ResolveInspectedOrganism(snapshot);
        if (org is null)
        {
            EmptyInspectorCard.Visibility = Visibility.Visible;
            OrganismInspectorContent.Visibility = Visibility.Collapsed;
            _renderedOrganismStructureKey = null;
            _lastInspectedOrganismId = null;
            return;
        }

        EmptyInspectorCard.Visibility = Visibility.Collapsed;
        OrganismInspectorContent.Visibility = Visibility.Visible;

        var motif = org.ActiveProfile?.VisualMotif;
        if (motif.HasValue)
        {
            var c1 = LabPalette.HsvToColor(motif.Value.PrimaryHue, 0.72, 0.86);
            var c2 = LabPalette.HsvToColor(motif.Value.SecondaryHue, 0.65, 0.62);
            SelectedSpeciesSwatch.Background = new WpfMedia.LinearGradientBrush(c1, c2, 45.0);
        }
        else
        {
            SelectedSpeciesSwatch.Background = LabPalette.AccentCyanBrush;
        }

        SelectedSpeciesNameText.Text = org.SpeciesName;
        SelectedIdsText.Text = $"{org.SpeciesId} · {org.OrganismId}";
        SelectedGenerationText.Text = $"G{org.Generation}";
        SelectedCoordsText.Text = $"{org.GridX},{org.GridY} · {org.AgeTicks}t";

        SelectedEnergyText.Text = $"{org.EnergyReserve:F1} / {EnergyReserveDisplayMax:F0}";
        SetRatioBar(SelectedEnergyBarHost, Math.Clamp(org.EnergyReserve / EnergyReserveDisplayMax, 0.0, 1.0));

        double integrity = Math.Clamp(org.BoundaryIntegrity, 0.0, 1.0);
        SelectedIntegrityText.Text = $"{org.MembraneBarrierCount}層 · {integrity * 100.0:F0}%";
        SetRatioBar(SelectedIntegrityBarHost, integrity);
        SelectedIntegrityBarFill.Background = integrity >= 0.6
            ? LabPalette.AccentCyanBrush
            : integrity >= 0.3 ? LabPalette.WarningBrush : LabPalette.DangerBrush;

        int poolTotal = org.InternalPool.TotalCount;
        int wasteCount = org.InternalPool.DamagedMolecule + org.InternalPool.SpentEnergyCarrier;
        double wasteRatio = poolTotal > 0 ? Math.Clamp((double)wasteCount / poolTotal, 0.0, 1.0) : 0.0;
        var wasteBrush = wasteRatio >= 0.50
            ? LabPalette.DangerBrush
            : wasteRatio >= 0.25 ? LabPalette.WarningBrush : LabPalette.SuccessBrush;
        SelectedWastePressureText.Text = $"{wasteRatio * 100.0:F0}%";
        SelectedWastePressureText.Foreground = wasteBrush;
        SelectedWasteBarFill.Background = wasteBrush;
        SetRatioBar(SelectedWasteBarHost, wasteRatio);
        SelectedWastePanel.ToolTip =
            $"受損分子 DM：{org.InternalPool.DamagedMolecule}\n" +
            $"失活能量 SEC：{org.InternalPool.SpentEnergyCarrier}\n" +
            $"細胞內池總數：{poolTotal}\n" +
            $"廢物佔比：{wasteRatio * 100.0:F1}%\n反映細胞滲透壓壓力";

        var macros = GetCellMacromolecules(org);
        int totalBound = 0;
        for (int i = 0; i < macros.Count; i++)
        {
            totalBound += macros[i].GetMoleculeCost().TotalCount;
        }

        SelectedPoolSummaryText.Text = $"游離 {poolTotal} · 膜AB {org.MembraneBarrierCount} · 鍵結 {totalBound}";
        for (int i = 0; i < _selectedPoolChips.Count; i++)
        {
            var chip = _selectedPoolChips[i];
            chip.CountText.Text = org.InternalPool.GetCount(chip.Kind).ToString();
        }

        bool isSameOrganism = string.Equals(_lastInspectedOrganismId, org.OrganismId, StringComparison.Ordinal);
        _lastInspectedOrganismId = org.OrganismId;

        string structureKey = ComputeOrganismStructureKey(org, macros);
        if (!string.Equals(structureKey, _renderedOrganismStructureKey, StringComparison.Ordinal))
        {
            _renderedOrganismStructureKey = structureKey;
            RebuildMacromoleculeCards(org, macros, preserveScrollOffset: isSameOrganism);
        }
    }

    private void RebuildMacromoleculeCards(OrganismState org, IReadOnlyList<MacromoleculeMatrix> macros, bool preserveScrollOffset)
    {
        double prevVerticalOffset = preserveScrollOffset ? InspectorScrollViewer.VerticalOffset : 0.0;
        MacromoleculesContainerPanel.Children.Clear();

        if (macros.Count == 0)
        {
            MacromoleculesContainerPanel.Children.Add(new WpfControls.Border
            {
                Background = LabPalette.CardBrush,
                BorderBrush = LabPalette.BorderBrush,
                BorderThickness = new Thickness(1),
                CornerRadius = new CornerRadius(5),
                Padding = new Thickness(12),
                Child = new WpfControls.TextBlock
                {
                    Text = "此細胞尚未組裝大分子矩陣",
                    FontSize = 11,
                    Foreground = LabPalette.TextMutedBrush
                }
            });
            RestoreInspectorScrollPosition(preserveScrollOffset, prevVerticalOffset);
            return;
        }

        var profiles = new MacromoleculeProfile?[macros.Count];
        for (int i = 0; i < macros.Count; i++)
        {
            profiles[i] = _chemistry?.EvaluateMacromolecule(macros[i]);
        }

        // Seed default expansion only once per newly inspected organism when none are expanded yet
        if (!string.Equals(_lastExpandedSeedOrganismId, org.OrganismId, StringComparison.Ordinal))
        {
            _lastExpandedSeedOrganismId = org.OrganismId;
            bool hasAnyExpanded = false;
            for (int i = 0; i < macros.Count; i++)
            {
                if (_expandedMacromoleculeKeys.Contains(BuildMacromoleculeExpandKey(macros[i])))
                {
                    hasAnyExpanded = true;
                    break;
                }
            }

            if (!hasAnyExpanded)
            {
                _expandedMacromoleculeKeys.Add(BuildMacromoleculeExpandKey(macros[0]));
            }
        }

        // Compact overview flow diagram across the cell's macromolecules
        double avgCoupling = org.Organs.Count > 0
            ? org.Organs.Average(o => o.Blueprint.Capabilities.PipelineCouplingScore)
            : 0.0;
        var diagramCanvas = MatrixVisualBuilder.BuildCouplingDiagram(macros, profiles, avgCoupling);
        diagramCanvas.HorizontalAlignment = System.Windows.HorizontalAlignment.Center;

        var overviewCard = new WpfControls.Border
        {
            Background = LabPalette.CardBrush,
            BorderBrush = LabPalette.BorderBrush,
            BorderThickness = new Thickness(1),
            CornerRadius = new CornerRadius(5),
            Padding = new Thickness(8),
            Margin = new Thickness(0, 0, 0, 8)
        };
        var overviewStack = new WpfControls.StackPanel();
        var overviewHeader = new WpfControls.DockPanel { Margin = new Thickness(0, 0, 0, 5) };
        overviewHeader.Children.Add(new WpfControls.TextBlock
        {
            Text = $"大分子反應網路 · {macros.Count} 組",
            FontSize = 10.5,
            FontWeight = FontWeights.SemiBold,
            Foreground = LabPalette.AccentTealBrush
        });
        overviewHeader.Children.Add(new WpfControls.TextBlock
        {
            Text = $"膜保護 AB {org.MembraneBarrierCount} 層",
            FontFamily = LabPalette.MonoFont,
            FontSize = 9.5,
            Foreground = LabPalette.AccentCyanBrush,
            HorizontalAlignment = System.Windows.HorizontalAlignment.Right
        });
        overviewStack.Children.Add(overviewHeader);
        overviewStack.Children.Add(new WpfControls.Border
        {
            Background = LabPalette.InsetBrush,
            BorderBrush = LabPalette.BorderBrush,
            BorderThickness = new Thickness(1),
            CornerRadius = new CornerRadius(4),
            Padding = new Thickness(4),
            Child = new WpfControls.ScrollViewer
            {
                HorizontalScrollBarVisibility = WpfControls.ScrollBarVisibility.Auto,
                VerticalScrollBarVisibility = WpfControls.ScrollBarVisibility.Disabled,
                Content = diagramCanvas
            }
        });
        overviewCard.Child = overviewStack;
        MacromoleculesContainerPanel.Children.Add(overviewCard);

        // Collapsible Expander cards preserving expand state across 1500ms refreshes
        var signatureOccurrences = new Dictionary<string, int>(StringComparer.Ordinal);
        for (int i = 0; i < macros.Count; i++)
        {
            var matrix = macros[i];
            var profile = profiles[i];
            string sig = matrix.ComputeSignature();
            signatureOccurrences.TryGetValue(sig, out int occurrence);
            signatureOccurrences[sig] = occurrence + 1;

            string expandKey = BuildMacromoleculeExpandKey(matrix, occurrence);
            bool isExpanded = _expandedMacromoleculeKeys.Contains(expandKey);

            var expander = new WpfControls.Expander
            {
                Style = (Style)FindResource("LabExpander"),
                IsExpanded = isExpanded,
                Header = BuildMacromoleculeHeader(i, matrix, profile),
                Content = BuildMacromoleculeBody(matrix, profile)
            };

            string capturedKey = expandKey;
            expander.Expanded += (_, _) => _expandedMacromoleculeKeys.Add(capturedKey);
            expander.Collapsed += (_, _) => _expandedMacromoleculeKeys.Remove(capturedKey);

            MacromoleculesContainerPanel.Children.Add(expander);
        }

        RestoreInspectorScrollPosition(preserveScrollOffset, prevVerticalOffset);
    }

    private void RestoreInspectorScrollPosition(bool preserveScrollOffset, double prevVerticalOffset)
    {
        Dispatcher.BeginInvoke(
            DispatcherPriority.Loaded,
            () =>
            {
                if (_isCleanedUp)
                {
                    return;
                }

                if (preserveScrollOffset)
                {
                    InspectorScrollViewer.ScrollToVerticalOffset(prevVerticalOffset);
                }
                else
                {
                    InspectorScrollViewer.ScrollToTop();
                }
            });
    }

    private static UIElement BuildMacromoleculeHeader(int index, MacromoleculeMatrix matrix, MacromoleculeProfile? profile)
    {
        var header = new WpfControls.DockPanel { LastChildFill = false };
        var left = new WpfControls.StackPanel
        {
            Orientation = System.Windows.Controls.Orientation.Horizontal,
            VerticalAlignment = System.Windows.VerticalAlignment.Center
        };

        left.Children.Add(new WpfControls.TextBlock
        {
            Text = $"M{index + 1} · {matrix.Rows}×{matrix.Columns}",
            FontFamily = LabPalette.MonoFont,
            FontSize = 10.5,
            FontWeight = FontWeights.Bold,
            Foreground = LabPalette.TextPrimaryBrush,
            Margin = new Thickness(0, 0, 8, 0),
            VerticalAlignment = System.Windows.VerticalAlignment.Center
        });

        if (profile is not null)
        {
            var primaryColor = LabPalette.HsvToColor(profile.VisualMotif.PrimaryHue, 0.72, 0.86);
            var secondaryColor = LabPalette.HsvToColor(profile.VisualMotif.SecondaryHue, 0.65, 0.68);
            left.Children.Add(new WpfControls.Border
            {
                Width = 16,
                Height = 9,
                CornerRadius = new CornerRadius(2),
                Background = new WpfMedia.LinearGradientBrush(primaryColor, secondaryColor, 0),
                BorderBrush = LabPalette.BorderStrongBrush,
                BorderThickness = new Thickness(0.6),
                Margin = new Thickness(0, 0, 6, 0),
                VerticalAlignment = System.Windows.VerticalAlignment.Center,
                ToolTip = $"視覺基序：{LabPalette.GetPatternModeLabel(profile.VisualMotif.PatternMode)} · 對稱階 {profile.VisualMotif.SymmetryOrder}"
            });

            if (profile.HasCatalyticRole)
            {
                left.Children.Add(CreateRoleTag("催化", LabPalette.GetMolecule(FunctionalMoleculeKind.CatalyticResidue).Brush, LabPalette.RoleCatalyticBgBrush, "具備催化活性角色"));
            }
            if (profile.HasMembraneRole)
            {
                left.Children.Add(CreateRoleTag("膜門", LabPalette.GetMolecule(FunctionalMoleculeKind.TransmembraneCarrier).Brush, LabPalette.RoleMembraneBgBrush, "具備跨膜門控或障壁角色"));
            }
            if (profile.HasReplicationRole)
            {
                left.Children.Add(CreateRoleTag("複製", LabPalette.GetMolecule(FunctionalMoleculeKind.TemplateMonomer).Brush, LabPalette.RoleReplicationBgBrush, "具備模板複製角色"));
            }
            if (profile.HasActiveTransportDrive)
            {
                left.Children.Add(CreateRoleTag("主動排廢", LabPalette.GetMolecule(FunctionalMoleculeKind.EnergyCarrier).Brush, LabPalette.RoleActiveTransportBgBrush, "消耗 EC 驅動受損與失活分子主動外排"));
            }
        }

        header.Children.Add(left);

        if (profile is not null)
        {
            var right = new WpfControls.StackPanel
            {
                Orientation = System.Windows.Controls.Orientation.Horizontal,
                VerticalAlignment = System.Windows.VerticalAlignment.Center
            };
            var stabilityBrush = profile.Stability >= 0.6
                ? LabPalette.SuccessBrush
                : profile.Stability >= 0.35 ? LabPalette.WarningBrush : LabPalette.DangerBrush;
            right.Children.Add(CreateStatPill($"穩定 {profile.Stability:F2}", stabilityBrush, "大分子拓撲穩定度"));
            right.Children.Add(CreateStatPill($"通透 {profile.Permeability:F2}", LabPalette.AccentCyanBrush, "整體被動通透度基準"));
            WpfControls.DockPanel.SetDock(right, System.Windows.Controls.Dock.Right);
            header.Children.Add(right);
        }

        return header;
    }

    private UIElement BuildMacromoleculeBody(MacromoleculeMatrix matrix, MacromoleculeProfile? profile)
    {
        var stack = new WpfControls.StackPanel();

        // EC / AB / HC / AL biophysical metrics strip
        if (profile is not null)
        {
            var metricWrap = new WpfControls.Primitives.UniformGrid { Columns = 5, Margin = new Thickness(0, 0, 0, 7) };
            metricWrap.Children.Add(CreateMetricCell("EC 效率", $"{profile.EcEfficiencyBonus:+0.00;-0.00;0.00}", LabPalette.GetMolecule(FunctionalMoleculeKind.EnergyCarrier).Brush, "高能鍵轉換效率加成"));
            metricWrap.Children.Add(CreateMetricCell("EC 錯誤率", $"{profile.EcErrorRateBonus:+0.00;-0.00;0.00}", LabPalette.WarningBrush, "能量轉換副產物錯誤率偏移"));
            metricWrap.Children.Add(CreateMetricCell("AB 保護", $"{profile.AbProtectionFactor:F2}", LabPalette.GetMolecule(FunctionalMoleculeKind.AmphiphilicBarrier).Brush, "雙親脂類對膜與分子之保護係數"));
            metricWrap.Children.Add(CreateMetricCell("HC 破壞", $"{profile.HcDestructionFactor:F2}", LabPalette.GetMolecule(FunctionalMoleculeKind.HydrolyticCleaver).Brush, "跨膜或水解過程之斷鍵破壞係數"));
            metricWrap.Children.Add(CreateMetricCell("AL 靈敏", $"{profile.AlGateSensitivity:F2}", LabPalette.GetMolecule(FunctionalMoleculeKind.AllostericLigand).Brush, "異位調節對滲透壓開關門控靈敏度"));
            stack.Children.Add(metricWrap);

            // TC GatePermeability 10-class panel (2 x 5)
            stack.Children.Add(BuildGatePermeabilityPanel(profile));
        }

        // Matrix Canvas + Reaction Equations
        var bodyWrap = new WpfControls.WrapPanel { Orientation = System.Windows.Controls.Orientation.Horizontal };

        var matrixCanvas = MatrixVisualBuilder.BuildMatrixCanvas(matrix, _chemistry);
        var matrixScroll = new WpfControls.ScrollViewer
        {
            HorizontalScrollBarVisibility = WpfControls.ScrollBarVisibility.Auto,
            VerticalScrollBarVisibility = WpfControls.ScrollBarVisibility.Disabled,
            Margin = new Thickness(0, 0, 10, 6),
            Content = matrixCanvas
        };
        bodyWrap.Children.Add(matrixScroll);

        var rxPanel = new WpfControls.StackPanel { MinWidth = 195, Margin = new Thickness(0, 0, 0, 4) };
        rxPanel.Children.Add(new WpfControls.TextBlock
        {
            Text = profile is null ? "拓撲反應方程式" : $"拓撲反應方程式 · {profile.Reactions.Count} 條",
            FontSize = 9.5,
            FontWeight = FontWeights.SemiBold,
            Foreground = LabPalette.TextSecondaryBrush,
            Margin = new Thickness(0, 0, 0, 3)
        });

        if (profile is not null && profile.Reactions.Count > 0)
        {
            for (int r = 0; r < profile.Reactions.Count; r++)
            {
                rxPanel.Children.Add(MatrixVisualBuilder.BuildReactionRow(profile.Reactions[r]));
            }
        }
        else
        {
            rxPanel.Children.Add(new WpfControls.TextBlock
            {
                Text = "無活躍偶聯反應",
                FontSize = 9.5,
                Foreground = LabPalette.TextMutedBrush
            });
        }

        // Synthesis Cost Summary (all 10 classes)
        var cost = profile?.SynthesisCost ?? matrix.GetMoleculeCost();
        var costLine = new WpfControls.WrapPanel { Margin = new Thickness(0, 4, 0, 0) };
        costLine.Children.Add(new WpfControls.TextBlock
        {
            Text = $"合成成本 {cost.TotalCount} · ",
            FontFamily = LabPalette.MonoFont,
            FontSize = 8.5,
            Foreground = LabPalette.TextMutedBrush,
            VerticalAlignment = System.Windows.VerticalAlignment.Center
        });
        foreach (var kind in LabPalette.OrderedMoleculeKinds)
        {
            int c = cost.GetCount(kind);
            if (c <= 0) continue;
            var spec = LabPalette.GetMolecule(kind);
            costLine.Children.Add(new WpfControls.TextBlock
            {
                Text = $"{spec.Symbol}{c} ",
                FontFamily = LabPalette.MonoFont,
                FontSize = 8.5,
                Foreground = spec.Brush
            });
        }
        rxPanel.Children.Add(costLine);

        bodyWrap.Children.Add(rxPanel);
        stack.Children.Add(bodyWrap);

        return stack;
    }

    private static UIElement BuildGatePermeabilityPanel(MacromoleculeProfile profile)
    {
        var gateValues = profile.GatePermeability;
        var container = new WpfControls.Border
        {
            Background = LabPalette.InsetBrush,
            BorderBrush = LabPalette.BorderBrush,
            BorderThickness = new Thickness(0.8),
            CornerRadius = new CornerRadius(4),
            Padding = new Thickness(7, 5, 7, 5),
            Margin = new Thickness(0, 0, 0, 7)
        };

        var stack = new WpfControls.StackPanel();
        var title = new WpfControls.DockPanel { Margin = new Thickness(0, 0, 0, 4) };
        title.Children.Add(new WpfControls.TextBlock
        {
            Text = "TC 門控通透度",
            FontSize = 9.5,
            FontWeight = FontWeights.SemiBold,
            Foreground = LabPalette.TextSecondaryBrush,
            ToolTip = "10 類分子通過此大分子跨膜門控之通透係數，含 DM 與 SEC"
        });
        title.Children.Add(new WpfControls.TextBlock
        {
            Text = gateValues is null ? "預設基準" : "10 類獨立權重",
            FontFamily = LabPalette.MonoFont,
            FontSize = 8.5,
            Foreground = LabPalette.TextMutedBrush,
            HorizontalAlignment = System.Windows.HorizontalAlignment.Right
        });
        stack.Children.Add(title);

        var grid = new WpfControls.Primitives.UniformGrid { Columns = 5 };
        for (int i = 0; i < LabPalette.OrderedMoleculeKinds.Length; i++)
        {
            var kind = LabPalette.OrderedMoleculeKinds[i];
            var spec = LabPalette.GetMolecule(kind);
            double value = gateValues is not null && i < gateValues.Length
                ? gateValues[i]
                : profile.Permeability;
            double clampedRatio = Math.Clamp(value, 0.0, 1.0);

            var cell = new WpfControls.StackPanel
            {
                Margin = new Thickness(2, 1.5, 2, 1.5),
                ToolTip = $"{spec.Symbol} · {spec.ChineseName}\n門控通透度：{value:F2}"
            };

            var row = new WpfControls.DockPanel();
            row.Children.Add(new WpfControls.TextBlock
            {
                Text = spec.Symbol,
                FontFamily = LabPalette.MonoFont,
                FontSize = 8.5,
                FontWeight = FontWeights.Bold,
                Foreground = spec.Brush
            });
            row.Children.Add(new WpfControls.TextBlock
            {
                Text = value.ToString("F2"),
                FontFamily = LabPalette.MonoFont,
                FontSize = 8.5,
                Foreground = LabPalette.TextSecondaryBrush,
                HorizontalAlignment = System.Windows.HorizontalAlignment.Right
            });
            cell.Children.Add(row);

            var barHost = new WpfControls.Grid
            {
                Height = 4,
                Background = LabPalette.BarTrackBrush,
                Margin = new Thickness(0, 1.5, 0, 0),
                ClipToBounds = true
            };
            var fill = new WpfControls.Border
            {
                Background = spec.Brush,
                CornerRadius = new CornerRadius(1.5),
                Opacity = 0.85
            };
            ConfigureRatioBarHost(barHost, fill);
            SetRatioBar(barHost, clampedRatio);
            cell.Children.Add(barHost);

            grid.Children.Add(cell);
        }

        stack.Children.Add(grid);
        container.Child = stack;
        return container;
    }

    private static UIElement CreateRoleTag(
        string text,
        WpfMedia.SolidColorBrush foreground,
        WpfMedia.SolidColorBrush background,
        string tooltip)
    {
        return new WpfControls.Border
        {
            Background = background,
            BorderBrush = foreground,
            BorderThickness = new Thickness(0.8),
            CornerRadius = new CornerRadius(3),
            Padding = new Thickness(5, 1, 5, 1),
            Margin = new Thickness(0, 0, 4, 0),
            VerticalAlignment = System.Windows.VerticalAlignment.Center,
            ToolTip = tooltip,
            Child = new WpfControls.TextBlock
            {
                Text = text,
                FontSize = 9,
                FontWeight = FontWeights.SemiBold,
                Foreground = foreground
            }
        };
    }

    private static UIElement CreateMetricCell(
        string label,
        string value,
        WpfMedia.SolidColorBrush accent,
        string tooltip)
    {
        return new WpfControls.Border
        {
            Background = LabPalette.InsetBrush,
            BorderBrush = LabPalette.BorderBrush,
            BorderThickness = new Thickness(0.8),
            CornerRadius = new CornerRadius(3),
            Padding = new Thickness(5, 3, 5, 3),
            Margin = new Thickness(1.5, 0, 1.5, 0),
            ToolTip = tooltip,
            Child = new WpfControls.StackPanel
            {
                Children =
                {
                    new WpfControls.TextBlock
                    {
                        Text = label,
                        FontSize = 8.5,
                        Foreground = LabPalette.TextMutedBrush
                    },
                    new WpfControls.TextBlock
                    {
                        Text = value,
                        FontFamily = LabPalette.MonoFont,
                        FontSize = 10,
                        FontWeight = FontWeights.SemiBold,
                        Foreground = accent
                    }
                }
            }
        };
    }

    private static UIElement CreateStatPill(string text, WpfMedia.SolidColorBrush accent, string? tooltip = null)
    {
        return new WpfControls.Border
        {
            Background = LabPalette.InsetBrush,
            BorderBrush = accent,
            BorderThickness = new Thickness(0.8),
            CornerRadius = new CornerRadius(3),
            Padding = new Thickness(6, 1.5, 6, 1.5),
            Margin = new Thickness(4, 0, 0, 0),
            VerticalAlignment = System.Windows.VerticalAlignment.Center,
            ToolTip = tooltip,
            Child = new WpfControls.TextBlock
            {
                Text = text,
                FontFamily = LabPalette.MonoFont,
                FontSize = 9,
                Foreground = accent,
                VerticalAlignment = System.Windows.VerticalAlignment.Center
            }
        };
    }

    private OrganismState? ResolveInspectedOrganism(WorldRenderSnapshot snapshot)
    {
        if (snapshot.Organisms.Count == 0)
        {
            _autoTrackedOrganismId = null;
            return null;
        }

        if (!_autoTrackDominant && _selectedOrganismId is not null)
        {
            var found = snapshot.Organisms.FirstOrDefault(
                o => string.Equals(o.OrganismId, _selectedOrganismId, StringComparison.Ordinal));
            if (found is not null)
            {
                _autoTrackedOrganismId = found.OrganismId;
                return found;
            }
        }

        if (_autoTrackedOrganismId is not null)
        {
            var pinned = snapshot.Organisms.FirstOrDefault(
                o => string.Equals(o.OrganismId, _autoTrackedOrganismId, StringComparison.Ordinal));
            if (pinned is not null)
            {
                return pinned;
            }
        }

        OrganismState? picked = null;
        string? topSpeciesId = snapshot.DominantSpecies.Count > 0 ? snapshot.DominantSpecies[0].SpeciesId : null;
        if (topSpeciesId is not null)
        {
            picked = snapshot.Organisms
                .Where(o => string.Equals(o.SpeciesId, topSpeciesId, StringComparison.Ordinal))
                .OrderByDescending(o => o.EnergyReserve)
                .ThenByDescending(o => GetCellMacromolecules(o).Count)
                .FirstOrDefault();
        }

        picked ??= snapshot.Organisms
            .OrderByDescending(o => o.EnergyReserve)
            .ThenByDescending(o => GetCellMacromolecules(o).Count)
            .FirstOrDefault();

        _autoTrackedOrganismId = picked?.OrganismId;
        return picked;
    }

    private static IReadOnlyList<MacromoleculeMatrix> GetCellMacromolecules(OrganismState org)
    {
        if (org.Macromolecules.Count > 0)
        {
            return org.Macromolecules;
        }

        if (org.Organs.Count == 0)
        {
            return [];
        }

        var flattened = new List<MacromoleculeMatrix>();
        for (int i = 0; i < org.Organs.Count; i++)
        {
            var mats = org.Organs[i].Blueprint.Macromolecules;
            for (int j = 0; j < mats.Count; j++)
            {
                flattened.Add(mats[j]);
            }
        }

        return flattened;
    }

    private static string BuildMacromoleculeExpandKey(MacromoleculeMatrix matrix, int occurrenceIndex = 0)
    {
        string sig = matrix.ComputeSignature();
        return occurrenceIndex <= 0 ? sig : $"{sig}#{occurrenceIndex}";
    }

    private static string ComputeOrganismStructureKey(OrganismState org, IReadOnlyList<MacromoleculeMatrix> macros)
    {
        var sb = new StringBuilder(128);
        sb.Append(org.OrganismId).Append('|').Append(macros.Count).Append('|');
        for (int i = 0; i < macros.Count; i++)
        {
            sb.Append(macros[i].ComputeSignature()).Append(',');
        }

        return sb.ToString();
    }

    private static WorldRenderSnapshot? SafeGetRenderSnapshot(IWorldSimulation simulation)
    {
        try
        {
            return simulation.GetRenderSnapshot();
        }
        catch
        {
            return null;
        }
    }

    private static double NormalizeCoord(double pos, int gridIndex, int gridSize)
    {
        if (gridSize <= 0)
        {
            return 0.5;
        }

        double candidate = double.IsFinite(pos) ? pos : gridIndex + 0.5;
        if (candidate < 0.0 || candidate > gridSize)
        {
            candidate = gridIndex + 0.5;
        }

        return Math.Clamp(candidate / gridSize, 0.02, 0.98);
    }

    private static void ConfigureRatioBarHost(WpfControls.Grid host, WpfControls.Border fill)
    {
        host.Children.Clear();
        host.ColumnDefinitions.Clear();
        host.ColumnDefinitions.Add(new WpfControls.ColumnDefinition { Width = new GridLength(0, GridUnitType.Star) });
        host.ColumnDefinitions.Add(new WpfControls.ColumnDefinition { Width = new GridLength(1, GridUnitType.Star) });
        WpfControls.Grid.SetColumn(fill, 0);
        fill.HorizontalAlignment = System.Windows.HorizontalAlignment.Stretch;
        fill.Width = double.NaN;
        host.Children.Add(fill);
    }

    private static void SetRatioBar(WpfControls.Grid host, double ratio)
    {
        if (host.ColumnDefinitions.Count < 2)
        {
            return;
        }

        double clamped = double.IsFinite(ratio) ? Math.Clamp(ratio, 0.0, 1.0) : 0.0;
        host.ColumnDefinitions[0].Width = new GridLength(clamped, GridUnitType.Star);
        host.ColumnDefinitions[1].Width = new GridLength(1.0 - clamped, GridUnitType.Star);
    }

    private static string ShortChineseLabel(FunctionalMoleculeKind kind) => kind switch
    {
        FunctionalMoleculeKind.AmphiphilicBarrier => "雙親",
        FunctionalMoleculeKind.CatalyticResidue => "催化",
        FunctionalMoleculeKind.EnergyCarrier => "高能",
        FunctionalMoleculeKind.TemplateMonomer => "模板",
        FunctionalMoleculeKind.RedoxMediator => "氧還",
        FunctionalMoleculeKind.AllostericLigand => "異位",
        FunctionalMoleculeKind.TransmembraneCarrier => "跨膜",
        FunctionalMoleculeKind.HydrolyticCleaver => "水解",
        FunctionalMoleculeKind.DamagedMolecule => "受損",
        FunctionalMoleculeKind.SpentEnergyCarrier => "失活",
        _ => "—"
    };

    private void SetStatus(string message, bool isError = false)
    {
        StatusToastText.Text = message;
        StatusToastText.Foreground = isError ? LabPalette.DangerBrush : LabPalette.TextSecondaryBrush;
    }
}
