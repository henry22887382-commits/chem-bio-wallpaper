using ChemBio.Core.Contracts;
using WpfMedia = System.Windows.Media;

namespace ChemBio.Wallpaper.Lab;

internal sealed record MoleculeVisualSpec(
    FunctionalMoleculeKind Kind,
    string Symbol,
    string ChineseName,
    string HexColor,
    WpfMedia.Color Color,
    WpfMedia.SolidColorBrush Brush,
    WpfMedia.SolidColorBrush DimFillBrush,
    WpfMedia.SolidColorBrush BorderBrush);

internal static class LabPalette
{
    // Core dark slate surfaces with subtle translucent glow accents
    public static readonly WpfMedia.Color BackgroundColor = FromHex("#141A21");
    public static readonly WpfMedia.Color PanelColor = FromHex("#182029");
    public static readonly WpfMedia.Color CardColor = FromHex("#1C242E");
    public static readonly WpfMedia.Color InsetColor = FromHex("#141A21");
    public static readonly WpfMedia.Color BorderColor = FromHex("#2D3846");
    public static readonly WpfMedia.Color BorderStrongColor = FromHex("#3B495B");

    public static readonly WpfMedia.SolidColorBrush BackgroundBrush = FreezeBrush(BackgroundColor);
    public static readonly WpfMedia.SolidColorBrush PanelBrush = FreezeBrush(PanelColor);
    public static readonly WpfMedia.SolidColorBrush CardBrush = FreezeBrush(CardColor);
    public static readonly WpfMedia.SolidColorBrush InsetBrush = FreezeBrush(InsetColor);
    public static readonly WpfMedia.SolidColorBrush BorderBrush = FreezeBrush(BorderColor);
    public static readonly WpfMedia.SolidColorBrush BorderStrongBrush = FreezeBrush(BorderStrongColor);

    // Typography & semantic accents
    public static readonly WpfMedia.SolidColorBrush TextPrimaryBrush = FreezeBrush("#DCE4EE");
    public static readonly WpfMedia.SolidColorBrush TextSecondaryBrush = FreezeBrush("#9AA7B8");
    public static readonly WpfMedia.SolidColorBrush TextMutedBrush = FreezeBrush("#6F7E91");
    public static readonly WpfMedia.SolidColorBrush AccentCyanBrush = FreezeBrush("#4CB8E8");
    public static readonly WpfMedia.SolidColorBrush AccentTealBrush = FreezeBrush("#3AC7B8");
    public static readonly WpfMedia.SolidColorBrush SuccessBrush = FreezeBrush("#2AB68A");
    public static readonly WpfMedia.SolidColorBrush SuccessBgBrush = FreezeBrush(WpfMedia.Color.FromArgb(64, 42, 182, 138));
    public static readonly WpfMedia.SolidColorBrush WarningBrush = FreezeBrush("#D8A03F");
    public static readonly WpfMedia.SolidColorBrush WarningBgBrush = FreezeBrush(WpfMedia.Color.FromArgb(64, 216, 160, 63));
    public static readonly WpfMedia.SolidColorBrush DangerBrush = FreezeBrush("#D95C76");
    public static readonly WpfMedia.SolidColorBrush DangerBgBrush = FreezeBrush(WpfMedia.Color.FromArgb(64, 217, 92, 118));
    public static readonly WpfMedia.SolidColorBrush VioletBrush = FreezeBrush("#B38AE8");
    public static readonly WpfMedia.SolidColorBrush EmptyCellFillBrush = FreezeBrush("#141A21");
    public static readonly WpfMedia.SolidColorBrush EmptyCellBorderBrush = FreezeBrush("#2D3846");
    public static readonly WpfMedia.SolidColorBrush BarTrackBrush = FreezeBrush("#242E3A");

    // Translucent glow fills for role badges
    public static readonly WpfMedia.SolidColorBrush RoleCatalyticBgBrush = FreezeBrush(WpfMedia.Color.FromArgb(42, 232, 198, 76));
    public static readonly WpfMedia.SolidColorBrush RoleMembraneBgBrush = FreezeBrush(WpfMedia.Color.FromArgb(42, 76, 184, 232));
    public static readonly WpfMedia.SolidColorBrush RoleReplicationBgBrush = FreezeBrush(WpfMedia.Color.FromArgb(42, 179, 138, 232));
    public static readonly WpfMedia.SolidColorBrush RoleActiveTransportBgBrush = FreezeBrush(WpfMedia.Color.FromArgb(42, 224, 146, 86));

    public static readonly WpfMedia.FontFamily MonoFont = new("Cascadia Mono, Consolas, Courier New");
    public static readonly WpfMedia.FontFamily UiFont = new("Microsoft JhengHei UI, Segoe UI");

    public static readonly FunctionalMoleculeKind[] OrderedMoleculeKinds =
    [
        FunctionalMoleculeKind.AmphiphilicBarrier,
        FunctionalMoleculeKind.CatalyticResidue,
        FunctionalMoleculeKind.EnergyCarrier,
        FunctionalMoleculeKind.TemplateMonomer,
        FunctionalMoleculeKind.RedoxMediator,
        FunctionalMoleculeKind.AllostericLigand,
        FunctionalMoleculeKind.TransmembraneCarrier,
        FunctionalMoleculeKind.HydrolyticCleaver,
        FunctionalMoleculeKind.DamagedMolecule,
        FunctionalMoleculeKind.SpentEnergyCarrier
    ];

    private static readonly MoleculeVisualSpec NoneSpec = CreateSpec(
        FunctionalMoleculeKind.None, "·", "空位", "#4A586B");

    private static readonly MoleculeVisualSpec[] SpecsByIndex = BuildSpecs();

    public static MoleculeVisualSpec GetMolecule(FunctionalMoleculeKind kind)
    {
        int idx = (int)kind;
        if (idx is >= 1 and <= 10)
        {
            return SpecsByIndex[idx];
        }

        return NoneSpec;
    }

    public static string GetInflowPatternLabel(InflowPattern pattern) => pattern switch
    {
        InflowPattern.Uniform => "均勻流入",
        InflowPattern.ThermalPlume => "熱柱對流",
        InflowPattern.PerimeterFlux => "邊界通量",
        InflowPattern.PulseBurst => "脈衝爆發",
        InflowPattern.CircadianWave => "晝夜波動",
        _ => pattern.ToString()
    };

    public static string GetPatternModeLabel(PatternMode mode) => mode switch
    {
        PatternMode.SymmetricRing => "對稱環",
        PatternMode.RadialCluster => "輻射簇",
        PatternMode.AlternatingLattice => "交錯晶格",
        PatternMode.PolarGradient => "極性梯度",
        PatternMode.ChainMotif => "鏈式基序",
        PatternMode.IrregularPatch => "不規則斑塊",
        _ => mode.ToString()
    };

    public static (string Label, WpfMedia.SolidColorBrush Brush) GetCouplingModeStyle(CouplingMode mode) => mode switch
    {
        CouplingMode.StructuralSeal => ("結構封閉", FreezeBrush("#4CB8E8")),
        CouplingMode.ActiveSite => ("活性催化位", FreezeBrush("#E8C64C")),
        CouplingMode.EnergyTransfer => ("能量傳遞", FreezeBrush("#E09256")),
        CouplingMode.TemplatePairing => ("模板配對", FreezeBrush("#B38AE8")),
        CouplingMode.RedoxCouple => ("氧化還原偶聯", FreezeBrush("#2AB68A")),
        CouplingMode.RegulatoryGate => ("異位門控", FreezeBrush("#95C954")),
        CouplingMode.CleavageStress => ("斷鍵應力", FreezeBrush("#D95C76")),
        _ => ("無偶聯", TextMutedBrush)
    };

    public static (string Label, WpfMedia.SolidColorBrush Foreground, WpfMedia.SolidColorBrush Background) GetEventStyle(string eventKind)
    {
        return eventKind switch
        {
            "Division" => ("分裂", FreezeBrush("#48C79C"), FreezeBrush(WpfMedia.Color.FromArgb(52, 42, 182, 138))),
            "Speciation" => ("種化", FreezeBrush("#B38AE8"), FreezeBrush(WpfMedia.Color.FromArgb(52, 179, 138, 232))),
            "Lysis" => ("裂解", FreezeBrush("#DF6F86"), FreezeBrush(WpfMedia.Color.FromArgb(52, 217, 92, 118))),
            "Cleavage" => ("斷鍵", FreezeBrush("#E09256"), FreezeBrush(WpfMedia.Color.FromArgb(52, 224, 146, 86))),
            "SporeRegeneration" => ("孢子再生", FreezeBrush("#4CB8E8"), FreezeBrush(WpfMedia.Color.FromArgb(52, 76, 184, 232))),
            "Mutation" => ("突變", FreezeBrush("#E8C64C"), FreezeBrush(WpfMedia.Color.FromArgb(52, 232, 198, 76))),
            "OrganGain" => ("大分子擴增", FreezeBrush("#3AC7B8"), FreezeBrush(WpfMedia.Color.FromArgb(52, 58, 199, 184))),
            _ => (string.IsNullOrWhiteSpace(eventKind) ? "事件" : eventKind, TextSecondaryBrush, CardBrush)
        };
    }

    public static WpfMedia.Color HsvToColor(double hueDegrees, double saturation, double value, byte alpha = 255)
    {
        double h = ((hueDegrees % 360.0) + 360.0) % 360.0;
        double s = Math.Clamp(saturation, 0.0, 1.0);
        double v = Math.Clamp(value, 0.0, 1.0);

        double c = v * s;
        double x = c * (1.0 - Math.Abs(((h / 60.0) % 2.0) - 1.0));
        double m = v - c;

        double r1;
        double g1;
        double b1;

        if (h < 60.0) { (r1, g1, b1) = (c, x, 0); }
        else if (h < 120.0) { (r1, g1, b1) = (x, c, 0); }
        else if (h < 180.0) { (r1, g1, b1) = (0, c, x); }
        else if (h < 240.0) { (r1, g1, b1) = (0, x, c); }
        else if (h < 300.0) { (r1, g1, b1) = (x, 0, c); }
        else { (r1, g1, b1) = (c, 0, x); }

        return WpfMedia.Color.FromArgb(
            alpha,
            (byte)Math.Clamp(Math.Round((r1 + m) * 255.0), 0, 255),
            (byte)Math.Clamp(Math.Round((g1 + m) * 255.0), 0, 255),
            (byte)Math.Clamp(Math.Round((b1 + m) * 255.0), 0, 255));
    }

    public static WpfMedia.SolidColorBrush CreateFrozenBrush(WpfMedia.Color color) => FreezeBrush(color);

    private static MoleculeVisualSpec[] BuildSpecs()
    {
        var specs = new MoleculeVisualSpec[11];
        specs[0] = NoneSpec;
        specs[(int)FunctionalMoleculeKind.AmphiphilicBarrier] =
            CreateSpec(FunctionalMoleculeKind.AmphiphilicBarrier, "AB", "雙親隔室脂類", "#4CB8E8");
        specs[(int)FunctionalMoleculeKind.CatalyticResidue] =
            CreateSpec(FunctionalMoleculeKind.CatalyticResidue, "CR", "催化活性殘基", "#E8C64C");
        specs[(int)FunctionalMoleculeKind.EnergyCarrier] =
            CreateSpec(FunctionalMoleculeKind.EnergyCarrier, "EC", "高能鍵載體", "#E09256");
        specs[(int)FunctionalMoleculeKind.TemplateMonomer] =
            CreateSpec(FunctionalMoleculeKind.TemplateMonomer, "TM", "互補模板單體", "#B38AE8");
        specs[(int)FunctionalMoleculeKind.RedoxMediator] =
            CreateSpec(FunctionalMoleculeKind.RedoxMediator, "RM", "氧化還原載體", "#2AB68A");
        specs[(int)FunctionalMoleculeKind.AllostericLigand] =
            CreateSpec(FunctionalMoleculeKind.AllostericLigand, "AL", "異位調節分子", "#95C954");
        specs[(int)FunctionalMoleculeKind.TransmembraneCarrier] =
            CreateSpec(FunctionalMoleculeKind.TransmembraneCarrier, "TC", "跨膜運輸載體", "#7282E8");
        specs[(int)FunctionalMoleculeKind.HydrolyticCleaver] =
            CreateSpec(FunctionalMoleculeKind.HydrolyticCleaver, "HC", "水解斷鍵基團", "#D95C76");
        specs[(int)FunctionalMoleculeKind.DamagedMolecule] =
            CreateSpec(FunctionalMoleculeKind.DamagedMolecule, "DM", "受損分子", "#8A7A70");
        specs[(int)FunctionalMoleculeKind.SpentEnergyCarrier] =
            CreateSpec(FunctionalMoleculeKind.SpentEnergyCarrier, "SEC", "失活能量", "#A87E45");
        return specs;
    }

    private static MoleculeVisualSpec CreateSpec(
        FunctionalMoleculeKind kind,
        string symbol,
        string chineseName,
        string hex)
    {
        var color = FromHex(hex);
        var bright = FreezeBrush(color);
        var bgR = (byte)Math.Clamp(Math.Round((BackgroundColor.R * 0.78) + (color.R * 0.22)), 0, 255);
        var bgG = (byte)Math.Clamp(Math.Round((BackgroundColor.G * 0.78) + (color.G * 0.22)), 0, 255);
        var bgB = (byte)Math.Clamp(Math.Round((BackgroundColor.B * 0.78) + (color.B * 0.22)), 0, 255);
        var dim = FreezeBrush(WpfMedia.Color.FromRgb(bgR, bgG, bgB));
        var border = FreezeBrush(WpfMedia.Color.FromArgb(175, color.R, color.G, color.B));
        return new MoleculeVisualSpec(kind, symbol, chineseName, hex, color, bright, dim, border);
    }

    private static WpfMedia.SolidColorBrush FreezeBrush(string hex) => FreezeBrush(FromHex(hex));

    private static WpfMedia.SolidColorBrush FreezeBrush(WpfMedia.Color color)
    {
        var brush = new WpfMedia.SolidColorBrush(color);
        brush.Freeze();
        return brush;
    }

    private static WpfMedia.Color FromHex(string hex) =>
        (WpfMedia.Color)WpfMedia.ColorConverter.ConvertFromString(hex);
}
