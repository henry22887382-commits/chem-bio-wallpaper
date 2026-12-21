using ChemBio.Core.Contracts;
using WpfMedia = System.Windows.Media;

namespace ChemBio.Wallpaper.Lab;

internal sealed class InflowBarRow
{
    public required FunctionalMoleculeKind Kind { get; init; }
    public required string Symbol { get; init; }
    public required string DisplayName { get; init; }
    public required string HexColor { get; init; }
    public required WpfMedia.SolidColorBrush ColorBrush { get; init; }
    public required System.Windows.Controls.Border FillBar { get; init; }
    public required System.Windows.Controls.TextBlock ValueText { get; init; }
    public required System.Windows.Controls.Grid BarHost { get; init; }
}

internal sealed class PoolChipRefs
{
    public required FunctionalMoleculeKind Kind { get; init; }
    public required System.Windows.Controls.TextBlock CountText { get; init; }
}

internal sealed class WorldBreakdownRow
{
    public required FunctionalMoleculeKind Kind { get; init; }
    public required System.Windows.Controls.Border Segment { get; init; }
    public required System.Windows.Controls.TextBlock ValueText { get; init; }
}

internal sealed record OrganismListItem(
    string OrganismId,
    string SpeciesId,
    string SpeciesName,
    int Generation,
    int GridX,
    int GridY,
    double EnergyReserve,
    double BoundaryIntegrity,
    int MacromoleculeCount,
    WpfMedia.SolidColorBrush SwatchBrush,
    bool IsSelected);

internal sealed record EventLogItem(
    long Tick,
    string TickText,
    string EventKind,
    string BadgeText,
    WpfMedia.SolidColorBrush BadgeForeground,
    WpfMedia.SolidColorBrush BadgeBackground,
    string SpeciesId,
    string Summary);
