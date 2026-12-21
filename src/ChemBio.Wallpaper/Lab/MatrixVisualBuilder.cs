using System.Windows;
using ChemBio.Core.Contracts;
using WpfControls = System.Windows.Controls;
using WpfMedia = System.Windows.Media;
using WpfShapes = System.Windows.Shapes;

namespace ChemBio.Wallpaper.Lab;

internal static class MatrixVisualBuilder
{
    private const double CellSize = 40.0;
    private const double CellGap = 8.0;
    private const double MatrixPadding = 8.0;

    /// <summary>
    /// Builds an n x m color-block macromolecule matrix on a WPF Canvas, including
    /// adjacency coupling bonds and detailed hover tooltips derived from IChemistryRules.
    /// </summary>
    public static WpfControls.Canvas BuildMatrixCanvas(MacromoleculeMatrix matrix, IChemistryRules? chemistry)
    {
        int rows = matrix.Rows;
        int cols = matrix.Columns;
        double width = (MatrixPadding * 2.0) + (cols * CellSize) + ((cols - 1) * CellGap);
        double height = (MatrixPadding * 2.0) + (rows * CellSize) + ((rows - 1) * CellGap);

        var canvas = new WpfControls.Canvas
        {
            Width = width,
            Height = height,
            Background = LabPalette.InsetBrush,
            SnapsToDevicePixels = true
        };

        var outerFrame = new WpfShapes.Rectangle
        {
            Width = width,
            Height = height,
            RadiusX = 6,
            RadiusY = 6,
            Stroke = LabPalette.BorderBrush,
            StrokeThickness = 1,
            Fill = LabPalette.InsetBrush
        };
        canvas.Children.Add(outerFrame);

        // Draw adjacent coupling connectors first so tiles sit cleanly on top.
        for (int r = 0; r < rows; r++)
        {
            for (int c = 0; c < cols; c++)
            {
                var current = matrix.GetCell(r, c);
                if (current == FunctionalMoleculeKind.None)
                {
                    continue;
                }

                double x1 = MatrixPadding + (c * (CellSize + CellGap)) + (CellSize * 0.5);
                double y1 = MatrixPadding + (r * (CellSize + CellGap)) + (CellSize * 0.5);

                if (c + 1 < cols)
                {
                    var right = matrix.GetCell(r, c + 1);
                    if (right != FunctionalMoleculeKind.None)
                    {
                        double x2 = MatrixPadding + ((c + 1) * (CellSize + CellGap)) + (CellSize * 0.5);
                        AddBondConnector(canvas, x1, y1, x2, y1, current, right, chemistry);
                    }
                }

                if (r + 1 < rows)
                {
                    var down = matrix.GetCell(r + 1, c);
                    if (down != FunctionalMoleculeKind.None)
                    {
                        double y2 = MatrixPadding + ((r + 1) * (CellSize + CellGap)) + (CellSize * 0.5);
                        AddBondConnector(canvas, x1, y1, x1, y2, current, down, chemistry);
                    }
                }
            }
        }

        // Draw each n x m molecule tile.
        for (int r = 0; r < rows; r++)
        {
            for (int c = 0; c < cols; c++)
            {
                var kind = matrix.GetCell(r, c);
                var spec = LabPalette.GetMolecule(kind);
                bool isEmpty = kind == FunctionalMoleculeKind.None;

                double left = MatrixPadding + (c * (CellSize + CellGap));
                double top = MatrixPadding + (r * (CellSize + CellGap));

                var tile = new WpfControls.Border
                {
                    Width = CellSize,
                    Height = CellSize,
                    CornerRadius = new CornerRadius(5),
                    Background = isEmpty ? LabPalette.EmptyCellFillBrush : spec.DimFillBrush,
                    BorderBrush = isEmpty ? LabPalette.EmptyCellBorderBrush : spec.BorderBrush,
                    BorderThickness = new Thickness(isEmpty ? 1 : 1.5),
                    ToolTip = BuildCellTooltip(r, c, kind, spec, chemistry)
                };

                var stack = new WpfControls.StackPanel
                {
                    HorizontalAlignment = System.Windows.HorizontalAlignment.Center,
                    VerticalAlignment = System.Windows.VerticalAlignment.Center
                };

                stack.Children.Add(new WpfControls.TextBlock
                {
                    Text = spec.Symbol,
                    FontFamily = LabPalette.MonoFont,
                    FontSize = isEmpty ? 12 : 11,
                    FontWeight = isEmpty ? FontWeights.Normal : FontWeights.Bold,
                    Foreground = isEmpty ? LabPalette.TextMutedBrush : spec.Brush,
                    HorizontalAlignment = System.Windows.HorizontalAlignment.Center
                });

                if (!isEmpty)
                {
                    stack.Children.Add(new WpfControls.TextBlock
                    {
                        Text = spec.HexColor,
                        FontFamily = LabPalette.MonoFont,
                        FontSize = 6.5,
                        Foreground = LabPalette.TextSecondaryBrush,
                        HorizontalAlignment = System.Windows.HorizontalAlignment.Center,
                        Margin = new Thickness(0, 0, 0, 0),
                        Opacity = 0.88
                    });
                }

                tile.Child = stack;

                // Small luminous swatch dot in top-right corner for occupied cells.
                WpfControls.Canvas.SetLeft(tile, left);
                WpfControls.Canvas.SetTop(tile, top);
                canvas.Children.Add(tile);

                if (!isEmpty)
                {
                    var dot = new WpfShapes.Ellipse
                    {
                        Width = 5,
                        Height = 5,
                        Fill = spec.Brush,
                        IsHitTestVisible = false
                    };
                    WpfControls.Canvas.SetLeft(dot, left + CellSize - 7.5);
                    WpfControls.Canvas.SetTop(dot, top + 3);
                    canvas.Children.Add(dot);
                }
            }
        }

        return canvas;
    }

    /// <summary>
    /// Builds an enzyme reaction coupling flow diagram showing sequential handoffs
    /// between matrices in an organ (or intra-matrix feedback if there is only one matrix).
    /// </summary>
    public static WpfControls.Canvas BuildCouplingDiagram(
        IReadOnlyList<MacromoleculeMatrix> matrices,
        IReadOnlyList<MacromoleculeProfile?> profiles,
        double couplingScore)
    {
        int count = matrices.Count;
        if (count == 0)
        {
            return new WpfControls.Canvas { Height = 0 };
        }

        const double nodeW = 78.0;
        const double nodeH = 44.0;
        const double gapW = 54.0;
        const double padX = 12.0;
        const double padY = 12.0;

        bool singleMatrixLoop = count == 1;
        double totalW = (padX * 2.0) + (count * nodeW) + (Math.Max(0, count - 1) * gapW) + (singleMatrixLoop ? 96.0 : 0.0);
        double totalH = (padY * 2.0) + nodeH + (singleMatrixLoop ? 12.0 : 10.0);

        var canvas = new WpfControls.Canvas
        {
            Width = totalW,
            Height = totalH,
            Background = LabPalette.InsetBrush,
            SnapsToDevicePixels = true
        };

        double nodeTop = padY + 4.0;

        for (int i = 0; i < count; i++)
        {
            var matrix = matrices[i];
            var profile = i < profiles.Count ? profiles[i] : null;
            double nodeLeft = padX + (i * (nodeW + gapW));

            var accent = profile is not null
                ? LabPalette.CreateFrozenBrush(LabPalette.HsvToColor(profile.VisualMotif.PrimaryHue, 0.72, 0.90))
                : LabPalette.AccentCyanBrush;

            var node = new WpfControls.Border
            {
                Width = nodeW,
                Height = nodeH,
                CornerRadius = new CornerRadius(5),
                Background = LabPalette.CardBrush,
                BorderBrush = accent,
                BorderThickness = new Thickness(1.25),
                ToolTip = profile is null
                    ? $"M{i + 1} · {matrix.Rows}×{matrix.Columns}"
                    : $"M{i + 1} · {matrix.Rows}×{matrix.Columns}\n穩定度: {profile.Stability:F2}\n通透度: {profile.Permeability:F2}\n反應數: {profile.Reactions.Count}"
            };

            var content = new WpfControls.StackPanel
            {
                VerticalAlignment = System.Windows.VerticalAlignment.Center,
                Margin = new Thickness(6, 2, 6, 2)
            };

            var topLine = new WpfControls.DockPanel();
            topLine.Children.Add(new WpfControls.TextBlock
            {
                Text = $"M{i + 1}",
                FontFamily = LabPalette.MonoFont,
                FontSize = 10.5,
                FontWeight = FontWeights.Bold,
                Foreground = accent
            });
            topLine.Children.Add(new WpfControls.TextBlock
            {
                Text = $"{matrix.Rows}×{matrix.Columns}",
                FontFamily = LabPalette.MonoFont,
                FontSize = 9.5,
                Foreground = LabPalette.TextMutedBrush,
                HorizontalAlignment = System.Windows.HorizontalAlignment.Right
            });
            content.Children.Add(topLine);

            string statsLine = profile is not null
                ? $"S:{profile.Stability:F2} P:{profile.Permeability:F2}"
                : "待評估";
            content.Children.Add(new WpfControls.TextBlock
            {
                Text = statsLine,
                FontFamily = LabPalette.MonoFont,
                FontSize = 8.5,
                Foreground = LabPalette.TextSecondaryBrush,
                Margin = new Thickness(0, 2, 0, 0)
            });

            node.Child = content;
            WpfControls.Canvas.SetLeft(node, nodeLeft);
            WpfControls.Canvas.SetTop(node, nodeTop);
            canvas.Children.Add(node);

            // Sequential edge from M_i -> M_{i+1}
            if (i + 1 < count)
            {
                var nextProfile = (i + 1) < profiles.Count ? profiles[i + 1] : null;
                var handoffs = FindHandoffMolecules(profile, nextProfile);

                double sx = nodeLeft + nodeW + 2.0;
                double ex = nodeLeft + nodeW + gapW - 3.0;
                double midY = nodeTop + (nodeH * 0.5);

                bool hasNet = handoffs.Any(h => h.IsNetProduct);
                var edgeBrush = handoffs.Count == 0
                    ? LabPalette.TextMutedBrush
                    : hasNet
                        ? LabPalette.GetMolecule(handoffs[0].Kind).Brush
                        : LabPalette.AccentTealBrush;

                var line = new WpfShapes.Line
                {
                    X1 = sx,
                    Y1 = midY,
                    X2 = ex - 5.0,
                    Y2 = midY,
                    Stroke = edgeBrush,
                    StrokeThickness = handoffs.Count == 0 ? 1.0 : hasNet ? 2.0 : 1.4
                };
                if (!hasNet)
                {
                    line.StrokeDashArray = new WpfMedia.DoubleCollection { 3, 2 };
                }

                canvas.Children.Add(line);

                // Arrowhead
                var arrow = new WpfShapes.Polygon
                {
                    Fill = edgeBrush,
                    Points =
                    [
                        new System.Windows.Point(ex, midY),
                        new System.Windows.Point(ex - 6.0, midY - 4.0),
                        new System.Windows.Point(ex - 6.0, midY + 4.0)
                    ]
                };
                canvas.Children.Add(arrow);

                // Intermediate molecule label chip
                string labelText = handoffs.Count == 0
                    ? "弱偶聯"
                    : string.Join("·", handoffs.Take(3).Select(h => LabPalette.GetMolecule(h.Kind).Symbol));

                var label = new WpfControls.Border
                {
                    Background = LabPalette.PanelBrush,
                    BorderBrush = edgeBrush,
                    BorderThickness = new Thickness(0.8),
                    CornerRadius = new CornerRadius(3),
                    Padding = new Thickness(3, 0, 3, 0),
                    Child = new WpfControls.TextBlock
                    {
                        Text = labelText,
                        FontFamily = LabPalette.MonoFont,
                        FontSize = 8.5,
                        Foreground = edgeBrush
                    },
                    ToolTip = handoffs.Count == 0
                        ? "相鄰矩陣間無顯著中間體傳遞"
                        : "偶聯傳遞分子：\n" + string.Join("\n", handoffs.Select(h =>
                            $"• {LabPalette.GetMolecule(h.Kind).Symbol} {LabPalette.GetMolecule(h.Kind).ChineseName} · {(h.IsNetProduct ? "淨產物" : "輔因子循環")}"))
                };

                label.Measure(new System.Windows.Size(double.PositiveInfinity, double.PositiveInfinity));
                double labelW = label.DesiredSize.Width;
                WpfControls.Canvas.SetLeft(label, ((sx + ex) * 0.5) - (labelW * 0.5));
                WpfControls.Canvas.SetTop(label, midY - 19.0);
                canvas.Children.Add(label);
            }
        }

        // If single matrix, render intra-matrix feedback arc
        if (singleMatrixLoop)
        {
            var singleProfile = profiles.Count > 0 ? profiles[0] : null;
            var loopHandoffs = FindIntraHandoffMolecules(singleProfile);
            double startX = padX + nodeW;
            double midY = nodeTop + (nodeH * 0.5);
            var loopBrush = loopHandoffs.Count > 0
                ? LabPalette.GetMolecule(loopHandoffs[0].Kind).Brush
                : couplingScore >= 0.3 ? LabPalette.AccentTealBrush : LabPalette.TextMutedBrush;

            var pathFigure = new WpfMedia.PathFigure
            {
                StartPoint = new System.Windows.Point(startX + 1.0, midY - 10.0)
            };
            pathFigure.Segments.Add(new WpfMedia.BezierSegment(
                new System.Windows.Point(startX + 34.0, midY - 22.0),
                new System.Windows.Point(startX + 34.0, midY + 22.0),
                new System.Windows.Point(startX + 7.0, midY + 10.0),
                true));

            var pathGeo = new WpfMedia.PathGeometry();
            pathGeo.Figures.Add(pathFigure);

            var path = new WpfShapes.Path
            {
                Data = pathGeo,
                Stroke = loopBrush,
                StrokeThickness = loopHandoffs.Count > 0 ? 1.8 : 1.1,
                StrokeDashArray = loopHandoffs.Any(h => h.IsNetProduct)
                    ? null
                    : new WpfMedia.DoubleCollection { 3, 2 }
            };
            canvas.Children.Add(path);

            var head = new WpfShapes.Polygon
            {
                Fill = loopBrush,
                Points =
                [
                    new System.Windows.Point(startX + 1.0, midY + 10.0),
                    new System.Windows.Point(startX + 8.0, midY + 6.5),
                    new System.Windows.Point(startX + 7.5, midY + 14.0)
                ]
            };
            canvas.Children.Add(head);

            string loopText = loopHandoffs.Count > 0
                ? "自循環 " + string.Join("·", loopHandoffs.Take(2).Select(h => LabPalette.GetMolecule(h.Kind).Symbol))
                : "單矩陣";
            var loopLabel = new WpfControls.TextBlock
            {
                Text = loopText,
                FontFamily = LabPalette.MonoFont,
                FontSize = 8.5,
                Foreground = loopBrush
            };
            WpfControls.Canvas.SetLeft(loopLabel, startX + 30.0);
            WpfControls.Canvas.SetTop(loopLabel, midY - 6.0);
            canvas.Children.Add(loopLabel);
        }

        return canvas;
    }

    public static UIElement BuildReactionRow(ReactionEquation reaction)
    {
        var row = new WpfControls.Grid { Margin = new Thickness(0, 2, 0, 2) };
        row.ColumnDefinitions.Add(new WpfControls.ColumnDefinition { Width = new GridLength(1, GridUnitType.Star) });
        row.ColumnDefinitions.Add(new WpfControls.ColumnDefinition { Width = GridLength.Auto });

        var eqPanel = new WpfControls.WrapPanel
        {
            Orientation = System.Windows.Controls.Orientation.Horizontal,
            VerticalAlignment = System.Windows.VerticalAlignment.Center
        };

        AppendPoolFormula(eqPanel, reaction.Inputs);

        eqPanel.Children.Add(new WpfControls.TextBlock
        {
            Text = " ⟶ ",
            FontFamily = LabPalette.MonoFont,
            FontSize = 10.5,
            FontWeight = FontWeights.Bold,
            Foreground = LabPalette.AccentCyanBrush,
            VerticalAlignment = System.Windows.VerticalAlignment.Center
        });

        AppendPoolFormula(eqPanel, reaction.Outputs);

        WpfControls.Grid.SetColumn(eqPanel, 0);
        row.Children.Add(eqPanel);

        // Thermodynamics & kinetics badges
        var metrics = new WpfControls.StackPanel
        {
            Orientation = System.Windows.Controls.Orientation.Horizontal,
            VerticalAlignment = System.Windows.VerticalAlignment.Center,
            Margin = new Thickness(8, 0, 0, 0)
        };

        bool positiveEnergy = reaction.EnergyDelta >= 0.0;
        metrics.Children.Add(new WpfControls.TextBlock
        {
            Text = $"ΔE {(positiveEnergy ? "+" : "")}{reaction.EnergyDelta:F2}",
            FontFamily = LabPalette.MonoFont,
            FontSize = 9.5,
            Foreground = positiveEnergy ? LabPalette.SuccessBrush : LabPalette.DangerBrush,
            Margin = new Thickness(0, 0, 6, 0)
        });

        metrics.Children.Add(new WpfControls.TextBlock
        {
            Text = $"k={reaction.BaseRate:F2}",
            FontFamily = LabPalette.MonoFont,
            FontSize = 9.5,
            Foreground = LabPalette.TextSecondaryBrush,
            Margin = new Thickness(0, 0, 6, 0)
        });

        metrics.Children.Add(new WpfControls.TextBlock
        {
            Text = $"Ea={reaction.ActivationThreshold:F2}",
            FontFamily = LabPalette.MonoFont,
            FontSize = 9.5,
            Foreground = LabPalette.TextMutedBrush
        });

        WpfControls.Grid.SetColumn(metrics, 1);
        row.Children.Add(metrics);

        var border = new WpfControls.Border
        {
            Background = LabPalette.InsetBrush,
            BorderBrush = LabPalette.BorderBrush,
            BorderThickness = new Thickness(0.8),
            CornerRadius = new CornerRadius(4),
            Padding = new Thickness(6, 3, 6, 3),
            Margin = new Thickness(0, 1.5, 0, 1.5),
            Child = row
        };

        return border;
    }

    private static void AppendPoolFormula(WpfControls.WrapPanel target, MoleculePool pool)
    {
        bool first = true;
        foreach (var kind in LabPalette.OrderedMoleculeKinds)
        {
            int count = pool.GetCount(kind);
            if (count <= 0)
            {
                continue;
            }

            if (!first)
            {
                target.Children.Add(new WpfControls.TextBlock
                {
                    Text = " + ",
                    FontFamily = LabPalette.MonoFont,
                    FontSize = 10,
                    Foreground = LabPalette.TextMutedBrush,
                    VerticalAlignment = System.Windows.VerticalAlignment.Center
                });
            }

            first = false;
            var spec = LabPalette.GetMolecule(kind);
            var chip = new WpfControls.Border
            {
                Background = spec.DimFillBrush,
                BorderBrush = spec.BorderBrush,
                BorderThickness = new Thickness(0.8),
                CornerRadius = new CornerRadius(3),
                Padding = new Thickness(4, 0.5, 4, 0.5),
                Child = new WpfControls.TextBlock
                {
                    Text = count > 1 ? $"{count}{spec.Symbol}" : spec.Symbol,
                    FontFamily = LabPalette.MonoFont,
                    FontSize = 9.5,
                    FontWeight = FontWeights.SemiBold,
                    Foreground = spec.Brush
                },
                ToolTip = $"{count} × {spec.Symbol} {spec.ChineseName}"
            };
            target.Children.Add(chip);
        }

        if (first)
        {
            target.Children.Add(new WpfControls.TextBlock
            {
                Text = "∅",
                FontFamily = LabPalette.MonoFont,
                FontSize = 10,
                Foreground = LabPalette.TextMutedBrush
            });
        }
    }

    private static void AddBondConnector(
        WpfControls.Canvas canvas,
        double x1,
        double y1,
        double x2,
        double y2,
        FunctionalMoleculeKind a,
        FunctionalMoleculeKind b,
        IChemistryRules? chemistry)
    {
        CouplingMode mode = CouplingMode.None;
        double affinity = 0.0;
        double strength = 0.0;
        double lowering = 0.0;

        if (chemistry is not null)
        {
            var inter = chemistry.GetInteraction(a, b);
            mode = inter.CouplingMode;
            affinity = inter.BondAffinity;
            strength = inter.CouplingStrength;
            lowering = inter.ActivationLowering;
        }

        var (modeLabel, modeBrush) = LabPalette.GetCouplingModeStyle(mode);
        double thickness = 1.2 + (Math.Clamp(strength, 0.0, 1.0) * 2.3);

        var line = new WpfShapes.Line
        {
            X1 = x1,
            Y1 = y1,
            X2 = x2,
            Y2 = y2,
            Stroke = modeBrush,
            StrokeThickness = thickness,
            Opacity = 0.48 + (Math.Clamp(affinity, 0.0, 1.0) * 0.44),
            ToolTip = $"{LabPalette.GetMolecule(a).Symbol} ↔ {LabPalette.GetMolecule(b).Symbol}\n" +
                      $"模式: {modeLabel}\n" +
                      $"親和力: {affinity:F2} | 偶聯強度: {strength:F2} | 活化能下降: {lowering:F2}"
        };

        if (mode == CouplingMode.CleavageStress)
        {
            line.StrokeDashArray = new WpfMedia.DoubleCollection { 2, 1.5 };
        }

        canvas.Children.Add(line);
    }

    private static string BuildCellTooltip(
        int row,
        int col,
        FunctionalMoleculeKind kind,
        MoleculeVisualSpec spec,
        IChemistryRules? chemistry)
    {
        if (kind == FunctionalMoleculeKind.None)
        {
            return $"[{row}, {col}] 空位";
        }

        if (chemistry is not null && chemistry.MoleculeDefinitions.TryGetValue(kind, out var def))
        {
            return $"[{row}, {col}] {spec.Symbol} · {spec.ChineseName}\n" +
                   $"色碼: {spec.HexColor}\n" +
                   $"極性: {def.Polarity:+0.00;-0.00;0.00} | 電荷偏置: {def.ChargeBias:+0.00;-0.00;0.00}\n" +
                   $"鍵價: {def.BondValence} | 基礎能量: {def.BaseEnergyContent:F2} | 降解敏感度: {def.DegradationSensitivity:F2}";
        }

        return $"[{row}, {col}] {spec.Symbol} · {spec.ChineseName}\n色碼: {spec.HexColor}";
    }

    private static List<(FunctionalMoleculeKind Kind, bool IsNetProduct)> FindHandoffMolecules(
        MacromoleculeProfile? upstream,
        MacromoleculeProfile? downstream)
    {
        var results = new List<(FunctionalMoleculeKind Kind, bool IsNetProduct)>();
        if (upstream is null || downstream is null)
        {
            return results;
        }

        foreach (var kind in LabPalette.OrderedMoleculeKinds)
        {
            bool hasNet = false;
            bool hasAny = false;

            for (int u = 0; u < upstream.Reactions.Count; u++)
            {
                var outRx = upstream.Reactions[u];
                int outCount = outRx.Outputs.GetCount(kind);
                if (outCount <= 0)
                {
                    continue;
                }

                for (int d = 0; d < downstream.Reactions.Count; d++)
                {
                    if (downstream.Reactions[d].Inputs.GetCount(kind) > 0)
                    {
                        hasAny = true;
                        if (outCount > outRx.Inputs.GetCount(kind))
                        {
                            hasNet = true;
                        }
                    }
                }
            }

            if (hasAny)
            {
                results.Add((kind, hasNet));
            }
        }

        results.Sort(static (a, b) => b.IsNetProduct.CompareTo(a.IsNetProduct));
        return results;
    }

    private static List<(FunctionalMoleculeKind Kind, bool IsNetProduct)> FindIntraHandoffMolecules(
        MacromoleculeProfile? profile)
    {
        var results = new List<(FunctionalMoleculeKind Kind, bool IsNetProduct)>();
        if (profile is null || profile.Reactions.Count <= 1)
        {
            return results;
        }

        foreach (var kind in LabPalette.OrderedMoleculeKinds)
        {
            bool hasNet = false;
            bool hasAny = false;

            for (int i = 0; i < profile.Reactions.Count; i++)
            {
                var outRx = profile.Reactions[i];
                int outCount = outRx.Outputs.GetCount(kind);
                if (outCount <= 0)
                {
                    continue;
                }

                for (int j = 0; j < profile.Reactions.Count; j++)
                {
                    if (i == j)
                    {
                        continue;
                    }

                    if (profile.Reactions[j].Inputs.GetCount(kind) > 0)
                    {
                        hasAny = true;
                        if (outCount > outRx.Inputs.GetCount(kind))
                        {
                            hasNet = true;
                        }
                    }
                }
            }

            if (hasAny)
            {
                results.Add((kind, hasNet));
            }
        }

        results.Sort(static (a, b) => b.IsNetProduct.CompareTo(a.IsNetProduct));
        return results;
    }
}
