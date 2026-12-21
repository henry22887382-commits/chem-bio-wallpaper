using System.Runtime.CompilerServices;

namespace ChemBio.Wallpaper.Rendering;

/// <summary>
/// Zero-allocation software rasterization primitives writing directly into a BGRA32 uint span.
/// Safe under arbitrary clip bounds including 1x1 buffers.
/// </summary>
internal static class PixelCanvasPrimitives
{
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static void FillRect(Span<uint> pixels, int width, int height, int x0, int y0, int x1, int y1, uint color)
    {
        int cx0 = x0 < 0 ? 0 : x0;
        int cy0 = y0 < 0 ? 0 : y0;
        int cx1 = x1 > width ? width : x1;
        int cy1 = y1 > height ? height : y1;

        if (cx0 >= cx1 || cy0 >= cy1)
        {
            return;
        }

        int spanLen = cx1 - cx0;
        for (int y = cy0; y < cy1; y++)
        {
            pixels.Slice((y * width) + cx0, spanLen).Fill(color);
        }
    }

    public static void StrokeRect(
        Span<uint> pixels,
        int width,
        int height,
        int x0,
        int y0,
        int x1,
        int y1,
        int thickness,
        uint color)
    {
        if (thickness <= 0 || x1 <= x0 || y1 <= y0)
        {
            return;
        }

        int t = Math.Min(thickness, Math.Min((x1 - x0) + 1, (y1 - y0) + 1) / 2);
        if (t <= 0)
        {
            FillRect(pixels, width, height, x0, y0, x1, y1, color);
            return;
        }

        FillRect(pixels, width, height, x0, y0, x1, y0 + t, color);
        FillRect(pixels, width, height, x0, y1 - t, x1, y1, color);
        FillRect(pixels, width, height, x0, y0 + t, x0 + t, y1 - t, color);
        FillRect(pixels, width, height, x1 - t, y0 + t, x1, y1 - t, color);
    }

    public static void FillRectBlended(
        Span<uint> pixels,
        int width,
        int height,
        int x0,
        int y0,
        int x1,
        int y1,
        int r,
        int g,
        int b,
        int alpha256)
    {
        if (alpha256 <= 0)
        {
            return;
        }

        if (alpha256 >= 256)
        {
            FillRect(pixels, width, height, x0, y0, x1, y1, ColorPaletteMath.PackBgra(r, g, b));
            return;
        }

        int cx0 = x0 < 0 ? 0 : x0;
        int cy0 = y0 < 0 ? 0 : y0;
        int cx1 = x1 > width ? width : x1;
        int cy1 = y1 > height ? height : y1;

        if (cx0 >= cx1 || cy0 >= cy1)
        {
            return;
        }

        for (int y = cy0; y < cy1; y++)
        {
            int rowStart = y * width;
            for (int x = cx0; x < cx1; x++)
            {
                pixels[rowStart + x] = ColorPaletteMath.BlendRgbPacked(pixels[rowStart + x], r, g, b, alpha256);
            }
        }
    }

    public static void StrokeRectBlended(
        Span<uint> pixels,
        int width,
        int height,
        int x0,
        int y0,
        int x1,
        int y1,
        int thickness,
        int r,
        int g,
        int b,
        int alpha256)
    {
        if (thickness <= 0 || alpha256 <= 0 || x1 <= x0 || y1 <= y0)
        {
            return;
        }

        int t = Math.Min(thickness, Math.Min((x1 - x0) + 1, (y1 - y0) + 1) / 2);
        if (t <= 0)
        {
            FillRectBlended(pixels, width, height, x0, y0, x1, y1, r, g, b, alpha256);
            return;
        }

        FillRectBlended(pixels, width, height, x0, y0, x1, y0 + t, r, g, b, alpha256);
        FillRectBlended(pixels, width, height, x0, y1 - t, x1, y1, r, g, b, alpha256);
        FillRectBlended(pixels, width, height, x0, y0 + t, x0 + t, y1 - t, r, g, b, alpha256);
        FillRectBlended(pixels, width, height, x1 - t, y0 + t, x1, y1 - t, r, g, b, alpha256);
    }

    public static void BlendPixel(Span<uint> pixels, int width, int height, int x, int y, int r, int g, int b, int alpha256)
    {
        if ((uint)x >= (uint)width || (uint)y >= (uint)height || alpha256 <= 0)
        {
            return;
        }

        int idx = (y * width) + x;
        pixels[idx] = ColorPaletteMath.BlendRgbPacked(pixels[idx], r, g, b, alpha256);
    }

    public static void DrawLineAa(
        Span<uint> pixels,
        int width,
        int height,
        double x0,
        double y0,
        double x1,
        double y1,
        int r,
        int g,
        int b,
        int alpha256)
    {
        if (alpha256 <= 0 || !double.IsFinite(x0) || !double.IsFinite(y0) || !double.IsFinite(x1) || !double.IsFinite(y1))
        {
            return;
        }

        bool steep = Math.Abs(y1 - y0) > Math.Abs(x1 - x0);
        if (steep)
        {
            (x0, y0) = (y0, x0);
            (x1, y1) = (y1, x1);
        }

        if (x0 > x1)
        {
            (x0, x1) = (x1, x0);
            (y0, y1) = (y1, y0);
        }

        double dx = x1 - x0;
        double dy = y1 - y0;
        double gradient = dx < 0.0001 ? 1.0 : dy / dx;

        int startX = (int)Math.Floor(x0 + 0.5);
        int endX = (int)Math.Floor(x1 + 0.5);
        double interY = y0 + (gradient * (startX - x0));

        if (steep)
        {
            int minBound = Math.Max(0, startX);
            int maxBound = Math.Min(height - 1, endX);
            if (minBound > startX)
            {
                interY += gradient * (minBound - startX);
            }

            for (int y = minBound; y <= maxBound; y++)
            {
                int ix = (int)Math.Floor(interY);
                double frac = interY - ix;
                int a0 = (int)((1.0 - frac) * alpha256);
                int a1 = (int)(frac * alpha256);
                BlendPixel(pixels, width, height, ix, y, r, g, b, a0);
                BlendPixel(pixels, width, height, ix + 1, y, r, g, b, a1);
                interY += gradient;
            }
        }
        else
        {
            int minBound = Math.Max(0, startX);
            int maxBound = Math.Min(width - 1, endX);
            if (minBound > startX)
            {
                interY += gradient * (minBound - startX);
            }

            for (int x = minBound; x <= maxBound; x++)
            {
                int iy = (int)Math.Floor(interY);
                double frac = interY - iy;
                int a0 = (int)((1.0 - frac) * alpha256);
                int a1 = (int)(frac * alpha256);
                BlendPixel(pixels, width, height, x, iy, r, g, b, a0);
                BlendPixel(pixels, width, height, x, iy + 1, r, g, b, a1);
                interY += gradient;
            }
        }
    }

    public static void DrawThickLineBlended(
        Span<uint> pixels,
        int width,
        int height,
        double x0,
        double y0,
        double x1,
        double y1,
        double halfWidth,
        int r,
        int g,
        int b,
        int alpha256)
    {
        if (alpha256 <= 0 || halfWidth <= 0.0 ||
            !double.IsFinite(x0) || !double.IsFinite(y0) || !double.IsFinite(x1) || !double.IsFinite(y1))
        {
            return;
        }

        if (halfWidth <= 0.75)
        {
            DrawLineAa(pixels, width, height, x0, y0, x1, y1, r, g, b, alpha256);
            return;
        }

        double feather = halfWidth + 1.0;
        int minX = Math.Max(0, (int)Math.Floor(Math.Min(x0, x1) - feather));
        int maxX = Math.Min(width - 1, (int)Math.Ceiling(Math.Max(x0, x1) + feather));
        int minY = Math.Max(0, (int)Math.Floor(Math.Min(y0, y1) - feather));
        int maxY = Math.Min(height - 1, (int)Math.Ceiling(Math.Max(y0, y1) + feather));
        if (minX > maxX || minY > maxY)
        {
            return;
        }

        double vx = x1 - x0;
        double vy = y1 - y0;
        double lenSq = (vx * vx) + (vy * vy);
        double invLenSq = lenSq > 0.0001 ? 1.0 / lenSq : 0.0;
        double outerSq = feather * feather;

        for (int y = minY; y <= maxY; y++)
        {
            int rowStart = y * width;
            double py = y + 0.5;
            for (int x = minX; x <= maxX; x++)
            {
                double px = x + 0.5;
                double t = invLenSq > 0.0 ? Math.Clamp((((px - x0) * vx) + ((py - y0) * vy)) * invLenSq, 0.0, 1.0) : 0.0;
                double cx = x0 + (t * vx);
                double cy = y0 + (t * vy);
                double dx = px - cx;
                double dy = py - cy;
                double dSq = (dx * dx) + (dy * dy);
                if (dSq > outerSq)
                {
                    continue;
                }

                double dist = Math.Sqrt(dSq);
                if (dist <= halfWidth)
                {
                    pixels[rowStart + x] = ColorPaletteMath.BlendRgbPacked(pixels[rowStart + x], r, g, b, alpha256);
                }
                else
                {
                    double edge = 1.0 - (dist - halfWidth);
                    if (edge > 0.0)
                    {
                        int a = (int)(alpha256 * edge);
                        pixels[rowStart + x] = ColorPaletteMath.BlendRgbPacked(pixels[rowStart + x], r, g, b, a);
                    }
                }
            }
        }
    }

    public static void FillDiscBlended(
        Span<uint> pixels,
        int width,
        int height,
        double cx,
        double cy,
        double radius,
        int r,
        int g,
        int b,
        int alpha256)
    {
        if (alpha256 <= 0 || radius <= 0.0 || !double.IsFinite(cx) || !double.IsFinite(cy) || !double.IsFinite(radius))
        {
            return;
        }

        double outer = radius + 0.9;
        int minX = Math.Max(0, (int)Math.Floor(cx - outer));
        int maxX = Math.Min(width - 1, (int)Math.Ceiling(cx + outer));
        int minY = Math.Max(0, (int)Math.Floor(cy - outer));
        int maxY = Math.Min(height - 1, (int)Math.Ceiling(cy + outer));
        if (minX > maxX || minY > maxY)
        {
            return;
        }

        double outerSq = outer * outer;
        double inner = Math.Max(0.0, radius - 0.6);
        double innerSq = inner * inner;
        double invSpan = 1.0 / (outer - inner);

        for (int y = minY; y <= maxY; y++)
        {
            double dy = (y + 0.5) - cy;
            double dySq = dy * dy;
            if (dySq > outerSq)
            {
                continue;
            }

            double xOut = Math.Sqrt(outerSq - dySq);
            int rowMinX = Math.Max(minX, (int)Math.Floor(cx - xOut));
            int rowMaxX = Math.Min(maxX, (int)Math.Ceiling(cx + xOut));
            if (rowMinX > rowMaxX)
            {
                continue;
            }

            int rowStart = y * width;
            for (int x = rowMinX; x <= rowMaxX; x++)
            {
                double dx = (x + 0.5) - cx;
                double dSq = (dx * dx) + dySq;
                if (dSq > outerSq)
                {
                    continue;
                }

                if (dSq <= innerSq)
                {
                    pixels[rowStart + x] = ColorPaletteMath.BlendRgbPacked(pixels[rowStart + x], r, g, b, alpha256);
                }
                else
                {
                    double dist = Math.Sqrt(dSq);
                    double cov = 1.0 - ((dist - inner) * invSpan);
                    if (cov > 0.0)
                    {
                        pixels[rowStart + x] = ColorPaletteMath.BlendRgbPacked(
                            pixels[rowStart + x],
                            r,
                            g,
                            b,
                            (int)(alpha256 * cov));
                    }
                }
            }
        }
    }

    public static void StrokeCircleRingBlended(
        Span<uint> pixels,
        int width,
        int height,
        double cx,
        double cy,
        double radius,
        double halfThickness,
        int r,
        int g,
        int b,
        int alpha256)
    {
        if (alpha256 <= 0 || radius <= 0.5 || halfThickness <= 0.0 ||
            !double.IsFinite(cx) || !double.IsFinite(cy) || !double.IsFinite(radius))
        {
            return;
        }

        double outer = radius + halfThickness + 1.0;
        double inner = Math.Max(0.0, radius - halfThickness - 1.0);
        int minX = Math.Max(0, (int)Math.Floor(cx - outer));
        int maxX = Math.Min(width - 1, (int)Math.Ceiling(cx + outer));
        int minY = Math.Max(0, (int)Math.Floor(cy - outer));
        int maxY = Math.Min(height - 1, (int)Math.Ceiling(cy + outer));
        if (minX > maxX || minY > maxY)
        {
            return;
        }

        double outerSq = outer * outer;
        double innerSq = inner * inner;
        double edgeStart = halfThickness;
        double edgeEnd = halfThickness + 1.0;

        for (int y = minY; y <= maxY; y++)
        {
            double dy = (y + 0.5) - cy;
            double dySq = dy * dy;
            if (dySq > outerSq)
            {
                continue;
            }

            double xOut = Math.Sqrt(outerSq - dySq);
            int rowMinX = Math.Max(minX, (int)Math.Floor(cx - xOut));
            int rowMaxX = Math.Min(maxX, (int)Math.Ceiling(cx + xOut));
            if (rowMinX > rowMaxX)
            {
                continue;
            }

            int rowStart = y * width;
            if (dySq < innerSq)
            {
                // Split into left and right ring arcs so we skip the entire hollow interior.
                double xIn = Math.Sqrt(innerSq - dySq);
                int leftEnd = Math.Min(rowMaxX, (int)Math.Ceiling(cx - xIn));
                int rightStart = Math.Max(rowMinX, (int)Math.Floor(cx + xIn));

                for (int x = rowMinX; x <= leftEnd; x++)
                {
                    BlendRingPixel(pixels, rowStart + x, (x + 0.5) - cx, dySq, outerSq, innerSq, radius, edgeStart, edgeEnd, r, g, b, alpha256);
                }

                int rs = rightStart <= leftEnd ? leftEnd + 1 : rightStart;
                for (int x = rs; x <= rowMaxX; x++)
                {
                    BlendRingPixel(pixels, rowStart + x, (x + 0.5) - cx, dySq, outerSq, innerSq, radius, edgeStart, edgeEnd, r, g, b, alpha256);
                }
            }
            else
            {
                for (int x = rowMinX; x <= rowMaxX; x++)
                {
                    BlendRingPixel(pixels, rowStart + x, (x + 0.5) - cx, dySq, outerSq, innerSq, radius, edgeStart, edgeEnd, r, g, b, alpha256);
                }
            }
        }
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    private static void BlendRingPixel(
        Span<uint> pixels,
        int idx,
        double dx,
        double dySq,
        double outerSq,
        double innerSq,
        double radius,
        double edgeStart,
        double edgeEnd,
        int r,
        int g,
        int b,
        int alpha256)
    {
        double dSq = (dx * dx) + dySq;
        if (dSq > outerSq || dSq < innerSq)
        {
            return;
        }

        double dist = Math.Sqrt(dSq);
        double band = Math.Abs(dist - radius);
        if (band <= edgeStart)
        {
            pixels[idx] = ColorPaletteMath.BlendRgbPacked(pixels[idx], r, g, b, alpha256);
        }
        else if (band < edgeEnd)
        {
            int a = (int)(alpha256 * (1.0 - (band - edgeStart)));
            pixels[idx] = ColorPaletteMath.BlendRgbPacked(pixels[idx], r, g, b, a);
        }
    }

    public static void FillRadialGlow(
        Span<uint> pixels,
        int width,
        int height,
        double cx,
        double cy,
        double radius,
        int r,
        int g,
        int b,
        int peakAlpha256)
    {
        if (peakAlpha256 <= 0 || radius <= 1.0 || !double.IsFinite(cx) || !double.IsFinite(cy) || !double.IsFinite(radius))
        {
            return;
        }

        int minX = Math.Max(0, (int)Math.Floor(cx - radius));
        int maxX = Math.Min(width - 1, (int)Math.Ceiling(cx + radius));
        int minY = Math.Max(0, (int)Math.Floor(cy - radius));
        int maxY = Math.Min(height - 1, (int)Math.Ceiling(cy + radius));
        if (minX > maxX || minY > maxY)
        {
            return;
        }

        double radiusSq = radius * radius;
        double invRadiusSq = 1.0 / radiusSq;
        for (int y = minY; y <= maxY; y++)
        {
            double dy = (y + 0.5) - cy;
            double dySq = dy * dy;
            if (dySq >= radiusSq)
            {
                continue;
            }

            double xSpan = Math.Sqrt(radiusSq - dySq);
            int rowMinX = Math.Max(minX, (int)Math.Floor(cx - xSpan));
            int rowMaxX = Math.Min(maxX, (int)Math.Ceiling(cx + xSpan));
            if (rowMinX > rowMaxX)
            {
                continue;
            }

            int rowStart = y * width;
            for (int x = rowMinX; x <= rowMaxX; x++)
            {
                double dx = (x + 0.5) - cx;
                double nSq = ((dx * dx) + dySq) * invRadiusSq;
                if (nSq >= 1.0)
                {
                    continue;
                }

                double falloff = 1.0 - nSq;
                int a = (int)(peakAlpha256 * falloff * falloff);
                if (a > 0)
                {
                    pixels[rowStart + x] = ColorPaletteMath.BlendRgbPacked(pixels[rowStart + x], r, g, b, a);
                }
            }
        }
    }

    public static void FillConvexPolygonBlended(
        Span<uint> pixels,
        int width,
        int height,
        ReadOnlySpan<double> vx,
        ReadOnlySpan<double> vy,
        int vertexCount,
        int r,
        int g,
        int b,
        int alpha256,
        Span<double> intersectScratch)
    {
        if (vertexCount < 3 || alpha256 <= 0 || intersectScratch.Length < vertexCount)
        {
            return;
        }

        double minY = vy[0];
        double maxY = vy[0];
        for (int i = 1; i < vertexCount; i++)
        {
            if (vy[i] < minY) minY = vy[i];
            if (vy[i] > maxY) maxY = vy[i];
        }

        int sy0 = Math.Max(0, (int)Math.Floor(minY));
        int sy1 = Math.Min(height - 1, (int)Math.Ceiling(maxY));
        if (sy0 > sy1)
        {
            return;
        }

        for (int y = sy0; y <= sy1; y++)
        {
            double scanY = y + 0.5;
            int nodes = 0;
            int j = vertexCount - 1;
            for (int i = 0; i < vertexCount; i++)
            {
                double yi = vy[i];
                double yj = vy[j];
                if ((yi < scanY && yj >= scanY) || (yj < scanY && yi >= scanY))
                {
                    double xi = vx[i];
                    double xj = vx[j];
                    intersectScratch[nodes++] = xi + (((scanY - yi) / (yj - yi)) * (xj - xi));
                }

                j = i;
            }

            if (nodes < 2)
            {
                continue;
            }

            // Insertion sort on tiny vertex count (typically <= 16).
            for (int i = 1; i < nodes; i++)
            {
                double key = intersectScratch[i];
                int k = i - 1;
                while (k >= 0 && intersectScratch[k] > key)
                {
                    intersectScratch[k + 1] = intersectScratch[k];
                    k--;
                }

                intersectScratch[k + 1] = key;
            }

            int rowStart = y * width;
            for (int i = 0; i + 1 < nodes; i += 2)
            {
                int xStart = Math.Max(0, (int)Math.Ceiling(intersectScratch[i] - 0.5));
                int xEnd = Math.Min(width - 1, (int)Math.Floor(intersectScratch[i + 1] - 0.5));
                for (int x = xStart; x <= xEnd; x++)
                {
                    pixels[rowStart + x] = ColorPaletteMath.BlendRgbPacked(pixels[rowStart + x], r, g, b, alpha256);
                }
            }
        }
    }

    public static void FillDiamondBlended(
        Span<uint> pixels,
        int width,
        int height,
        int cx,
        int cy,
        int radius,
        int r,
        int g,
        int b,
        int alpha256)
    {
        if (radius <= 0 || alpha256 <= 0)
        {
            return;
        }

        int y0 = Math.Max(0, cy - radius);
        int y1 = Math.Min(height - 1, cy + radius);
        for (int y = y0; y <= y1; y++)
        {
            int span = radius - Math.Abs(y - cy);
            int x0 = Math.Max(0, cx - span);
            int x1 = Math.Min(width - 1, cx + span);
            int rowStart = y * width;
            for (int x = x0; x <= x1; x++)
            {
                pixels[rowStart + x] = ColorPaletteMath.BlendRgbPacked(pixels[rowStart + x], r, g, b, alpha256);
            }
        }
    }

    public static void FillRoundedRectBlended(
        Span<uint> pixels,
        int width,
        int height,
        double cx,
        double cy,
        double halfW,
        double halfH,
        double cornerRadius,
        int r,
        int g,
        int b,
        int alpha256)
    {
        if (alpha256 <= 0 || halfW <= 0.25 || halfH <= 0.25 ||
            !double.IsFinite(cx) || !double.IsFinite(cy) || !double.IsFinite(halfW) || !double.IsFinite(halfH))
        {
            return;
        }

        double rad = Math.Clamp(cornerRadius, 0.0, Math.Min(halfW, halfH));
        double innerW = Math.Max(0.0, halfW - rad);
        double innerH = Math.Max(0.0, halfH - rad);
        double feather = 0.85;
        double outerPad = feather;

        int minX = Math.Max(0, (int)Math.Floor(cx - halfW - outerPad));
        int maxX = Math.Min(width - 1, (int)Math.Ceiling(cx + halfW + outerPad));
        int minY = Math.Max(0, (int)Math.Floor(cy - halfH - outerPad));
        int maxY = Math.Min(height - 1, (int)Math.Ceiling(cy + halfH + outerPad));
        if (minX > maxX || minY > maxY)
        {
            return;
        }

        double radInner = rad - feather;
        double radOuter = rad + feather;
        double radInnerSq = radInner > 0.0 ? radInner * radInner : -1.0;
        double radOuterSq = radOuter * radOuter;

        for (int y = minY; y <= maxY; y++)
        {
            int rowStart = y * width;
            double dy = Math.Abs((y + 0.5) - cy) - innerH;
            double qy = dy > 0.0 ? dy : 0.0;
            double qySq = qy * qy;

            for (int x = minX; x <= maxX; x++)
            {
                double dx = Math.Abs((x + 0.5) - cx) - innerW;
                double qx = dx > 0.0 ? dx : 0.0;
                double dSq = (qx * qx) + qySq;

                if (dSq > radOuterSq)
                {
                    continue;
                }

                if (radInnerSq >= 0.0 && dSq <= radInnerSq)
                {
                    pixels[rowStart + x] = ColorPaletteMath.BlendRgbPacked(pixels[rowStart + x], r, g, b, alpha256);
                }
                else
                {
                    double dist = Math.Sqrt(dSq);
                    double sdf = dist - rad;
                    if (sdf <= -feather)
                    {
                        pixels[rowStart + x] = ColorPaletteMath.BlendRgbPacked(pixels[rowStart + x], r, g, b, alpha256);
                    }
                    else if (sdf < feather)
                    {
                        double cov = (feather - sdf) / (2.0 * feather);
                        int a = (int)(alpha256 * cov);
                        if (a > 0)
                        {
                            pixels[rowStart + x] = ColorPaletteMath.BlendRgbPacked(pixels[rowStart + x], r, g, b, a);
                        }
                    }
                }
            }
        }
    }

    public static void DrawThickSegmentButtCapBlended(
        Span<uint> pixels,
        int width,
        int height,
        double x0,
        double y0,
        double x1,
        double y1,
        double halfWidth,
        int r,
        int g,
        int b,
        int alpha256)
    {
        if (alpha256 <= 0 || halfWidth <= 0.0 ||
            !double.IsFinite(x0) || !double.IsFinite(y0) || !double.IsFinite(x1) || !double.IsFinite(y1))
        {
            return;
        }

        double vx = x1 - x0;
        double vy = y1 - y0;
        double lenSq = (vx * vx) + (vy * vy);
        if (lenSq < 0.0001)
        {
            return;
        }

        double feather = halfWidth + 0.9;
        int minX = Math.Max(0, (int)Math.Floor(Math.Min(x0, x1) - feather));
        int maxX = Math.Min(width - 1, (int)Math.Ceiling(Math.Max(x0, x1) + feather));
        int minY = Math.Max(0, (int)Math.Floor(Math.Min(y0, y1) - feather));
        int maxY = Math.Min(height - 1, (int)Math.Ceiling(Math.Max(y0, y1) + feather));
        if (minX > maxX || minY > maxY)
        {
            return;
        }

        double invLenSq = 1.0 / lenSq;
        double outerSq = feather * feather;
        double innerSq = Math.Max(0.0, halfWidth - 0.15);
        innerSq *= innerSq;

        for (int y = minY; y <= maxY; y++)
        {
            int rowStart = y * width;
            double py = y + 0.5;
            double dy0 = py - y0;
            for (int x = minX; x <= maxX; x++)
            {
                double px = x + 0.5;
                double dx0 = px - x0;
                double t = ((dx0 * vx) + (dy0 * vy)) * invLenSq;
                // Butt-cap: do not double-blend past segment endpoints at shared polyline vertices.
                if (t < 0.0 || t >= 1.0)
                {
                    continue;
                }

                double cx = x0 + (t * vx);
                double cy = y0 + (t * vy);
                double dx = px - cx;
                double dy = py - cy;
                double dSq = (dx * dx) + (dy * dy);
                if (dSq > outerSq)
                {
                    continue;
                }

                if (dSq <= innerSq)
                {
                    pixels[rowStart + x] = ColorPaletteMath.BlendRgbPacked(pixels[rowStart + x], r, g, b, alpha256);
                }
                else
                {
                    double dist = Math.Sqrt(dSq);
                    if (dist <= halfWidth)
                    {
                        pixels[rowStart + x] = ColorPaletteMath.BlendRgbPacked(pixels[rowStart + x], r, g, b, alpha256);
                    }
                    else
                    {
                        double edge = 1.0 - (dist - halfWidth) / 0.9;
                        if (edge > 0.0)
                        {
                            pixels[rowStart + x] = ColorPaletteMath.BlendRgbPacked(pixels[rowStart + x], r, g, b, (int)(alpha256 * edge));
                        }
                    }
                }
            }
        }
    }

    public static void DrawSoftArcBlended(
        Span<uint> pixels,
        int width,
        int height,
        double cx,
        double cy,
        double radius,
        double centerTurns,
        double halfSpanTurns,
        double halfThickness,
        int r,
        int g,
        int b,
        int alpha256,
        int segments = 8)
    {
        if (alpha256 <= 0 || radius <= 1.0 || halfSpanTurns <= 0.001 || halfThickness <= 0.0 ||
            !double.IsFinite(cx) || !double.IsFinite(cy) || !double.IsFinite(radius))
        {
            return;
        }

        int segs = Math.Clamp(segments, 3, 24);
        double startTurns = centerTurns - halfSpanTurns;
        double step = (halfSpanTurns * 2.0) / segs;

        double prevX = cx + (ColorPaletteMath.FastCosTurns(startTurns) * radius);
        double prevY = cy + (ColorPaletteMath.FastSinTurns(startTurns) * radius);
        for (int i = 1; i <= segs; i++)
        {
            double t = startTurns + (i * step);
            double nx = cx + (ColorPaletteMath.FastCosTurns(t) * radius);
            double ny = cy + (ColorPaletteMath.FastSinTurns(t) * radius);
            double midNorm = 1.0 - Math.Abs(((i - 0.5) / segs) * 2.0 - 1.0);
            int segAlpha = Math.Clamp((int)Math.Round(alpha256 * (0.35 + (0.65 * midNorm))), 0, alpha256);
            if (segAlpha > 0)
            {
                DrawThickLineBlended(pixels, width, height, prevX, prevY, nx, ny, halfThickness, r, g, b, segAlpha);
            }

            prevX = nx;
            prevY = ny;
        }
    }

    // --- Premultiplied BGRA32 Sprite-Baking & Blit Primitives ---

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static void BlendPixelPremul(Span<uint> pixels, int width, int height, int x, int y, int r, int g, int b, int alpha256)
    {
        if ((uint)x >= (uint)width || (uint)y >= (uint)height || alpha256 <= 0)
        {
            return;
        }

        int idx = (y * width) + x;
        pixels[idx] = ColorPaletteMath.BlendPremulOver(pixels[idx], r, g, b, alpha256);
    }

    public static void DrawLineAaPremul(
        Span<uint> pixels,
        int width,
        int height,
        double x0,
        double y0,
        double x1,
        double y1,
        int r,
        int g,
        int b,
        int alpha256)
    {
        if (alpha256 <= 0 || !double.IsFinite(x0) || !double.IsFinite(y0) || !double.IsFinite(x1) || !double.IsFinite(y1))
        {
            return;
        }

        bool steep = Math.Abs(y1 - y0) > Math.Abs(x1 - x0);
        if (steep)
        {
            (x0, y0) = (y0, x0);
            (x1, y1) = (y1, x1);
        }

        if (x0 > x1)
        {
            (x0, x1) = (x1, x0);
            (y0, y1) = (y1, y0);
        }

        double dx = x1 - x0;
        double dy = y1 - y0;
        double gradient = dx < 0.0001 ? 1.0 : dy / dx;

        int startX = (int)Math.Floor(x0 + 0.5);
        int endX = (int)Math.Floor(x1 + 0.5);
        double interY = y0 + (gradient * (startX - x0));

        if (steep)
        {
            int minBound = Math.Max(0, startX);
            int maxBound = Math.Min(height - 1, endX);
            if (minBound > startX)
            {
                interY += gradient * (minBound - startX);
            }

            for (int y = minBound; y <= maxBound; y++)
            {
                int ix = (int)Math.Floor(interY);
                double frac = interY - ix;
                BlendPixelPremul(pixels, width, height, ix, y, r, g, b, (int)((1.0 - frac) * alpha256));
                BlendPixelPremul(pixels, width, height, ix + 1, y, r, g, b, (int)(frac * alpha256));
                interY += gradient;
            }
        }
        else
        {
            int minBound = Math.Max(0, startX);
            int maxBound = Math.Min(width - 1, endX);
            if (minBound > startX)
            {
                interY += gradient * (minBound - startX);
            }

            for (int x = minBound; x <= maxBound; x++)
            {
                int iy = (int)Math.Floor(interY);
                double frac = interY - iy;
                BlendPixelPremul(pixels, width, height, x, iy, r, g, b, (int)((1.0 - frac) * alpha256));
                BlendPixelPremul(pixels, width, height, x, iy + 1, r, g, b, (int)(frac * alpha256));
                interY += gradient;
            }
        }
    }

    public static void FillDiscPremul(
        Span<uint> pixels,
        int width,
        int height,
        double cx,
        double cy,
        double radius,
        int r,
        int g,
        int b,
        int alpha256)
    {
        if (alpha256 <= 0 || radius <= 0.0 || !double.IsFinite(cx) || !double.IsFinite(cy) || !double.IsFinite(radius))
        {
            return;
        }

        double outer = radius + 0.9;
        int minX = Math.Max(0, (int)Math.Floor(cx - outer));
        int maxX = Math.Min(width - 1, (int)Math.Ceiling(cx + outer));
        int minY = Math.Max(0, (int)Math.Floor(cy - outer));
        int maxY = Math.Min(height - 1, (int)Math.Ceiling(cy + outer));
        if (minX > maxX || minY > maxY)
        {
            return;
        }

        double outerSq = outer * outer;
        double inner = Math.Max(0.0, radius - 0.6);
        double innerSq = inner * inner;
        double invSpan = 1.0 / (outer - inner);

        for (int y = minY; y <= maxY; y++)
        {
            double dy = (y + 0.5) - cy;
            double dySq = dy * dy;
            if (dySq > outerSq)
            {
                continue;
            }

            double xOut = Math.Sqrt(outerSq - dySq);
            int rowMinX = Math.Max(minX, (int)Math.Floor(cx - xOut));
            int rowMaxX = Math.Min(maxX, (int)Math.Ceiling(cx + xOut));
            int rowStart = y * width;
            for (int x = rowMinX; x <= rowMaxX; x++)
            {
                double dx = (x + 0.5) - cx;
                double dSq = (dx * dx) + dySq;
                if (dSq > outerSq)
                {
                    continue;
                }

                if (dSq <= innerSq)
                {
                    pixels[rowStart + x] = ColorPaletteMath.BlendPremulOver(pixels[rowStart + x], r, g, b, alpha256);
                }
                else
                {
                    double dist = Math.Sqrt(dSq);
                    double cov = 1.0 - ((dist - inner) * invSpan);
                    if (cov > 0.0)
                    {
                        pixels[rowStart + x] = ColorPaletteMath.BlendPremulOver(pixels[rowStart + x], r, g, b, (int)(alpha256 * cov));
                    }
                }
            }
        }
    }

    public static void FillRadialGlowPremul(
        Span<uint> pixels,
        int width,
        int height,
        double cx,
        double cy,
        double radius,
        int r,
        int g,
        int b,
        int peakAlpha256)
    {
        if (peakAlpha256 <= 0 || radius <= 1.0 || !double.IsFinite(cx) || !double.IsFinite(cy) || !double.IsFinite(radius))
        {
            return;
        }

        int minX = Math.Max(0, (int)Math.Floor(cx - radius));
        int maxX = Math.Min(width - 1, (int)Math.Ceiling(cx + radius));
        int minY = Math.Max(0, (int)Math.Floor(cy - radius));
        int maxY = Math.Min(height - 1, (int)Math.Ceiling(cy + radius));
        if (minX > maxX || minY > maxY)
        {
            return;
        }

        double radiusSq = radius * radius;
        double invRadiusSq = 1.0 / radiusSq;
        for (int y = minY; y <= maxY; y++)
        {
            double dy = (y + 0.5) - cy;
            double dySq = dy * dy;
            if (dySq >= radiusSq)
            {
                continue;
            }

            double xSpan = Math.Sqrt(radiusSq - dySq);
            int rowMinX = Math.Max(minX, (int)Math.Floor(cx - xSpan));
            int rowMaxX = Math.Min(maxX, (int)Math.Ceiling(cx + xSpan));
            int rowStart = y * width;
            for (int x = rowMinX; x <= rowMaxX; x++)
            {
                double dx = (x + 0.5) - cx;
                double nSq = ((dx * dx) + dySq) * invRadiusSq;
                if (nSq >= 1.0)
                {
                    continue;
                }

                double falloff = 1.0 - nSq;
                int a = (int)(peakAlpha256 * falloff * falloff);
                if (a > 0)
                {
                    pixels[rowStart + x] = ColorPaletteMath.BlendPremulOver(pixels[rowStart + x], r, g, b, a);
                }
            }
        }
    }

    public static void FillConvexPolygonPremul(
        Span<uint> pixels,
        int width,
        int height,
        ReadOnlySpan<double> vx,
        ReadOnlySpan<double> vy,
        int vertexCount,
        int r,
        int g,
        int b,
        int alpha256,
        Span<double> intersectScratch)
    {
        if (vertexCount < 3 || alpha256 <= 0 || intersectScratch.Length < vertexCount)
        {
            return;
        }

        double minY = vy[0];
        double maxY = vy[0];
        for (int i = 1; i < vertexCount; i++)
        {
            if (vy[i] < minY) minY = vy[i];
            if (vy[i] > maxY) maxY = vy[i];
        }

        int sy0 = Math.Max(0, (int)Math.Floor(minY));
        int sy1 = Math.Min(height - 1, (int)Math.Ceiling(maxY));
        if (sy0 > sy1)
        {
            return;
        }

        for (int y = sy0; y <= sy1; y++)
        {
            double scanY = y + 0.5;
            int nodes = 0;
            int j = vertexCount - 1;
            for (int i = 0; i < vertexCount; i++)
            {
                double yi = vy[i];
                double yj = vy[j];
                if ((yi < scanY && yj >= scanY) || (yj < scanY && yi >= scanY))
                {
                    double xi = vx[i];
                    double xj = vx[j];
                    intersectScratch[nodes++] = xi + (((scanY - yi) / (yj - yi)) * (xj - xi));
                }

                j = i;
            }

            if (nodes < 2)
            {
                continue;
            }

            for (int i = 1; i < nodes; i++)
            {
                double key = intersectScratch[i];
                int k = i - 1;
                while (k >= 0 && intersectScratch[k] > key)
                {
                    intersectScratch[k + 1] = intersectScratch[k];
                    k--;
                }

                intersectScratch[k + 1] = key;
            }

            int rowStart = y * width;
            for (int i = 0; i + 1 < nodes; i += 2)
            {
                int xStart = Math.Max(0, (int)Math.Ceiling(intersectScratch[i] - 0.5));
                int xEnd = Math.Min(width - 1, (int)Math.Floor(intersectScratch[i + 1] - 0.5));
                for (int x = xStart; x <= xEnd; x++)
                {
                    pixels[rowStart + x] = ColorPaletteMath.BlendPremulOver(pixels[rowStart + x], r, g, b, alpha256);
                }
            }
        }
    }

    public static void FillRoundedRectPremul(
        Span<uint> pixels,
        int width,
        int height,
        double cx,
        double cy,
        double halfW,
        double halfH,
        double cornerRadius,
        int r,
        int g,
        int b,
        int alpha256)
    {
        if (alpha256 <= 0 || halfW <= 0.25 || halfH <= 0.25 ||
            !double.IsFinite(cx) || !double.IsFinite(cy) || !double.IsFinite(halfW) || !double.IsFinite(halfH))
        {
            return;
        }

        double rad = Math.Clamp(cornerRadius, 0.0, Math.Min(halfW, halfH));
        double innerW = Math.Max(0.0, halfW - rad);
        double innerH = Math.Max(0.0, halfH - rad);
        double feather = 0.85;

        int minX = Math.Max(0, (int)Math.Floor(cx - halfW - feather));
        int maxX = Math.Min(width - 1, (int)Math.Ceiling(cx + halfW + feather));
        int minY = Math.Max(0, (int)Math.Floor(cy - halfH - feather));
        int maxY = Math.Min(height - 1, (int)Math.Ceiling(cy + halfH + feather));
        if (minX > maxX || minY > maxY)
        {
            return;
        }

        double radInner = rad - feather;
        double radOuter = rad + feather;
        double radInnerSq = radInner > 0.0 ? radInner * radInner : -1.0;
        double radOuterSq = radOuter * radOuter;

        for (int y = minY; y <= maxY; y++)
        {
            int rowStart = y * width;
            double dy = Math.Abs((y + 0.5) - cy) - innerH;
            double qy = dy > 0.0 ? dy : 0.0;
            double qySq = qy * qy;

            for (int x = minX; x <= maxX; x++)
            {
                double dx = Math.Abs((x + 0.5) - cx) - innerW;
                double qx = dx > 0.0 ? dx : 0.0;
                double dSq = (qx * qx) + qySq;
                if (dSq > radOuterSq)
                {
                    continue;
                }

                if (radInnerSq >= 0.0 && dSq <= radInnerSq)
                {
                    pixels[rowStart + x] = ColorPaletteMath.BlendPremulOver(pixels[rowStart + x], r, g, b, alpha256);
                }
                else
                {
                    double dist = Math.Sqrt(dSq);
                    double sdf = dist - rad;
                    if (sdf <= -feather)
                    {
                        pixels[rowStart + x] = ColorPaletteMath.BlendPremulOver(pixels[rowStart + x], r, g, b, alpha256);
                    }
                    else if (sdf < feather)
                    {
                        double cov = (feather - sdf) / (2.0 * feather);
                        int a = (int)(alpha256 * cov);
                        if (a > 0)
                        {
                            pixels[rowStart + x] = ColorPaletteMath.BlendPremulOver(pixels[rowStart + x], r, g, b, a);
                        }
                    }
                }
            }
        }
    }

    public static void DrawThickSegmentButtCapPremul(
        Span<uint> pixels,
        int width,
        int height,
        double x0,
        double y0,
        double x1,
        double y1,
        double halfWidth,
        int r,
        int g,
        int b,
        int alpha256)
    {
        if (alpha256 <= 0 || halfWidth <= 0.0 ||
            !double.IsFinite(x0) || !double.IsFinite(y0) || !double.IsFinite(x1) || !double.IsFinite(y1))
        {
            return;
        }

        double vx = x1 - x0;
        double vy = y1 - y0;
        double lenSq = (vx * vx) + (vy * vy);
        if (lenSq < 0.0001)
        {
            return;
        }

        double feather = halfWidth + 0.9;
        int minX = Math.Max(0, (int)Math.Floor(Math.Min(x0, x1) - feather));
        int maxX = Math.Min(width - 1, (int)Math.Ceiling(Math.Max(x0, x1) + feather));
        int minY = Math.Max(0, (int)Math.Floor(Math.Min(y0, y1) - feather));
        int maxY = Math.Min(height - 1, (int)Math.Ceiling(Math.Max(y0, y1) + feather));
        if (minX > maxX || minY > maxY)
        {
            return;
        }

        double invLenSq = 1.0 / lenSq;
        double outerSq = feather * feather;
        double innerSq = Math.Max(0.0, halfWidth - 0.15);
        innerSq *= innerSq;

        for (int y = minY; y <= maxY; y++)
        {
            int rowStart = y * width;
            double py = y + 0.5;
            double dy0 = py - y0;
            for (int x = minX; x <= maxX; x++)
            {
                double px = x + 0.5;
                double dx0 = px - x0;
                double t = ((dx0 * vx) + (dy0 * vy)) * invLenSq;
                if (t < 0.0 || t >= 1.0)
                {
                    continue;
                }

                double cx = x0 + (t * vx);
                double cy = y0 + (t * vy);
                double dx = px - cx;
                double dy = py - cy;
                double dSq = (dx * dx) + (dy * dy);
                if (dSq > outerSq)
                {
                    continue;
                }

                if (dSq <= innerSq)
                {
                    pixels[rowStart + x] = ColorPaletteMath.BlendPremulOver(pixels[rowStart + x], r, g, b, alpha256);
                }
                else
                {
                    double dist = Math.Sqrt(dSq);
                    if (dist <= halfWidth)
                    {
                        pixels[rowStart + x] = ColorPaletteMath.BlendPremulOver(pixels[rowStart + x], r, g, b, alpha256);
                    }
                    else
                    {
                        double edge = 1.0 - (dist - halfWidth) / 0.9;
                        if (edge > 0.0)
                        {
                            pixels[rowStart + x] = ColorPaletteMath.BlendPremulOver(pixels[rowStart + x], r, g, b, (int)(alpha256 * edge));
                        }
                    }
                }
            }
        }
    }

    /// <summary>
    /// Fast clipped integer premultiplied BGRA32 alpha-over blit of a cached sprite onto an opaque frame buffer.
    /// </summary>
    public static void BlitPremulBgra32(
        Span<uint> dst,
        int dstW,
        int dstH,
        uint[] src,
        int srcStride,
        int srcX0,
        int srcY0,
        int srcX1,
        int srcY1,
        int dstLeft,
        int dstTop)
    {
        int startX = dstLeft + srcX0;
        int startY = dstTop + srcY0;
        int endX = dstLeft + srcX1;
        int endY = dstTop + srcY1;

        int clipX0 = startX < 0 ? 0 : startX;
        int clipY0 = startY < 0 ? 0 : startY;
        int clipX1 = endX > dstW ? dstW : endX;
        int clipY1 = endY > dstH ? dstH : endY;

        if (clipX0 >= clipX1 || clipY0 >= clipY1)
        {
            return;
        }

        int srcStartX = clipX0 - dstLeft;
        int srcStartY = clipY0 - dstTop;
        int copyW = clipX1 - clipX0;

        for (int dy = clipY0, sy = srcStartY; dy < clipY1; dy++, sy++)
        {
            Span<uint> dstSpan = dst.Slice((dy * dstW) + clipX0, copyW);
            ReadOnlySpan<uint> srcSpan = src.AsSpan((sy * srcStride) + srcStartX, copyW);
            for (int i = 0; i < copyW; i++)
            {
                uint sp = srcSpan[i];
                if (sp == 0u)
                {
                    continue;
                }

                dstSpan[i] = ColorPaletteMath.CompositePremulOverOpaque(dstSpan[i], sp);
            }
        }
    }

    /// <summary>
    /// Ultra-fast soft micro-speck (1-2px radius) without Math.Sqrt overhead.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static void FillMicroSpeckBlended(
        Span<uint> pixels,
        int width,
        int height,
        double cx,
        double cy,
        int r,
        int g,
        int b,
        int alpha256,
        bool larger = false)
    {
        if (alpha256 <= 0)
        {
            return;
        }

        int ix = (int)cx;
        int iy = (int)cy;
        if ((uint)ix >= (uint)width || (uint)iy >= (uint)height)
        {
            return;
        }

        int centerIdx = (iy * width) + ix;
        pixels[centerIdx] = ColorPaletteMath.BlendRgbPacked(pixels[centerIdx], r, g, b, alpha256);

        int halfA = alpha256 >> 1;
        if (halfA > 2)
        {
            if (ix + 1 < width)
                pixels[centerIdx + 1] = ColorPaletteMath.BlendRgbPacked(pixels[centerIdx + 1], r, g, b, halfA);
            if (iy + 1 < height)
                pixels[centerIdx + width] = ColorPaletteMath.BlendRgbPacked(pixels[centerIdx + width], r, g, b, halfA);
            if (larger && ix > 0)
                pixels[centerIdx - 1] = ColorPaletteMath.BlendRgbPacked(pixels[centerIdx - 1], r, g, b, halfA);
            if (larger && iy > 0)
                pixels[centerIdx - width] = ColorPaletteMath.BlendRgbPacked(pixels[centerIdx - width], r, g, b, halfA);
        }
    }
}
