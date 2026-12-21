using System.Runtime.CompilerServices;
using ChemBio.Core.Contracts;

namespace ChemBio.Wallpaper.Rendering;

/// <summary>
/// Precomputed trigonometry lookup tables and color-harmony math utilities.
/// Uses purely numeric channel indices with zero external allocations.
/// </summary>
internal static class ColorPaletteMath
{
    public const int LutSize = 2048;
    public const int LutMask = LutSize - 1;
    public const double TwoPi = Math.PI * 2.0;
    public const double InvTwoPi = 1.0 / TwoPi;

    private static readonly float[] SinLut = BuildSinLut();
    private static readonly float[] CosLut = BuildCosLut();

    // Harmonious muted scientific-atlas hue anchors indexed by channel 0..10 (0 = empty, 9 = DM, 10 = SEC).
    private static readonly double[] ChannelBaseHues =
    [
        214.0, // 0: recessed neutral slate
        204.0, // 1: cool steel-blue (AB)
        176.0, // 2: deep cyan-teal (CR)
        42.0,  // 3: muted amber-ochre (EC)
        256.0, // 4: slate-violet (TM)
        152.0, // 5: seafoam-jade (RM)
        16.0,  // 6: muted terracotta-coral (AL)
        224.0, // 7: cerulean-indigo (TC)
        316.0, // 8: muted plum-rose (HC)
        30.0,  // 9: muted dark gray-brown (DM)
        44.0   // 10: muted pale amber (SEC)
    ];

    private static readonly double[] ChannelBaseSaturations =
    [
        0.18,
        0.34,
        0.44,
        0.46,
        0.36,
        0.40,
        0.42,
        0.38,
        0.36,
        0.16,
        0.26
    ];

    private static readonly double[] ChannelBaseValues =
    [
        0.13,
        0.34,
        0.40,
        0.44,
        0.38,
        0.40,
        0.42,
        0.37,
        0.39,
        0.26,
        0.36
    ];

    private static readonly bool IsLittleEndian = BitConverter.IsLittleEndian;

    private static float[] BuildSinLut()
    {
        var table = new float[LutSize];
        for (int i = 0; i < LutSize; i++)
        {
            table[i] = (float)Math.Sin((i * TwoPi) / LutSize);
        }

        return table;
    }

    private static float[] BuildCosLut()
    {
        var table = new float[LutSize];
        for (int i = 0; i < LutSize; i++)
        {
            table[i] = (float)Math.Cos((i * TwoPi) / LutSize);
        }

        return table;
    }

    public static float FastSinTurns(double turns)
    {
        if (!double.IsFinite(turns))
        {
            return 0f;
        }

        double frac = turns - Math.Floor(turns);
        int idx = (int)(frac * LutSize) & LutMask;
        return SinLut[idx];
    }

    public static float FastCosTurns(double turns)
    {
        if (!double.IsFinite(turns))
        {
            return 1f;
        }

        double frac = turns - Math.Floor(turns);
        int idx = (int)(frac * LutSize) & LutMask;
        return CosLut[idx];
    }

    public static float FastSinRad(double radians) => FastSinTurns(radians * InvTwoPi);

    public static float FastCosRad(double radians) => FastCosTurns(radians * InvTwoPi);

    public static double SanitizeFinite(double value, double fallback = 0.0) =>
        double.IsFinite(value) ? value : fallback;

    public static double SanitizeRange(double value, double min, double max, double fallback)
    {
        if (!double.IsFinite(value))
        {
            return fallback;
        }

        return value < min ? min : (value > max ? max : value);
    }

    public static double NormalizeHue(double hue)
    {
        if (!double.IsFinite(hue))
        {
            return 204.0;
        }

        double mod = hue % 360.0;
        return mod < 0.0 ? mod + 360.0 : mod;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static uint PackBgra(int r, int g, int b)
    {
        int cr = r < 0 ? 0 : (r > 255 ? 255 : r);
        int cg = g < 0 ? 0 : (g > 255 ? 255 : g);
        int cb = b < 0 ? 0 : (b > 255 ? 255 : b);

        return 0xFF000000u | ((uint)cr << 16) | ((uint)cg << 8) | (uint)cb;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static void UnpackBgra(uint packed, out int r, out int g, out int b)
    {
        b = (int)(packed & 0xFFu);
        g = (int)((packed >> 8) & 0xFFu);
        r = (int)((packed >> 16) & 0xFFu);
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static uint BlendRgbPacked(uint dst, int sr, int sg, int sb, int alpha256)
    {
        if (alpha256 <= 0)
        {
            return dst;
        }

        if (alpha256 >= 256)
        {
            return PackBgra(sr, sg, sb);
        }

        int db = (int)(dst & 0xFFu);
        int dg = (int)((dst >> 8) & 0xFFu);
        int dr = (int)((dst >> 16) & 0xFFu);
        int nr = dr + (((sr - dr) * alpha256) >> 8);
        int ng = dg + (((sg - dg) * alpha256) >> 8);
        int nb = db + (((sb - db) * alpha256) >> 8);
        return 0xFF000000u | ((uint)nr << 16) | ((uint)ng << 8) | (uint)nb;
    }

    /// <summary>
    /// Alpha-over composites a straight RGB color (sr, sg, sb, alpha256 in 0..256) onto a premultiplied BGRA32 pixel.
    /// Maintains the invariant 0 &lt;= R_p, G_p, B_p &lt;= A &lt;= 255.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static uint BlendPremulOver(uint dstPremul, int sr, int sg, int sb, int alpha256)
    {
        if (alpha256 <= 0)
        {
            return dstPremul;
        }

        int cr = sr < 0 ? 0 : (sr > 255 ? 255 : sr);
        int cg = sg < 0 ? 0 : (sg > 255 ? 255 : sg);
        int cb = sb < 0 ? 0 : (sb > 255 ? 255 : sb);

        if (alpha256 >= 256)
        {
            return 0xFF000000u | ((uint)cr << 16) | ((uint)cg << 8) | (uint)cb;
        }

        int sa = alpha256;
        int invA = 256 - sa;

        int da = (int)(dstPremul >> 24);
        int dr = (int)((dstPremul >> 16) & 0xFFu);
        int dg = (int)((dstPremul >> 8) & 0xFFu);
        int db = (int)(dstPremul & 0xFFu);

        int outA = sa + ((da * invA) >> 8);
        int outR = ((cr * sa) >> 8) + ((dr * invA) >> 8);
        int outG = ((cg * sa) >> 8) + ((dg * invA) >> 8);
        int outB = ((cb * sa) >> 8) + ((db * invA) >> 8);

        if (outA > 255) outA = 255;
        if (outR > outA) outR = outA;
        if (outG > outA) outG = outA;
        if (outB > outA) outB = outA;

        return ((uint)outA << 24) | ((uint)outR << 16) | ((uint)outG << 8) | (uint)outB;
    }

    /// <summary>
    /// Fast integer premultiplied alpha-over blit of one sprite pixel onto an opaque BGRA32 destination pixel.
    /// </summary>
    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static uint CompositePremulOverOpaque(uint dstOpaque, uint srcPremul)
    {
        int sa = (int)(srcPremul >> 24);
        if (sa <= 0)
        {
            return dstOpaque;
        }

        if (sa >= 255)
        {
            return srcPremul;
        }

        int invA = 256 - sa;
        int dr = (int)((dstOpaque >> 16) & 0xFFu);
        int dg = (int)((dstOpaque >> 8) & 0xFFu);
        int db = (int)(dstOpaque & 0xFFu);

        int sr = (int)((srcPremul >> 16) & 0xFFu);
        int sg = (int)((srcPremul >> 8) & 0xFFu);
        int sb = (int)(srcPremul & 0xFFu);

        int nr = sr + ((dr * invA) >> 8);
        int ng = sg + ((dg * invA) >> 8);
        int nb = sb + ((db * invA) >> 8);
        return 0xFF000000u | ((uint)nr << 16) | ((uint)ng << 8) | (uint)nb;
    }

    [MethodImpl(MethodImplOptions.AggressiveInlining)]
    public static uint BlendPacked(uint dst, uint src, int alpha256)
    {
        if (alpha256 <= 0)
        {
            return dst;
        }

        if (alpha256 >= 256)
        {
            return src;
        }

        int sb = (int)(src & 0xFFu);
        int sg = (int)((src >> 8) & 0xFFu);
        int sr = (int)((src >> 16) & 0xFFu);
        return BlendRgbPacked(dst, sr, sg, sb, alpha256);
    }

    public static void SwapEndianInPlace(Span<uint> pixels)
    {
        if (IsLittleEndian)
        {
            return;
        }

        for (int i = 0; i < pixels.Length; i++)
        {
            uint p = pixels[i];
            pixels[i] = ((p & 0xFFu) << 24) | (((p >> 8) & 0xFFu) << 16) | (((p >> 16) & 0xFFu) << 8) | 0xFFu;
        }
    }

    public static uint AddRgbClamped(uint dst, int dr, int dg, int db)
    {
        UnpackBgra(dst, out int r, out int g, out int b);
        return PackBgra(r + dr, g + dg, b + db);
    }

    public static void HsvToRgb(double hueDeg, double saturation, double value, out int r, out int g, out int b)
    {
        double h = NormalizeHue(hueDeg);
        double s = SanitizeRange(saturation, 0.0, 1.0, 0.0);
        double v = SanitizeRange(value, 0.0, 1.0, 0.0);

        if (s <= 0.0001)
        {
            int gray = (int)Math.Round(v * 255.0);
            r = gray;
            g = gray;
            b = gray;
            return;
        }

        double sector = h / 60.0;
        int i = (int)Math.Floor(sector);
        double f = sector - i;
        double p = v * (1.0 - s);
        double q = v * (1.0 - (s * f));
        double t = v * (1.0 - (s * (1.0 - f)));

        double rf;
        double gf;
        double bf;
        switch (i % 6)
        {
            case 0: rf = v; gf = t; bf = p; break;
            case 1: rf = q; gf = v; bf = p; break;
            case 2: rf = p; gf = v; bf = t; break;
            case 3: rf = p; gf = q; bf = v; break;
            case 4: rf = t; gf = p; bf = v; break;
            default: rf = v; gf = p; bf = q; break;
        }

        r = Math.Clamp((int)Math.Round(rf * 255.0), 0, 255);
        g = Math.Clamp((int)Math.Round(gf * 255.0), 0, 255);
        b = Math.Clamp((int)Math.Round(bf * 255.0), 0, 255);
    }

    public static uint HsvToBgra(double hueDeg, double saturation, double value)
    {
        HsvToRgb(hueDeg, saturation, value, out int r, out int g, out int b);
        return PackBgra(r, g, b);
    }

    public static double GetChannelHue(int channelIndex, double hueShiftDeg)
    {
        int idx = Math.Clamp(channelIndex, 0, 10);
        return NormalizeHue(ChannelBaseHues[idx] + hueShiftDeg);
    }

    public static void GetChannelPatchRgb(
        int channelIndex,
        double hueShiftDeg,
        double saturationBoost,
        double brightnessScale,
        out int r,
        out int g,
        out int b)
    {
        int idx = Math.Clamp(channelIndex, 0, 10);
        double hue = NormalizeHue(ChannelBaseHues[idx] + hueShiftDeg);
        double sat = Math.Clamp(ChannelBaseSaturations[idx] * (0.78 + (0.42 * saturationBoost)), 0.08, 0.68);
        double val = Math.Clamp(ChannelBaseValues[idx] * brightnessScale, 0.05, 0.78);
        HsvToRgb(hue, sat, val, out r, out g, out b);
    }

    public static void ComputeWeightedPoolColor(
        in MoleculePool pool,
        int dominantIndex,
        double hueShiftDeg,
        out double mixHue,
        out double purity)
    {
        double sumX = 0.0;
        double sumY = 0.0;
        int total = 0;
        int maxCount = 0;

        for (int i = 1; i <= 8; i++)
        {
            int count = pool.GetCount((FunctionalMoleculeKind)i);
            if (count <= 0)
            {
                continue;
            }

            total += count;
            if (count > maxCount)
            {
                maxCount = count;
            }

            double turns = (ChannelBaseHues[i] + hueShiftDeg) / 360.0;
            sumX += FastCosTurns(turns) * count;
            sumY += FastSinTurns(turns) * count;
        }

        if (total <= 0)
        {
            mixHue = GetChannelHue(dominantIndex, hueShiftDeg);
            purity = 0.0;
            return;
        }

        double mag = Math.Sqrt((sumX * sumX) + (sumY * sumY));
        if (mag < 0.001)
        {
            mixHue = GetChannelHue(dominantIndex, hueShiftDeg);
        }
        else
        {
            double angleRad = Math.Atan2(sumY, sumX);
            mixHue = NormalizeHue(angleRad * (180.0 / Math.PI));
        }

        double vectorPurity = Math.Clamp(mag / total, 0.0, 1.0);
        double dominanceRatio = (double)maxCount / total;
        int waste = Math.Max(0, pool.DamagedMolecule) + Math.Max(0, pool.SpentEnergyCarrier);
        double wasteDamp = 1.0 - (0.35 * Math.Clamp((double)waste / Math.Max(1, total + waste), 0.0, 1.0));
        purity = Math.Clamp(((0.55 * vectorPurity) + (0.45 * dominanceRatio)) * wasteDamp, 0.0, 1.0);
    }

    public static uint ComputeBackgroundSlate(double vignetteFactor, double intensity)
    {
        // E11 calm deep slate dark base: vignette corner #0E1319 (14,19,25) -> body #141A21..#1C242E (20,26,33..28,36,46).
        double t = Math.Clamp(vignetteFactor * (0.42 + (0.58 * intensity)), 0.0, 1.0);
        int r = 14 + (int)Math.Round(t * 14.0);
        int g = 19 + (int)Math.Round(t * 17.0);
        int b = 25 + (int)Math.Round(t * 21.0);
        return PackBgra(r, g, b);
    }

    public static void ComputeBackgroundSlateRgb(double vignetteFactor, double intensity, out int r, out int g, out int b)
    {
        double t = Math.Clamp(vignetteFactor * (0.42 + (0.58 * intensity)), 0.0, 1.0);
        r = 14 + (int)Math.Round(t * 14.0);
        g = 19 + (int)Math.Round(t * 17.0);
        b = 25 + (int)Math.Round(t * 21.0);
    }

    public static uint ComputeTileBaseColor(
        int dominantIndex,
        double mixHue,
        double purity,
        double densityNorm,
        double energyNorm,
        double waveFactor,
        double vignetteFactor,
        double intensity)
    {
        double baseVal = 0.13 + (0.045 * vignetteFactor);
        double densityBoost = (0.036 * densityNorm) + (0.030 * energyNorm) + (0.016 * waveFactor);
        double val = Math.Clamp((baseVal + densityBoost) * (0.72 + (0.36 * intensity)), 0.09, 0.28);

        double baseSat = dominantIndex > 0 ? ChannelBaseSaturations[Math.Clamp(dominantIndex, 1, 10)] : 0.18;
        double sat = Math.Clamp(
            (0.16 + (baseSat * 0.34) + (purity * 0.12) + (energyNorm * 0.06)) * (0.72 + (0.28 * intensity)),
            0.12,
            0.40);

        HsvToRgb(mixHue, sat, val, out int r, out int g, out int b);

        // Anchor tightly toward calm microscopy slate (#141A21-#1C242E).
        uint slate = ComputeBackgroundSlate(vignetteFactor, intensity);
        return BlendRgbPacked(slate, r, g, b, Math.Clamp((int)Math.Round(86 + (densityNorm * 58) + (intensity * 26)), 64, 176));
    }

    public static void ComputeFieldNodeRgb(
        in MoleculePool pool,
        int dominantIndex,
        double mixHue,
        double purity,
        double densityNorm,
        double energyNorm,
        double waveFactor,
        double vignetteFactor,
        double intensity,
        out int outR,
        out int outG,
        out int outB)
    {
        ComputeBackgroundSlateRgb(vignetteFactor, intensity, out int sr, out int sg, out int sb);

        double baseVal = 0.145 + (0.038 * vignetteFactor);
        double boost = (0.038 * densityNorm) + (0.032 * energyNorm) + (0.018 * waveFactor);
        double val = Math.Clamp((baseVal + boost) * (0.78 + (0.28 * intensity)), 0.10, 0.27);

        double baseSat = dominantIndex > 0 ? ChannelBaseSaturations[Math.Clamp(dominantIndex, 1, 10)] : 0.18;
        double sat = Math.Clamp(
            (0.16 + (baseSat * 0.32) + (purity * 0.12) + (energyNorm * 0.05)) * (0.74 + (0.26 * intensity)),
            0.11,
            0.38);

        HsvToRgb(mixHue, sat, val, out int mr, out int mg, out int mb);

        int waste = Math.Max(0, pool.DamagedMolecule) + Math.Max(0, pool.SpentEnergyCarrier);
        double wasteRatio = Math.Clamp((double)waste / Math.Max(1, pool.TotalCount), 0.0, 1.0);
        if (wasteRatio > 0.01)
        {
            // Slightly warm-mute areas with DM/SEC accumulation.
            int wr = 110;
            int wg = 99;
            int wb = 89;
            int wAlpha = (int)Math.Round(wasteRatio * 44.0);
            mr = mr + (((wr - mr) * wAlpha) >> 8);
            mg = mg + (((wg - mg) * wAlpha) >> 8);
            mb = mb + (((wb - mb) * wAlpha) >> 8);
        }

        int blendAlpha = Math.Clamp((int)Math.Round(72 + (densityNorm * 58) + (energyNorm * 34)), 56, 168);
        outR = sr + (((mr - sr) * blendAlpha) >> 8);
        outG = sg + (((mg - sg) * blendAlpha) >> 8);
        outB = sb + (((mb - sb) * blendAlpha) >> 8);
    }

    public static ColorMotif DeriveFallbackMotif(OrganismState organism, double hueShiftDeg)
    {
        MoleculePool pool = organism.InternalPool;
        if (organism.MembraneBarrierCount > 0)
        {
            pool = pool.AddCount(FunctionalMoleculeKind.AmphiphilicBarrier, organism.MembraneBarrierCount);
        }

        MacromoleculeMatrix? firstMatrix = null;
        if (organism.Macromolecules is { Count: > 0 } macros)
        {
            for (int j = 0; j < macros.Count; j++)
            {
                var matrix = macros[j];
                if (matrix is not null && matrix.Rows > 0 && matrix.Columns > 0)
                {
                    firstMatrix ??= matrix;
                    pool += matrix.GetMoleculeCost();
                }
            }
        }

        int dominant = (int)pool.GetDominantKind();
        ComputeWeightedPoolColor(in pool, dominant, hueShiftDeg, out double primaryHue, out double purity);
        double secondaryHue = NormalizeHue(primaryHue + 52.0 + (purity * 48.0));
        int symmetry = Math.Clamp(firstMatrix is null ? 4 : Math.Max(2, Math.Min(8, firstMatrix.Rows + firstMatrix.Columns)), 2, 8);
        double freq = firstMatrix is null ? 0.35 : Math.Clamp(0.20 + (0.12 * (firstMatrix.Rows + firstMatrix.Columns) * 0.5), 0.15, 0.90);
        PatternMode mode = (PatternMode)((Math.Abs(StableHash(organism.OrganismId)) + dominant) % 6);
        return new ColorMotif(primaryHue, secondaryHue, 0.55 + (purity * 0.25), 0.65, symmetry, freq, mode);
    }

    public static int StableHash(string? text)
    {
        if (string.IsNullOrEmpty(text))
        {
            return 0;
        }

        unchecked
        {
            uint hash = 2166136261u;
            for (int i = 0; i < text.Length; i++)
            {
                hash ^= text[i];
                hash *= 16777619u;
            }

            return (int)(hash & 0x7FFFFFFFu);
        }
    }
}
