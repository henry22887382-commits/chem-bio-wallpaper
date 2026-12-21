namespace ChemBio.Core.World;

/// <summary>
/// Fast, deterministic, state-serializable 64-bit PRNG (SplitMix64) so world snapshots
/// resume with bit-exact reproducibility across restarts.
/// </summary>
internal sealed class WorldRng
{
    private ulong _state;

    public WorldRng(int seed)
    {
        _state = unchecked((ulong)(long)seed * 0x9E3779B97F4A7C15UL) ^ 0xD1B54A32D192ED03UL;
        if (_state == 0)
        {
            _state = 0x2545F4914F6CDD1DUL;
        }
    }

    public WorldRng(ulong state)
    {
        _state = state == 0 ? 0x2545F4914F6CDD1DUL : state;
    }

    public ulong State
    {
        get => _state;
        set => _state = value == 0 ? 0x2545F4914F6CDD1DUL : value;
    }

    public ulong NextUInt64()
    {
        ulong z = _state = unchecked(_state + 0x9E3779B97F4A7C15UL);
        z = unchecked((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL);
        z = unchecked((z ^ (z >> 27)) * 0x94D049BB133111EBUL);
        return z ^ (z >> 31);
    }

    public double NextDouble() => (NextUInt64() >> 11) * (1.0 / (1UL << 53));

    public int NextInt(int maxExclusive)
    {
        if (maxExclusive <= 1)
        {
            return 0;
        }

        return (int)(NextUInt64() % (ulong)maxExclusive);
    }

    public int NextInt(int minInclusive, int maxExclusive)
    {
        if (maxExclusive <= minInclusive)
        {
            return minInclusive;
        }

        return minInclusive + NextInt(maxExclusive - minInclusive);
    }

    public void Shuffle(Span<int> items)
    {
        for (int i = items.Length - 1; i > 0; i--)
        {
            int j = NextInt(i + 1);
            (items[i], items[j]) = (items[j], items[i]);
        }
    }

    public int StochasticRound(double value)
    {
        if (!double.IsFinite(value) || value <= 0.0)
        {
            return 0;
        }

        int whole = (int)Math.Floor(value);
        double frac = value - whole;
        return frac > 0.0 && NextDouble() < frac ? whole + 1 : whole;
    }
}
