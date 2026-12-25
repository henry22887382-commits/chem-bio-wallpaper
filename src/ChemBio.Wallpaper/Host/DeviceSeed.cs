using Microsoft.Win32;

namespace ChemBio.Wallpaper.Host;

// The world seed comes from this computer's device id: id -> 128-bit binary -> one 32-bit number.
internal static class DeviceSeed
{
    // Device ID shown in Windows Settings first, then the OS installation GUID.
    private static readonly (string Key, string Value)[] Sources =
    [
        (@"SOFTWARE\Microsoft\SQMClient", "MachineId"),
        (@"SOFTWARE\Microsoft\Cryptography", "MachineGuid"),
    ];

    public static int? TryCompute()
    {
        using var root = RegistryKey.OpenBaseKey(RegistryHive.LocalMachine, RegistryView.Registry64);
        foreach (var (keyPath, valueName) in Sources)
        {
            using var key = root.OpenSubKey(keyPath);
            if (Guid.TryParse(key?.GetValue(valueName) as string, out Guid id))
            {
                return Fold(id);
            }
        }

        return null;
    }

    // XOR of the four 32-bit words, so every bit of the id affects the seed.
    private static int Fold(Guid id)
    {
        byte[] bytes = id.ToByteArray();
        int seed = 0;
        for (int i = 0; i < bytes.Length; i += sizeof(int))
        {
            seed ^= BitConverter.ToInt32(bytes, i);
        }

        return seed;
    }
}
