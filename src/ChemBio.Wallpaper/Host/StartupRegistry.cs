using Microsoft.Win32;

namespace ChemBio.Wallpaper.Host;

internal static class StartupRegistry
{
    private const string RunKeyPath = @"Software\Microsoft\Windows\CurrentVersion\Run";
    private const string ValueName = "ChemBioWallpaper";

    public static bool IsEnabled()
    {
        try
        {
            using RegistryKey? key = Registry.CurrentUser.OpenSubKey(RunKeyPath, writable: false);
            object? value = key?.GetValue(ValueName);
            return value is string str && !string.IsNullOrWhiteSpace(str);
        }
        catch (Exception ex)
        {
            HostLogger.Warn($"StartupRegistry.IsEnabled failed: {ex.Message}");
            return false;
        }
    }

    public static bool SetEnabled(bool enable)
    {
        try
        {
            using RegistryKey? key = Registry.CurrentUser.OpenSubKey(RunKeyPath, writable: true)
                ?? Registry.CurrentUser.CreateSubKey(RunKeyPath, writable: true);
            if (key is null)
            {
                HostLogger.Warn("StartupRegistry.SetEnabled could not open or create HKCU Run key.");
                return false;
            }

            if (enable)
            {
                string? exePath = Environment.ProcessPath;
                if (string.IsNullOrWhiteSpace(exePath))
                {
                    HostLogger.Warn("StartupRegistry.SetEnabled could not determine current executable path.");
                    return false;
                }

                string quoted = exePath.StartsWith('"') && exePath.EndsWith('"')
                    ? exePath
                    : $"\"{exePath}\"";
                key.SetValue(ValueName, quoted, RegistryValueKind.String);
                HostLogger.Info($"StartupRegistry enabled: {ValueName} = {quoted}");
            }
            else
            {
                key.DeleteValue(ValueName, throwOnMissingValue: false);
                HostLogger.Info($"StartupRegistry disabled: removed {ValueName}");
            }

            return true;
        }
        catch (Exception ex)
        {
            HostLogger.Error($"StartupRegistry.SetEnabled({enable}) failed.", ex);
            return false;
        }
    }
}
