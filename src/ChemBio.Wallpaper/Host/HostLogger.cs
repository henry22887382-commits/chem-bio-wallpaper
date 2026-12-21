using System.IO;
using System.Runtime.InteropServices;
using System.Text;

namespace ChemBio.Wallpaper.Host;

internal static class HostLogger
{
    private static readonly object Sync = new();
    private static string? s_appDataDirOverride;

    public static string AppDataDirectory
    {
        get
        {
            if (!string.IsNullOrWhiteSpace(s_appDataDirOverride))
            {
                return s_appDataDirOverride;
            }

            string localAppData = Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData);
            if (string.IsNullOrWhiteSpace(localAppData))
            {
                localAppData = AppContext.BaseDirectory;
            }

            return Path.Combine(localAppData, "ChemBioWallpaper");
        }
    }

    public static string LogPath => Path.Combine(AppDataDirectory, "host.log");

    public static string AutosavePath => Path.Combine(AppDataDirectory, "autosave.json");

    internal static void SetAppDataDirectoryOverrideForTest(string? directory)
    {
        lock (Sync)
        {
            s_appDataDirOverride = directory;
        }
    }

    public static void Info(string message) => Write("INFO", message);

    public static void Warn(string message) => Write("WARN", message);

    public static void Error(string message, Exception? exception = null)
    {
        if (exception is null)
        {
            Write("ERROR", message);
            return;
        }

        Write("ERROR", $"{message}{Environment.NewLine}{exception}");
    }

    public static void LogWin32Call(string apiName, bool succeeded, int lastError, string? details = null)
    {
        string level = succeeded ? "INFO" : "WARN";
        string suffix = string.IsNullOrEmpty(details) ? string.Empty : $" | {details}";
        Write(level, $"Win32 {apiName}: ok={succeeded}, lastError={lastError}{suffix}");
    }

    public static void LogWin32HandleCall(string apiName, IntPtr handle, int lastError, string? details = null)
    {
        bool ok = handle != IntPtr.Zero || lastError == 0;
        string level = ok ? "INFO" : "WARN";
        string suffix = string.IsNullOrEmpty(details) ? string.Empty : $" | {details}";
        Write(level, $"Win32 {apiName}: result=0x{handle.ToInt64():X}, lastError={lastError}{suffix}");
    }

    public static int CaptureLastError() => Marshal.GetLastPInvokeError();

    private static void Write(string level, string message)
    {
        try
        {
            lock (Sync)
            {
                string dir = AppDataDirectory;
                Directory.CreateDirectory(dir);
                string line = $"[{DateTimeOffset.Now:yyyy-MM-dd HH:mm:ss.fff zzz}] [{level}] {message}{Environment.NewLine}";
                File.AppendAllText(LogPath, line, Encoding.UTF8);
            }
        }
        catch
        {
            // Logging must never crash the wallpaper host.
        }
    }
}
