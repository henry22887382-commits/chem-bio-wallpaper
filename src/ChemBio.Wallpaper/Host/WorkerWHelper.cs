using System.Runtime.InteropServices;
using System.Text;
using Drawing = System.Drawing;

namespace ChemBio.Wallpaper.Host;

internal enum DesktopPlacementMode
{
    ProgmanChild = 0,
    WorkerW = 1,
    BottomFallback = 2
}

internal readonly record struct DesktopPlacement(
    DesktopPlacementMode Mode,
    IntPtr ParentHwnd,
    IntPtr InsertAfterHwnd,
    IntPtr ProgmanHwnd,
    IntPtr ShellDefViewHwnd,
    IntPtr ChildWorkerWHwnd,
    string Diagnostics);

internal readonly record struct ChildWindowEntry(
    int Index,
    IntPtr Handle,
    string ClassName,
    Drawing.Rectangle Bounds,
    bool IsVisible);

internal interface IDesktopWindowApi
{
    IntPtr FindWindow(string className, string? windowName);
    IntPtr FindWindowEx(IntPtr parentAfter, IntPtr childAfter, string className, string? windowName);
    void SendSpawnWorkerW(IntPtr progman, IntPtr wParam, IntPtr lParam);
    IReadOnlyList<IntPtr> EnumTopLevelWindows();
    IReadOnlyList<IntPtr> GetChildWindowsInZOrder(IntPtr parent);
    string GetClassName(IntPtr hwnd);
    bool TryGetWindowRect(IntPtr hwnd, out Drawing.Rectangle rect);
    bool IsWindowVisible(IntPtr hwnd);
    uint GetWindowExStyle(IntPtr hwnd);
}

internal static class WorkerWHelper
{
    internal const uint WmSpawnWorkerW = 0x052C;
    internal const uint WsExNoRedirectionBitmap = 0x00200000;
    internal static readonly IntPtr HwndTop = IntPtr.Zero;
    internal static readonly IntPtr HwndBottom = new(1);

    public static DesktopPlacement ResolvePlacement() =>
        ResolvePlacement(Win32DesktopWindowApi.Instance);

    internal static DesktopPlacement ResolvePlacement(IDesktopWindowApi api)
    {
        ArgumentNullException.ThrowIfNull(api);

        IntPtr progman = api.FindWindow("Progman", null);
        if (progman == IntPtr.Zero)
        {
            return new DesktopPlacement(
                DesktopPlacementMode.BottomFallback,
                ParentHwnd: IntPtr.Zero,
                InsertAfterHwnd: HwndBottom,
                ProgmanHwnd: IntPtr.Zero,
                ShellDefViewHwnd: IntPtr.Zero,
                ChildWorkerWHwnd: IntPtr.Zero,
                Diagnostics: "Progman not found; falling back to HWND_BOTTOM top-level layered window.");
        }

        uint progmanExStyle = api.GetWindowExStyle(progman);
        bool hasNoRedirectionBitmap = (progmanExStyle & WsExNoRedirectionBitmap) != 0;

        // First wake with Win11 24H2-compatible (0xD, 1).
        api.SendSpawnWorkerW(progman, new IntPtr(0xD), new IntPtr(1));

        if (TryBuildProgmanChildPlacement(api, progman, hasNoRedirectionBitmap, allowSecondWake: true, out var progmanPlacement))
        {
            return progmanPlacement;
        }

        // Path B (Win10 / Win11 23H2): SHELLDLL_DefView is NOT a child of Progman.
        if (TryBuildTopLevelWorkerWPlacement(api, progman, hasNoRedirectionBitmap, out var workerPlacement, out string pathBNote))
        {
            return workerPlacement;
        }

        // Retry with classic (0, 0) wake message for older shell builds or delayed WorkerW creation.
        api.SendSpawnWorkerW(progman, IntPtr.Zero, IntPtr.Zero);

        if (TryBuildProgmanChildPlacement(api, progman, hasNoRedirectionBitmap, allowSecondWake: false, out progmanPlacement))
        {
            return progmanPlacement;
        }

        if (TryBuildTopLevelWorkerWPlacement(api, progman, hasNoRedirectionBitmap, out workerPlacement, out string pathBRetryNote))
        {
            return workerPlacement;
        }

        return new DesktopPlacement(
            DesktopPlacementMode.BottomFallback,
            ParentHwnd: IntPtr.Zero,
            InsertAfterHwnd: HwndBottom,
            ProgmanHwnd: progman,
            ShellDefViewHwnd: IntPtr.Zero,
            ChildWorkerWHwnd: IntPtr.Zero,
            Diagnostics: $"Progman=0x{progman.ToInt64():X} (exStyle=0x{progmanExStyle:X}, NoRedirection={hasNoRedirectionBitmap}) had no valid child SHELLDLL_DefView or top-level sibling WorkerW ({pathBNote}; retry: {pathBRetryNote}); using HWND_BOTTOM fallback.");
    }

    public static Drawing.Rectangle ComputeLocalBounds(Drawing.Rectangle virtualScreen, Func<Drawing.Point, Drawing.Point> screenToClient)
    {
        ArgumentNullException.ThrowIfNull(screenToClient);
        var topLeft = screenToClient(new Drawing.Point(virtualScreen.Left, virtualScreen.Top));
        return new Drawing.Rectangle(
            topLeft.X,
            topLeft.Y,
            Math.Max(1, virtualScreen.Width),
            Math.Max(1, virtualScreen.Height));
    }

    public static Drawing.Rectangle ComputeLocalBounds(Drawing.Rectangle virtualScreen, IntPtr parentHwnd)
    {
        int width = Math.Max(1, virtualScreen.Width);
        int height = Math.Max(1, virtualScreen.Height);
        if (parentHwnd == IntPtr.Zero)
        {
            return new Drawing.Rectangle(virtualScreen.Left, virtualScreen.Top, width, height);
        }

        return ComputeLocalBounds(virtualScreen, pt =>
        {
            var nativePt = new NativePoint { X = pt.X, Y = pt.Y };
            if (!ScreenToClient(parentHwnd, ref nativePt))
            {
                int err = HostLogger.CaptureLastError();
                HostLogger.LogWin32Call("ScreenToClient", succeeded: false, err, $"parent=0x{parentHwnd.ToInt64():X}, input=({pt.X},{pt.Y})");
                return pt;
            }

            return new Drawing.Point(nativePt.X, nativePt.Y);
        });
    }

    public static string FormatChildZOrder(
        IntPtr parentHwnd,
        IntPtr surfaceHwnd,
        IntPtr shellDefViewHwnd,
        IntPtr childWorkerWHwnd,
        out bool? orderVerified)
    {
        return FormatChildZOrder(Win32DesktopWindowApi.Instance, parentHwnd, surfaceHwnd, shellDefViewHwnd, childWorkerWHwnd, out orderVerified);
    }

    internal static string FormatChildZOrder(
        IDesktopWindowApi api,
        IntPtr parentHwnd,
        IntPtr surfaceHwnd,
        IntPtr shellDefViewHwnd,
        IntPtr childWorkerWHwnd,
        out bool? orderVerified)
    {
        orderVerified = null;
        if (parentHwnd == IntPtr.Zero)
        {
            return "parent=0x0 (top-level)";
        }

        var children = api.GetChildWindowsInZOrder(parentHwnd);
        var sb = new StringBuilder();
        sb.Append($"parent=0x{parentHwnd.ToInt64():X} children={children.Count}");

        int shellIndex = -1;
        int surfaceIndex = -1;
        int workerIndex = -1;

        for (int i = 0; i < children.Count; i++)
        {
            IntPtr child = children[i];
            string cls = api.GetClassName(child);
            bool vis = api.IsWindowVisible(child);
            api.TryGetWindowRect(child, out var rect);

            string tag = string.Empty;
            if (child == shellDefViewHwnd || string.Equals(cls, "SHELLDLL_DefView", StringComparison.Ordinal))
            {
                tag += " [SHELLDLL_DefView]";
                if (shellIndex < 0)
                {
                    shellIndex = i;
                }
            }

            if (child == surfaceHwnd)
            {
                tag += " [ChemBioSurface]";
                surfaceIndex = i;
            }

            if (child == childWorkerWHwnd || (child != surfaceHwnd && string.Equals(cls, "WorkerW", StringComparison.Ordinal)))
            {
                tag += " [ChildWorkerW]";
                if (workerIndex < 0 && (shellIndex < 0 || i > shellIndex))
                {
                    workerIndex = i;
                }
            }

            sb.AppendLine();
            sb.Append($"  [{i}] 0x{child.ToInt64():X} class='{cls}' visible={vis} rect=({rect.Left},{rect.Top},{rect.Width}x{rect.Height}){tag}");
        }

        if (surfaceIndex >= 0 && shellIndex >= 0)
        {
            bool afterShell = surfaceIndex > shellIndex;
            bool beforeWorker = workerIndex < 0 || surfaceIndex < workerIndex;
            orderVerified = afterShell && beforeWorker;
            sb.AppendLine();
            sb.Append($"  ZOrderCheck: shellIdx={shellIndex}, surfaceIdx={surfaceIndex}, workerIdx={workerIndex}, verified={orderVerified.Value}");
        }

        return sb.ToString();
    }

    public static void RefreshDesktop(DesktopPlacement placement)
    {
        try
        {
            const uint rdwFlags = RdwInvalidate | RdwErase | RdwFrame | RdwAllChildren | RdwUpdateNow;

            if (placement.ChildWorkerWHwnd != IntPtr.Zero)
            {
                _ = InvalidateRect(placement.ChildWorkerWHwnd, IntPtr.Zero, true);
                bool ok = RedrawWindow(placement.ChildWorkerWHwnd, IntPtr.Zero, IntPtr.Zero, rdwFlags);
                if (!ok)
                {
                    HostLogger.LogWin32Call("RedrawWindow(childWorkerW)", false, HostLogger.CaptureLastError());
                }
            }

            if (placement.ParentHwnd != IntPtr.Zero && placement.ParentHwnd != placement.ChildWorkerWHwnd)
            {
                _ = InvalidateRect(placement.ParentHwnd, IntPtr.Zero, true);
                bool ok = RedrawWindow(placement.ParentHwnd, IntPtr.Zero, IntPtr.Zero, rdwFlags);
                if (!ok)
                {
                    HostLogger.LogWin32Call("RedrawWindow(parentHwnd)", false, HostLogger.CaptureLastError());
                }
            }

            if (placement.ProgmanHwnd != IntPtr.Zero &&
                placement.ProgmanHwnd != placement.ParentHwnd &&
                placement.ProgmanHwnd != placement.ChildWorkerWHwnd)
            {
                _ = InvalidateRect(placement.ProgmanHwnd, IntPtr.Zero, true);
                bool ok = RedrawWindow(placement.ProgmanHwnd, IntPtr.Zero, IntPtr.Zero, rdwFlags);
                if (!ok)
                {
                    HostLogger.LogWin32Call("RedrawWindow(progman)", false, HostLogger.CaptureLastError());
                }
            }
        }
        catch (Exception ex)
        {
            HostLogger.Warn($"RefreshDesktop exception: {ex.Message}");
        }
    }

    private static bool TryBuildProgmanChildPlacement(
        IDesktopWindowApi api,
        IntPtr progman,
        bool hasNoRedirectionBitmap,
        bool allowSecondWake,
        out DesktopPlacement placement)
    {
        IntPtr shellDefView = api.FindWindowEx(progman, IntPtr.Zero, "SHELLDLL_DefView", null);
        if (shellDefView == IntPtr.Zero)
        {
            placement = default;
            return false;
        }

        // E3: NEVER call FindWindowEx(IntPtr.Zero, progman, "WorkerW", null) when SHELLDLL_DefView is inside Progman!
        IntPtr childWorkerW = FindChildWorkerW(api, progman, shellDefView);
        if (childWorkerW == IntPtr.Zero && allowSecondWake)
        {
            api.SendSpawnWorkerW(progman, IntPtr.Zero, IntPtr.Zero);
            childWorkerW = FindChildWorkerW(api, progman, shellDefView);
        }

        // Insert immediately behind SHELLDLL_DefView (and therefore ahead of childWorkerW).
        string diag =
            $"Path A (ProgmanChild): Progman=0x{progman.ToInt64():X}, SHELLDLL_DefView=0x{shellDefView.ToInt64():X}, " +
            $"ChildWorkerW=0x{childWorkerW.ToInt64():X}, NoRedirectionBitmap={hasNoRedirectionBitmap}";

        placement = new DesktopPlacement(
            DesktopPlacementMode.ProgmanChild,
            ParentHwnd: progman,
            InsertAfterHwnd: shellDefView,
            ProgmanHwnd: progman,
            ShellDefViewHwnd: shellDefView,
            ChildWorkerWHwnd: childWorkerW,
            Diagnostics: diag);
        return true;
    }

    private static IntPtr FindChildWorkerW(IDesktopWindowApi api, IntPtr progman, IntPtr shellDefView)
    {
        var children = api.GetChildWindowsInZOrder(progman);
        bool passedShell = false;
        IntPtr firstAnyWorkerW = IntPtr.Zero;

        foreach (IntPtr child in children)
        {
            if (child == shellDefView)
            {
                passedShell = true;
                continue;
            }

            if (string.Equals(api.GetClassName(child), "WorkerW", StringComparison.Ordinal))
            {
                if (passedShell)
                {
                    return child;
                }

                if (firstAnyWorkerW == IntPtr.Zero)
                {
                    firstAnyWorkerW = child;
                }
            }
        }

        return firstAnyWorkerW;
    }

    private static bool TryBuildTopLevelWorkerWPlacement(
        IDesktopWindowApi api,
        IntPtr progman,
        bool hasNoRedirectionBitmap,
        out DesktopPlacement placement,
        out string note)
    {
        var topLevel = api.EnumTopLevelWindows();
        foreach (IntPtr host in topLevel)
        {
            IntPtr shellDefView = api.FindWindowEx(host, IntPtr.Zero, "SHELLDLL_DefView", null);
            if (shellDefView == IntPtr.Zero)
            {
                continue;
            }

            IntPtr workerW = api.FindWindowEx(IntPtr.Zero, host, "WorkerW", null);
            if (workerW == IntPtr.Zero)
            {
                note = $"found SHELLDLL_DefView under host=0x{host.ToInt64():X}, but sibling WorkerW was 0";
                placement = default;
                return false;
            }

            if (!api.TryGetWindowRect(workerW, out var rect) || rect.Width <= 0 || rect.Height <= 0)
            {
                note = $"found sibling WorkerW=0x{workerW.ToInt64():X} under host=0x{host.ToInt64():X}, but rect was {rect.Width}x{rect.Height}";
                placement = default;
                return false;
            }

            string diag =
                $"Path B (Top-level WorkerW): Progman=0x{progman.ToInt64():X}, ShellHost=0x{host.ToInt64():X}, " +
                $"SHELLDLL_DefView=0x{shellDefView.ToInt64():X}, WorkerW=0x{workerW.ToInt64():X} ({rect.Width}x{rect.Height}), " +
                $"NoRedirectionBitmap={hasNoRedirectionBitmap}";

            placement = new DesktopPlacement(
                DesktopPlacementMode.WorkerW,
                ParentHwnd: workerW,
                InsertAfterHwnd: HwndTop,
                ProgmanHwnd: progman,
                ShellDefViewHwnd: shellDefView,
                ChildWorkerWHwnd: workerW,
                Diagnostics: diag);
            note = "ok";
            return true;
        }

        note = "no top-level window hosting SHELLDLL_DefView found";
        placement = default;
        return false;
    }

    private sealed class Win32DesktopWindowApi : IDesktopWindowApi
    {
        public static readonly Win32DesktopWindowApi Instance = new();

        public IntPtr FindWindow(string className, string? windowName) =>
            NativeFindWindowW(className, windowName);

        public IntPtr FindWindowEx(IntPtr parentAfter, IntPtr childAfter, string className, string? windowName) =>
            NativeFindWindowExW(parentAfter, childAfter, className, windowName);

        public void SendSpawnWorkerW(IntPtr progman, IntPtr wParam, IntPtr lParam)
        {
            IntPtr ret = SendMessageTimeoutW(
                progman,
                WmSpawnWorkerW,
                wParam,
                lParam,
                SmtoNormal,
                1000,
                out IntPtr result);
            int err = HostLogger.CaptureLastError();
            HostLogger.Info(
                $"SendMessageTimeout(0x052C, wParam=0x{wParam.ToInt64():X}, lParam=0x{lParam.ToInt64():X}) " +
                $"-> ret={ret}, out=0x{result.ToInt64():X}, lastError={err}");
        }

        public IReadOnlyList<IntPtr> EnumTopLevelWindows()
        {
            var windows = new List<IntPtr>(64);
            EnumWindows((hwnd, _) =>
            {
                windows.Add(hwnd);
                return true;
            }, IntPtr.Zero);
            return windows;
        }

        public IReadOnlyList<IntPtr> GetChildWindowsInZOrder(IntPtr parent)
        {
            var children = new List<IntPtr>(16);
            if (parent == IntPtr.Zero)
            {
                return children;
            }

            IntPtr child = GetWindow(parent, GwChild);
            int guard = 0;
            while (child != IntPtr.Zero && guard < 1024)
            {
                children.Add(child);
                child = GetWindow(child, GwHwndNext);
                guard++;
            }

            return children;
        }

        public string GetClassName(IntPtr hwnd)
        {
            if (hwnd == IntPtr.Zero)
            {
                return string.Empty;
            }

            var sb = new StringBuilder(256);
            int len = GetClassNameW(hwnd, sb, sb.Capacity);
            return len > 0 ? sb.ToString(0, len) : string.Empty;
        }

        public bool TryGetWindowRect(IntPtr hwnd, out Drawing.Rectangle rect)
        {
            if (GetWindowRect(hwnd, out NativeRect nr))
            {
                rect = Drawing.Rectangle.FromLTRB(nr.Left, nr.Top, nr.Right, nr.Bottom);
                return true;
            }

            rect = Drawing.Rectangle.Empty;
            return false;
        }

        public bool IsWindowVisible(IntPtr hwnd) => NativeIsWindowVisible(hwnd);

        public uint GetWindowExStyle(IntPtr hwnd)
        {
            IntPtr value = IntPtr.Size == 8
                ? GetWindowLongPtrW(hwnd, GwlExStyle)
                : new IntPtr(GetWindowLongW(hwnd, GwlExStyle));
            return unchecked((uint)value.ToInt64());
        }
    }

    private const uint SmtoNormal = 0x0000;
    private const uint GwChild = 5;
    private const uint GwHwndNext = 2;
    private const int GwlExStyle = -20;

    private const uint RdwInvalidate = 0x0001;
    private const uint RdwErase = 0x0004;
    private const uint RdwAllChildren = 0x0080;
    private const uint RdwUpdateNow = 0x0100;
    private const uint RdwFrame = 0x0400;

    [StructLayout(LayoutKind.Sequential)]
    private struct NativePoint
    {
        public int X;
        public int Y;
    }

    [StructLayout(LayoutKind.Sequential)]
    private struct NativeRect
    {
        public int Left;
        public int Top;
        public int Right;
        public int Bottom;
    }

    private delegate bool EnumWindowsProc(IntPtr hwnd, IntPtr lParam);

    [DllImport("user32.dll", EntryPoint = "FindWindowW", CharSet = CharSet.Unicode, SetLastError = true)]
    private static extern IntPtr NativeFindWindowW(string lpClassName, string? lpWindowName);

    [DllImport("user32.dll", EntryPoint = "FindWindowExW", CharSet = CharSet.Unicode, SetLastError = true)]
    private static extern IntPtr NativeFindWindowExW(IntPtr hWndParent, IntPtr hWndChildAfter, string lpszClass, string? lpszWindow);

    [DllImport("user32.dll", SetLastError = true)]
    private static extern IntPtr SendMessageTimeoutW(
        IntPtr hWnd,
        uint msg,
        IntPtr wParam,
        IntPtr lParam,
        uint fuFlags,
        uint uTimeout,
        out IntPtr lpdwResult);

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool EnumWindows(EnumWindowsProc lpEnumFunc, IntPtr lParam);

    [DllImport("user32.dll", SetLastError = true)]
    private static extern IntPtr GetWindow(IntPtr hWnd, uint uCmd);

    [DllImport("user32.dll", CharSet = CharSet.Unicode, SetLastError = true)]
    private static extern int GetClassNameW(IntPtr hWnd, StringBuilder lpClassName, int nMaxCount);

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool GetWindowRect(IntPtr hWnd, out NativeRect lpRect);

    [DllImport("user32.dll", EntryPoint = "IsWindowVisible")]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool NativeIsWindowVisible(IntPtr hWnd);

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool ScreenToClient(IntPtr hWnd, ref NativePoint lpPoint);

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool InvalidateRect(IntPtr hWnd, IntPtr lpRect, [MarshalAs(UnmanagedType.Bool)] bool bErase);

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool RedrawWindow(IntPtr hWnd, IntPtr lprcUpdate, IntPtr hrgnUpdate, uint flags);

    [DllImport("user32.dll", SetLastError = true)]
    private static extern IntPtr GetWindowLongPtrW(IntPtr hWnd, int nIndex);

    [DllImport("user32.dll", SetLastError = true)]
    private static extern int GetWindowLongW(IntPtr hWnd, int nIndex);
}
