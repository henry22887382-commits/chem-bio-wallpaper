using System.Runtime.InteropServices;
using ChemBio.Core.Contracts;
using Drawing = System.Drawing;

namespace ChemBio.Wallpaper.Host;

/// <summary>
/// Pure Win32 click-through layered surface window enforcing E3 &amp; E5:
/// 1) Always CreateWindowExW with hWndParent = IntPtr.Zero and WS_POPUP | WS_CLIPCHILDREN (NO WS_VISIBLE).
/// 2) When ParentHwnd != IntPtr.Zero, switch GWL_STYLE to WS_CHILD | WS_CLIPCHILDREN (NO WS_VISIBLE), then SetParent.
/// 3) SetLayeredWindowAttributes(hwnd, 0, 255, LWA_ALPHA).
/// 4) SetWindowPos(..., SWP_NOACTIVATE | SWP_FRAMECHANGED | SWP_SHOWWINDOW) + ShowWindow(hwnd, SW_SHOWNA).
/// 5) Commit pixels via InvalidateRect + RedrawWindow(RDW_INVALIDATE | RDW_UPDATENOW | RDW_FRAME) -> WM_PAINT.
/// </summary>
internal sealed class WallpaperSurfaceWindow : IDisposable
{
    private const string WindowClassName = "ChemBioWallpaperSurfaceWindow_V1";

    internal const uint WsPopup = 0x80000000;
    internal const uint WsChild = 0x40000000;
    internal const uint WsVisible = 0x10000000;
    internal const uint WsClipChildren = 0x02000000;

    internal const uint WsExTransparent = 0x00000020;
    internal const uint WsExToolWindow = 0x00000080;
    internal const uint WsExLayered = 0x00080000;
    internal const uint WsExNoActivate = 0x08000000;
    internal const uint RequiredExStyle = WsExLayered | WsExTransparent | WsExNoActivate | WsExToolWindow;

    private const int GwlStyle = -16;
    private const int GwlExStyle = -20;
    private const uint GaParent = 1;
    private const uint LwaAlpha = 0x00000002;

    private const uint SwpNoActivate = 0x0010;
    private const uint SwpFrameChanged = 0x0020;
    private const uint SwpShowWindow = 0x0040;
    private const int SwShowNa = 8;

    private const uint RdwInvalidate = 0x0001;
    private const uint RdwUpdateNow = 0x0100;
    private const uint RdwFrame = 0x0400;

    private const uint WmDestroy = 0x0002;
    private const uint WmPaint = 0x000F;
    private const uint WmEraseBkgnd = 0x0014;
    private const uint WmMouseActivate = 0x0021;
    private const uint WmDisplayChange = 0x007E;
    private const uint WmNcHitTest = 0x0084;

    private const int HtTransparent = -1;
    private const int MaNoActivate = 3;

    private const uint CsHRedraw = 0x0002;
    private const uint CsVRedraw = 0x0001;
    private const uint DibRgbColors = 0;
    private const uint BiRgb = 0;
    private const int ColorOnColor = 3;
    private const uint SrcCopy = 0x00CC0020;

    private static readonly object ClassLock = new();
    private static readonly WndProcDelegate SharedWndProc = StaticWndProc;
    private static readonly Dictionary<IntPtr, WallpaperSurfaceWindow> ActiveWindows = new();
    private static bool s_classRegistered;

    private readonly object _frameLock = new();
    private readonly int _ownerThreadId;

    private byte[] _frameBuffer = [];
    private int _frameWidth;
    private int _frameHeight;
    private int _frameStride;
    private bool _placeholderDrawn;
    private bool _loggedFirstRedraw;
    private bool _loggedFirstPaint;
    private volatile bool _displayChanged;
    private bool _disposed;

    public IntPtr Handle { get; private set; }
    public DesktopPlacement Placement { get; private set; }
    public Drawing.Rectangle VirtualBounds { get; private set; }
    public Drawing.Rectangle LocalBounds { get; private set; }
    public bool IsDisposed => _disposed;
    public int PaintCount { get; private set; }
    public bool? ZOrderVerified { get; private set; }
    public bool LastSetLayeredResult { get; private set; }
    public bool LastSetWindowPosResult { get; private set; }
    public bool LastShowWindowResult { get; private set; }
    public bool LastRedrawWindowResult { get; private set; }
    public IntPtr LastSetParentResult { get; private set; }
    public uint CurrentStyle => Handle == IntPtr.Zero ? 0 : unchecked((uint)GetWindowLongPtrCompat(Handle, GwlStyle).ToInt64());
    public uint CurrentExStyle => Handle == IntPtr.Zero ? 0 : unchecked((uint)GetWindowLongPtrCompat(Handle, GwlExStyle).ToInt64());
    public bool IsWindowVisibleNow => Handle != IntPtr.Zero && IsWindowVisible(Handle);
    public bool HasLayeredExStyle => (CurrentExStyle & WsExLayered) != 0;

    public WallpaperSurfaceWindow(DesktopPlacement placement, Drawing.Rectangle virtualBounds)
    {
        _ownerThreadId = Environment.CurrentManagedThreadId;
        Placement = placement;
        VirtualBounds = new Drawing.Rectangle(
            virtualBounds.Left,
            virtualBounds.Top,
            Math.Max(1, virtualBounds.Width),
            Math.Max(1, virtualBounds.Height));

        EnsureBufferAllocated(VirtualBounds.Width, VirtualBounds.Height);
        FillPlaceholderBuffer(_frameBuffer, _frameWidth, _frameHeight, _frameStride);
        _placeholderDrawn = true;

        HostLogger.Info($"Creating WallpaperSurfaceWindow: {placement.Diagnostics}");
        EnsureWindowClassRegistered();

        // E5 Step 1: ALWAYS CreateWindowExW with hWndParent = IntPtr.Zero and WS_POPUP | WS_CLIPCHILDREN (NO WS_VISIBLE).
        IntPtr hInstance = GetModuleHandleW(null);
        uint initialStyle = WsPopup | WsClipChildren;
        uint exStyle = RequiredExStyle;

        SetLastError(0);
        IntPtr hwnd = CreateWindowExW(
            exStyle,
            WindowClassName,
            "ChemBioWallpaperSurface",
            initialStyle,
            VirtualBounds.Left,
            VirtualBounds.Top,
            VirtualBounds.Width,
            VirtualBounds.Height,
            IntPtr.Zero,
            IntPtr.Zero,
            hInstance,
            IntPtr.Zero);
        int createErr = HostLogger.CaptureLastError();
        HostLogger.LogWin32HandleCall(
            "CreateWindowExW",
            hwnd,
            createErr,
            $"hWndParent=0x0, style=0x{initialStyle:X}, exStyle=0x{exStyle:X}, bounds=({VirtualBounds.Left},{VirtualBounds.Top},{VirtualBounds.Width}x{VirtualBounds.Height})");

        if (hwnd == IntPtr.Zero)
        {
            throw new InvalidOperationException($"CreateWindowExW failed for wallpaper surface window (lastError={createErr}).");
        }

        Handle = hwnd;
        lock (ClassLock)
        {
            ActiveWindows[hwnd] = this;
        }

        try
        {
            IntPtr actualParent = IntPtr.Zero;
            IntPtr insertAfter = placement.InsertAfterHwnd;

            // E5 Step 2: When ParentHwnd != 0, switch GWL_STYLE to WS_CHILD | WS_CLIPCHILDREN (NO WS_VISIBLE), THEN SetParent.
            if (placement.ParentHwnd != IntPtr.Zero)
            {
                uint childStyle = WsChild | WsClipChildren;
                SetLastError(0);
                IntPtr prevStyle = SetWindowLongPtrCompat(hwnd, GwlStyle, new IntPtr(unchecked((int)childStyle)));
                int styleErr = HostLogger.CaptureLastError();
                HostLogger.LogWin32HandleCall(
                    "SetWindowLongPtr(GWL_STYLE->WS_CHILD|WS_CLIPCHILDREN)",
                    prevStyle,
                    styleErr,
                    $"newStyle=0x{childStyle:X}, hasWsVisible={(childStyle & WsVisible) != 0}");

                SetLastError(0);
                IntPtr prevParent = SetParent(hwnd, placement.ParentHwnd);
                int setParentErr = HostLogger.CaptureLastError();
                LastSetParentResult = prevParent;

                actualParent = GetAncestor(hwnd, GaParent);
                bool parentOk = actualParent == placement.ParentHwnd;
                HostLogger.LogWin32Call(
                    "SetParent",
                    parentOk,
                    setParentErr,
                    $"target=0x{placement.ParentHwnd.ToInt64():X}, prevParent=0x{prevParent.ToInt64():X}, actualParent=0x{actualParent.ToInt64():X}");

                if (!parentOk)
                {
                    // Graceful degradation to Path C top-level HWND_BOTTOM layered window.
                    HostLogger.Warn("SetParent did not attach to expected parent; degrading to HWND_BOTTOM top-level fallback.");
                    SetLastError(0);
                    IntPtr restored = SetWindowLongPtrCompat(hwnd, GwlStyle, new IntPtr(unchecked((int)initialStyle)));
                    int restoreErr = HostLogger.CaptureLastError();
                    HostLogger.LogWin32HandleCall("SetWindowLongPtr(restore WS_POPUP)", restored, restoreErr);

                    Placement = placement with
                    {
                        Mode = DesktopPlacementMode.BottomFallback,
                        ParentHwnd = IntPtr.Zero,
                        InsertAfterHwnd = WorkerWHelper.HwndBottom,
                        Diagnostics = placement.Diagnostics + " -> degraded to BottomFallback after SetParent failure."
                    };
                    actualParent = IntPtr.Zero;
                    insertAfter = WorkerWHelper.HwndBottom;
                }
            }

            // Compute target coordinates in parent client space (supports negative multi-monitor origins).
            LocalBounds = WorkerWHelper.ComputeLocalBounds(VirtualBounds, actualParent);

            // E5 Step 3: SetLayeredWindowAttributes(hwnd, 0, 255, LWA_ALPHA) for DWM compositing (incl. WS_EX_NOREDIRECTIONBITMAP).
            SetLastError(0);
            bool layeredOk = SetLayeredWindowAttributes(hwnd, 0, 255, LwaAlpha);
            int layeredErr = HostLogger.CaptureLastError();
            LastSetLayeredResult = layeredOk;
            HostLogger.LogWin32Call("SetLayeredWindowAttributes", layeredOk, layeredErr, "alpha=255, flags=LWA_ALPHA");

            // Confirm WS_VISIBLE is still 0 right before SWP_SHOWWINDOW (E5.2).
            uint styleBeforeShow = unchecked((uint)GetWindowLongPtrCompat(hwnd, GwlStyle).ToInt64());
            uint exStyleBeforeShow = unchecked((uint)GetWindowLongPtrCompat(hwnd, GwlExStyle).ToInt64());
            HostLogger.Info(
                $"Pre-show style check: style=0x{styleBeforeShow:X} (WS_VISIBLE={(styleBeforeShow & WsVisible) != 0}), " +
                $"exStyle=0x{exStyleBeforeShow:X} (WS_EX_LAYERED={(exStyleBeforeShow & WsExLayered) != 0}), " +
                $"localBounds=({LocalBounds.Left},{LocalBounds.Top},{LocalBounds.Width}x{LocalBounds.Height}), " +
                $"insertAfter=0x{insertAfter.ToInt64():X}");

            // E5 Step 4: SetWindowPos(..., SWP_NOACTIVATE | SWP_FRAMECHANGED | SWP_SHOWWINDOW) then ShowWindow(hwnd, SW_SHOWNA).
            SetLastError(0);
            bool swpOk = SetWindowPos(
                hwnd,
                insertAfter,
                LocalBounds.Left,
                LocalBounds.Top,
                LocalBounds.Width,
                LocalBounds.Height,
                SwpNoActivate | SwpFrameChanged | SwpShowWindow);
            int swpErr = HostLogger.CaptureLastError();
            LastSetWindowPosResult = swpOk;
            HostLogger.LogWin32Call(
                "SetWindowPos(SWP_SHOWWINDOW)",
                swpOk,
                swpErr,
                $"insertAfter=0x{insertAfter.ToInt64():X}, rect=({LocalBounds.Left},{LocalBounds.Top},{LocalBounds.Width}x{LocalBounds.Height})");

            SetLastError(0);
            bool showPrevVisible = ShowWindow(hwnd, SwShowNa);
            int showErr = HostLogger.CaptureLastError();
            LastShowWindowResult = showPrevVisible;
            HostLogger.Info($"Win32 ShowWindow(SW_SHOWNA): prevVisible={showPrevVisible}, lastError={showErr}");

            // Initial WM_PAINT commit so DWM has an initial layered frame immediately.
            TriggerRedraw(forceLog: true);

            // E5 Step 4 verification: log final visibility, styles, bounds, and Progman Z-order.
            LogPostAttachDiagnostics(hwnd, actualParent);
        }
        catch
        {
            Dispose();
            throw;
        }
    }

    public bool ConsumeDisplayChangedFlag()
    {
        if (!_displayChanged)
        {
            return false;
        }

        _displayChanged = false;
        return true;
    }

    public void UpdateBounds(Drawing.Rectangle virtualBounds)
    {
        if (_disposed || Handle == IntPtr.Zero)
        {
            return;
        }

        var normalized = new Drawing.Rectangle(
            virtualBounds.Left,
            virtualBounds.Top,
            Math.Max(1, virtualBounds.Width),
            Math.Max(1, virtualBounds.Height));
        if (normalized == VirtualBounds)
        {
            return;
        }

        VirtualBounds = normalized;
        IntPtr actualParent = GetAncestor(Handle, GaParent);
        if (Placement.ParentHwnd == IntPtr.Zero)
        {
            actualParent = IntPtr.Zero;
        }

        LocalBounds = WorkerWHelper.ComputeLocalBounds(VirtualBounds, actualParent);
        IntPtr insertAfter = Placement.Mode == DesktopPlacementMode.BottomFallback
            ? WorkerWHelper.HwndBottom
            : Placement.InsertAfterHwnd;

        SetLastError(0);
        bool ok = SetWindowPos(
            Handle,
            insertAfter,
            LocalBounds.Left,
            LocalBounds.Top,
            LocalBounds.Width,
            LocalBounds.Height,
            SwpNoActivate | SwpFrameChanged | SwpShowWindow);
        int err = HostLogger.CaptureLastError();
        LastSetWindowPosResult = ok;
        HostLogger.LogWin32Call(
            "SetWindowPos(UpdateBounds)",
            ok,
            err,
            $"virtual=({VirtualBounds.Left},{VirtualBounds.Top},{VirtualBounds.Width}x{VirtualBounds.Height}), local=({LocalBounds.Left},{LocalBounds.Top},{LocalBounds.Width}x{LocalBounds.Height})");
    }

    public void PresentFrame(IBgraFrameProvider? frameProvider, int fallbackWidth, int fallbackHeight)
    {
        if (_disposed || Handle == IntPtr.Zero)
        {
            return;
        }

        lock (_frameLock)
        {
            if (frameProvider is not null && frameProvider.FrameWidth > 0 && frameProvider.FrameHeight > 0)
            {
                EnsureBufferAllocated(frameProvider.FrameWidth, frameProvider.FrameHeight);
                bool copied = frameProvider.TryCopyBgra32(_frameBuffer, _frameStride);
                if (copied)
                {
                    _placeholderDrawn = false;
                }
            }
            else
            {
                int w = Math.Max(1, fallbackWidth);
                int h = Math.Max(1, fallbackHeight);
                bool resized = EnsureBufferAllocated(w, h);
                if (resized || !_placeholderDrawn)
                {
                    FillPlaceholderBuffer(_frameBuffer, _frameWidth, _frameHeight, _frameStride);
                    _placeholderDrawn = true;
                }
            }
        }

        TriggerRedraw(forceLog: false);
    }

    public void Dispose()
    {
        if (_disposed)
        {
            return;
        }

        _disposed = true;
        IntPtr hwnd = Handle;
        Handle = IntPtr.Zero;

        if (hwnd != IntPtr.Zero)
        {
            lock (ClassLock)
            {
                ActiveWindows.Remove(hwnd);
            }

            if (Environment.CurrentManagedThreadId == _ownerThreadId)
            {
                SetLastError(0);
                bool destroyed = DestroyWindow(hwnd);
                int err = HostLogger.CaptureLastError();
                HostLogger.LogWin32Call("DestroyWindow", destroyed, err, $"hwnd=0x{hwnd.ToInt64():X}");
            }
            else
            {
                HostLogger.Warn($"WallpaperSurfaceWindow.Dispose called off-owner thread (hwnd=0x{hwnd.ToInt64():X}); skipping synchronous DestroyWindow.");
            }
        }

        lock (_frameLock)
        {
            _frameBuffer = [];
            _frameWidth = 0;
            _frameHeight = 0;
            _frameStride = 0;
        }
    }

    private void TriggerRedraw(bool forceLog)
    {
        IntPtr hwnd = Handle;
        if (_disposed || hwnd == IntPtr.Zero)
        {
            return;
        }

        SetLastError(0);
        bool invOk = InvalidateRect(hwnd, IntPtr.Zero, false);
        int invErr = HostLogger.CaptureLastError();

        SetLastError(0);
        bool rdwOk = RedrawWindow(hwnd, IntPtr.Zero, IntPtr.Zero, RdwInvalidate | RdwUpdateNow | RdwFrame);
        int rdwErr = HostLogger.CaptureLastError();
        LastRedrawWindowResult = rdwOk;

        if (!invOk || !rdwOk || forceLog || !_loggedFirstRedraw)
        {
            _loggedFirstRedraw = true;
            HostLogger.LogWin32Call("InvalidateRect", invOk, invErr, $"hwnd=0x{hwnd.ToInt64():X}");
            HostLogger.LogWin32Call("RedrawWindow", rdwOk, rdwErr, $"hwnd=0x{hwnd.ToInt64():X}, paintCount={PaintCount}");
        }
    }

    private void LogPostAttachDiagnostics(IntPtr hwnd, IntPtr actualParent)
    {
        bool visible = IsWindowVisible(hwnd);
        uint style = CurrentStyle;
        uint exStyle = CurrentExStyle;
        GetWindowRect(hwnd, out var rect);
        HostLogger.Info(
            $"Post-attach state: hwnd=0x{hwnd.ToInt64():X}, mode={Placement.Mode}, parent=0x{actualParent.ToInt64():X}, " +
            $"visible={visible}, style=0x{style:X}, exStyle=0x{exStyle:X}, " +
            $"layered={(exStyle & WsExLayered) != 0}, clickThrough={(exStyle & WsExTransparent) != 0}, " +
            $"screenRect=({rect.Left},{rect.Top},{rect.Right - rect.Left}x{rect.Bottom - rect.Top})");

        if (Placement.ProgmanHwnd != IntPtr.Zero)
        {
            string progmanOrder = WorkerWHelper.FormatChildZOrder(
                Placement.ProgmanHwnd,
                hwnd,
                Placement.ShellDefViewHwnd,
                Placement.ChildWorkerWHwnd,
                out bool? verified);
            ZOrderVerified = verified;
            HostLogger.Info($"Progman Z-order: {progmanOrder}");
        }

        if (actualParent != IntPtr.Zero && actualParent != Placement.ProgmanHwnd)
        {
            string parentOrder = WorkerWHelper.FormatChildZOrder(
                actualParent,
                hwnd,
                Placement.ShellDefViewHwnd,
                Placement.ChildWorkerWHwnd,
                out bool? parentVerified);
            if (ZOrderVerified is null)
            {
                ZOrderVerified = parentVerified;
            }

            HostLogger.Info($"Parent Z-order: {parentOrder}");
        }
    }

    private bool EnsureBufferAllocated(int width, int height)
    {
        int w = Math.Clamp(width, 1, 16384);
        int h = Math.Clamp(height, 1, 16384);
        int stride = checked(w * 4);
        int required = checked(stride * h);

        if (_frameWidth == w && _frameHeight == h && _frameBuffer.Length >= required)
        {
            return false;
        }

        _frameWidth = w;
        _frameHeight = h;
        _frameStride = stride;
        if (_frameBuffer.Length < required)
        {
            _frameBuffer = new byte[required];
        }

        return true;
    }

    private static void FillPlaceholderBuffer(byte[] buffer, int width, int height, int stride)
    {
        for (int y = 0; y < height; y++)
        {
            int rowStart = y * stride;
            byte r = (byte)(10 + (y * 8 / Math.Max(1, height)));
            byte g = (byte)(14 + (y * 14 / Math.Max(1, height)));
            byte b = (byte)(22 + (y * 22 / Math.Max(1, height)));
            for (int x = 0; x < width; x++)
            {
                int idx = rowStart + (x * 4);
                buffer[idx] = b;
                buffer[idx + 1] = g;
                buffer[idx + 2] = r;
                buffer[idx + 3] = 255;
            }
        }
    }

    private IntPtr HandlePaint(IntPtr hwnd)
    {
        IntPtr hdc = BeginPaint(hwnd, out PaintStruct ps);
        if (hdc == IntPtr.Zero)
        {
            int err = HostLogger.CaptureLastError();
            HostLogger.LogWin32Call("BeginPaint", false, err, $"hwnd=0x{hwnd.ToInt64():X}");
            return IntPtr.Zero;
        }

        try
        {
            lock (_frameLock)
            {
                if (_frameWidth > 0 && _frameHeight > 0 && _frameBuffer.Length >= _frameStride * _frameHeight)
                {
                    GetClientRect(hwnd, out var clientRect);
                    int clientW = Math.Max(0, clientRect.Right - clientRect.Left);
                    int clientH = Math.Max(0, clientRect.Bottom - clientRect.Top);

                    if (clientW > 0 && clientH > 0)
                    {
                        var bmi = new BitmapInfo
                        {
                            Header = new BitmapInfoHeader
                            {
                                Size = (uint)Marshal.SizeOf<BitmapInfoHeader>(),
                                Width = _frameWidth,
                                Height = -_frameHeight, // top-down BGRA32 DIB
                                Planes = 1,
                                BitCount = 32,
                                Compression = BiRgb,
                                SizeImage = (uint)(_frameStride * _frameHeight)
                            }
                        };

                        var handle = GCHandle.Alloc(_frameBuffer, GCHandleType.Pinned);
                        try
                        {
                            IntPtr ptr = handle.AddrOfPinnedObject();
                            int lines;
                            if (clientW == _frameWidth && clientH == _frameHeight)
                            {
                                lines = SetDIBitsToDevice(
                                    hdc,
                                    0,
                                    0,
                                    (uint)_frameWidth,
                                    (uint)_frameHeight,
                                    0,
                                    0,
                                    0,
                                    (uint)_frameHeight,
                                    ptr,
                                    ref bmi,
                                    DibRgbColors);
                            }
                            else
                            {
                                _ = SetStretchBltMode(hdc, ColorOnColor);
                                lines = StretchDIBits(
                                    hdc,
                                    0,
                                    0,
                                    clientW,
                                    clientH,
                                    0,
                                    0,
                                    _frameWidth,
                                    _frameHeight,
                                    ptr,
                                    ref bmi,
                                    DibRgbColors,
                                    SrcCopy);
                            }

                            PaintCount++;
                            if (lines <= 0 || !_loggedFirstPaint)
                            {
                                _loggedFirstPaint = true;
                                int err = lines <= 0 ? HostLogger.CaptureLastError() : 0;
                                HostLogger.LogWin32Call(
                                    clientW == _frameWidth && clientH == _frameHeight ? "SetDIBitsToDevice" : "StretchDIBits",
                                    lines > 0,
                                    err,
                                    $"lines={lines}, src={_frameWidth}x{_frameHeight}, dst={clientW}x{clientH}, paintCount={PaintCount}");
                            }
                        }
                        finally
                        {
                            handle.Free();
                        }
                    }
                }
            }
        }
        finally
        {
            _ = EndPaint(hwnd, ref ps);
        }

        return IntPtr.Zero;
    }

    private static IntPtr StaticWndProc(IntPtr hwnd, uint msg, IntPtr wParam, IntPtr lParam)
    {
        WallpaperSurfaceWindow? instance;
        lock (ClassLock)
        {
            ActiveWindows.TryGetValue(hwnd, out instance);
        }

        if (instance is not null)
        {
            switch (msg)
            {
                case WmPaint:
                    return instance.HandlePaint(hwnd);

                case WmEraseBkgnd:
                    return new IntPtr(1);

                case WmNcHitTest:
                    return new IntPtr(HtTransparent);

                case WmMouseActivate:
                    return new IntPtr(MaNoActivate);

                case WmDisplayChange:
                    instance._displayChanged = true;
                    return IntPtr.Zero;

                case WmDestroy:
                    lock (ClassLock)
                    {
                        ActiveWindows.Remove(hwnd);
                    }
                    return IntPtr.Zero;
            }
        }

        return DefWindowProcW(hwnd, msg, wParam, lParam);
    }

    private static void EnsureWindowClassRegistered()
    {
        lock (ClassLock)
        {
            if (s_classRegistered)
            {
                return;
            }

            IntPtr hInstance = GetModuleHandleW(null);
            var wc = new WndClassEx
            {
                Size = (uint)Marshal.SizeOf<WndClassEx>(),
                Style = CsHRedraw | CsVRedraw,
                WndProc = SharedWndProc,
                Instance = hInstance,
                BackgroundBrush = IntPtr.Zero,
                Cursor = IntPtr.Zero,
                ClassName = WindowClassName
            };

            SetLastError(0);
            ushort atom = RegisterClassExW(ref wc);
            int err = HostLogger.CaptureLastError();
            const int errorClassAlreadyExists = 1410;
            if (atom == 0 && err != errorClassAlreadyExists)
            {
                HostLogger.LogWin32Call("RegisterClassExW", false, err, $"class='{WindowClassName}'");
                throw new InvalidOperationException($"RegisterClassExW failed for '{WindowClassName}' (lastError={err}).");
            }

            HostLogger.Info($"RegisterClassExW ready: class='{WindowClassName}', atom={atom}, lastError={err}");
            s_classRegistered = true;
        }
    }

    private static IntPtr GetWindowLongPtrCompat(IntPtr hwnd, int index) =>
        IntPtr.Size == 8 ? GetWindowLongPtrW(hwnd, index) : new IntPtr(GetWindowLongW(hwnd, index));

    private static IntPtr SetWindowLongPtrCompat(IntPtr hwnd, int index, IntPtr value) =>
        IntPtr.Size == 8 ? SetWindowLongPtrW(hwnd, index, value) : new IntPtr(SetWindowLongW(hwnd, index, value.ToInt32()));

    private delegate IntPtr WndProcDelegate(IntPtr hwnd, uint msg, IntPtr wParam, IntPtr lParam);

    [StructLayout(LayoutKind.Sequential, CharSet = CharSet.Unicode)]
    private struct WndClassEx
    {
        public uint Size;
        public uint Style;
        public WndProcDelegate WndProc;
        public int ClassExtraBytes;
        public int WindowExtraBytes;
        public IntPtr Instance;
        public IntPtr Icon;
        public IntPtr Cursor;
        public IntPtr BackgroundBrush;
        public string? MenuName;
        public string ClassName;
        public IntPtr SmallIcon;
    }

    [StructLayout(LayoutKind.Sequential)]
    private struct NativeRect
    {
        public int Left;
        public int Top;
        public int Right;
        public int Bottom;
    }

    [StructLayout(LayoutKind.Sequential)]
    private struct PaintStruct
    {
        public IntPtr Hdc;
        public int Erase;
        public NativeRect PaintRect;
        public int Restore;
        public int IncUpdate;
        [MarshalAs(UnmanagedType.ByValArray, SizeConst = 32)]
        public byte[]? Reserved;
    }

    [StructLayout(LayoutKind.Sequential)]
    private struct BitmapInfoHeader
    {
        public uint Size;
        public int Width;
        public int Height;
        public ushort Planes;
        public ushort BitCount;
        public uint Compression;
        public uint SizeImage;
        public int XPelsPerMeter;
        public int YPelsPerMeter;
        public uint ClrUsed;
        public uint ClrImportant;
    }

    [StructLayout(LayoutKind.Sequential)]
    private struct BitmapInfo
    {
        public BitmapInfoHeader Header;
        public uint Colors;
    }

    [DllImport("kernel32.dll", CharSet = CharSet.Unicode, SetLastError = true)]
    private static extern IntPtr GetModuleHandleW(string? lpModuleName);

    [DllImport("kernel32.dll")]
    private static extern void SetLastError(uint dwErrCode);

    [DllImport("user32.dll", CharSet = CharSet.Unicode, SetLastError = true)]
    private static extern ushort RegisterClassExW(ref WndClassEx lpWndClass);

    [DllImport("user32.dll", CharSet = CharSet.Unicode, SetLastError = true)]
    private static extern IntPtr CreateWindowExW(
        uint dwExStyle,
        string lpClassName,
        string lpWindowName,
        uint dwStyle,
        int x,
        int y,
        int nWidth,
        int nHeight,
        IntPtr hWndParent,
        IntPtr hMenu,
        IntPtr hInstance,
        IntPtr lpParam);

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool DestroyWindow(IntPtr hWnd);

    [DllImport("user32.dll", CharSet = CharSet.Unicode)]
    private static extern IntPtr DefWindowProcW(IntPtr hWnd, uint msg, IntPtr wParam, IntPtr lParam);

    [DllImport("user32.dll", SetLastError = true)]
    private static extern IntPtr SetParent(IntPtr hWndChild, IntPtr hWndNewParent);

    [DllImport("user32.dll")]
    private static extern IntPtr GetAncestor(IntPtr hWnd, uint gaFlags);

    [DllImport("user32.dll", SetLastError = true)]
    private static extern IntPtr GetWindowLongPtrW(IntPtr hWnd, int nIndex);

    [DllImport("user32.dll", SetLastError = true)]
    private static extern int GetWindowLongW(IntPtr hWnd, int nIndex);

    [DllImport("user32.dll", SetLastError = true)]
    private static extern IntPtr SetWindowLongPtrW(IntPtr hWnd, int nIndex, IntPtr dwNewLong);

    [DllImport("user32.dll", SetLastError = true)]
    private static extern int SetWindowLongW(IntPtr hWnd, int nIndex, int dwNewLong);

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool SetLayeredWindowAttributes(IntPtr hWnd, uint crKey, byte bAlpha, uint dwFlags);

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool SetWindowPos(
        IntPtr hWnd,
        IntPtr hWndInsertAfter,
        int x,
        int y,
        int cx,
        int cy,
        uint uFlags);

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool ShowWindow(IntPtr hWnd, int nCmdShow);

    [DllImport("user32.dll")]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool IsWindowVisible(IntPtr hWnd);

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool GetWindowRect(IntPtr hWnd, out NativeRect lpRect);

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool GetClientRect(IntPtr hWnd, out NativeRect lpRect);

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool InvalidateRect(IntPtr hWnd, IntPtr lpRect, [MarshalAs(UnmanagedType.Bool)] bool bErase);

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool RedrawWindow(IntPtr hWnd, IntPtr lprcUpdate, IntPtr hrgnUpdate, uint flags);

    [DllImport("user32.dll", SetLastError = true)]
    private static extern IntPtr BeginPaint(IntPtr hWnd, out PaintStruct lpPaint);

    [DllImport("user32.dll", SetLastError = true)]
    [return: MarshalAs(UnmanagedType.Bool)]
    private static extern bool EndPaint(IntPtr hWnd, ref PaintStruct lpPaint);

    [DllImport("gdi32.dll", SetLastError = true)]
    private static extern int SetDIBitsToDevice(
        IntPtr hdc,
        int xDest,
        int yDest,
        uint w,
        uint h,
        int xSrc,
        int ySrc,
        uint startScan,
        uint cLines,
        IntPtr lpvBits,
        ref BitmapInfo lpbmi,
        uint colorUse);

    [DllImport("gdi32.dll", SetLastError = true)]
    private static extern int SetStretchBltMode(IntPtr hdc, int mode);

    [DllImport("gdi32.dll", SetLastError = true)]
    private static extern int StretchDIBits(
        IntPtr hdc,
        int xDest,
        int yDest,
        int destWidth,
        int destHeight,
        int xSrc,
        int ySrc,
        int srcWidth,
        int srcHeight,
        IntPtr lpBits,
        ref BitmapInfo lpbmi,
        uint iUsage,
        uint rop);
}
