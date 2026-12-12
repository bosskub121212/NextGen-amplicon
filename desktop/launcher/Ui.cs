// Shared look, the Edge app window, and the bits of Win32 the launcher needs.
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.Drawing;
using System.Drawing.Drawing2D;
using System.IO;
using System.Reflection;
using System.Runtime.InteropServices;
using System.Text;
using System.Windows.Forms;

namespace NgAmp
{
    public static class Ui
    {
        public static readonly Color Accent = Color.FromArgb(0x0f, 0x6b, 0x74);
        public static readonly Color AccentSoft = Color.FromArgb(0xdf, 0xee, 0xf0);
        public static readonly Color Ink = Color.FromArgb(0x1d, 0x26, 0x2b);
        public static readonly Color Muted = Color.FromArgb(0x5c, 0x6b, 0x73);
        public static readonly Color Bad = Color.FromArgb(0xc0, 0x39, 0x2b);
        public static readonly Color Line = Color.FromArgb(0xd9, 0xe2, 0xe5);
        public static Font F(float size, FontStyle st = FontStyle.Regular) { return new Font("Segoe UI", size, st); }

        static Image logo;
        public static Image Logo
        {
            get
            {
                if (logo != null) return logo;
                var s = Assembly.GetExecutingAssembly().GetManifestResourceStream("logo96.png");
                logo = s != null ? Image.FromStream(s) : new Bitmap(96, 96);
                return logo;
            }
        }

        public static Icon AppIcon
        {
            get
            {
                try { return Icon.ExtractAssociatedIcon(Application.ExecutablePath); }
                catch { return SystemIcons.Application; }
            }
        }

        public static Label Text(string t, float size, Color c, FontStyle st = FontStyle.Regular)
        {
            return new Label { Text = t, Font = F(size, st), ForeColor = c, AutoSize = false, BackColor = Color.Transparent };
        }

        public static Button Btn(string t, bool primary)
        {
            var b = new Button {
                Text = t, Font = F(9.5f, primary ? FontStyle.Bold : FontStyle.Regular), FlatStyle = FlatStyle.Flat,
                BackColor = primary ? Accent : Color.White, ForeColor = primary ? Color.White : Ink,
                Height = 34, AutoSize = false, Cursor = Cursors.Hand };
            b.FlatAppearance.BorderColor = primary ? Accent : Line;
            return b;
        }

        // the window the user drags by its body (borderless forms)
        public static void Draggable(Control c, Form f)
        {
            c.MouseDown += (s, e) => { if (e.Button == MouseButtons.Left) { Native.ReleaseCapture(); Native.SendMessage(f.Handle, 0xA1, (IntPtr)2, IntPtr.Zero); } };
        }

        public static void RoundBorder(Form f, int radius)
        {
            var p = new GraphicsPath();
            var r = new Rectangle(0, 0, f.Width, f.Height);
            int d = radius * 2;
            p.AddArc(r.X, r.Y, d, d, 180, 90); p.AddArc(r.Right - d, r.Y, d, d, 270, 90);
            p.AddArc(r.Right - d, r.Bottom - d, d, d, 0, 90); p.AddArc(r.X, r.Bottom - d, d, d, 90, 90);
            p.CloseFigure();
            f.Region = new Region(p);
        }
    }

    // a progress bar that can turn red (the WinForms one cannot)
    public class Bar : Control
    {
        int value;
        bool failed;
        public int Value { get { return value; } set { this.value = Math.Max(0, Math.Min(100, value)); Invalidate(); } }
        public bool Failed { get { return failed; } set { failed = value; Invalidate(); } }
        public Bar() { DoubleBuffered = true; Height = 8; }
        protected override void OnPaint(PaintEventArgs e)
        {
            var g = e.Graphics;
            g.SmoothingMode = SmoothingMode.AntiAlias;
            using (var bg = new SolidBrush(Ui.AccentSoft)) g.FillRectangle(bg, ClientRectangle);
            int w = (int)(Width * value / 100.0);
            using (var fg = new SolidBrush(failed ? Ui.Bad : Ui.Accent)) g.FillRectangle(fg, 0, 0, w, Height);
        }
    }

    public static class Native
    {
        [DllImport("user32.dll")] public static extern bool ReleaseCapture();
        // Windows 10 1607+: the DPI awareness of windows created next on this thread (returns the previous one)
        [DllImport("user32.dll")] public static extern IntPtr SetThreadDpiAwarenessContext(IntPtr context);
        [DllImport("user32.dll")] public static extern IntPtr SendMessage(IntPtr h, int msg, IntPtr w, IntPtr l);
        [DllImport("user32.dll")] public static extern bool PostMessage(IntPtr h, int msg, IntPtr w, IntPtr l);
        [DllImport("user32.dll")] public static extern bool SetForegroundWindow(IntPtr h);
        [DllImport("user32.dll")] public static extern bool ShowWindow(IntPtr h, int cmd);
        [DllImport("user32.dll")] public static extern bool IsIconic(IntPtr h);
        [DllImport("user32.dll")] public static extern bool IsWindowVisible(IntPtr h);
        [DllImport("user32.dll")] public static extern int GetWindowText(IntPtr h, StringBuilder s, int n);
        [DllImport("user32.dll")] public static extern uint GetWindowThreadProcessId(IntPtr h, out uint pid);
        public delegate bool EnumProc(IntPtr h, IntPtr l);
        [DllImport("user32.dll")] public static extern bool EnumWindows(EnumProc f, IntPtr l);
        [StructLayout(LayoutKind.Sequential)] public struct MEMORYSTATUSEX
        {
            public uint dwLength, dwMemoryLoad; public ulong ullTotalPhys, ullAvailPhys, ullTotalPageFile,
                ullAvailPageFile, ullTotalVirtual, ullAvailVirtual, ullAvailExtendedVirtual;
        }
        [DllImport("kernel32.dll")] public static extern bool GlobalMemoryStatusEx(ref MEMORYSTATUSEX m);

        public static long RamBytes()
        {
            try
            {
                var m = new MEMORYSTATUSEX { dwLength = (uint)Marshal.SizeOf(typeof(MEMORYSTATUSEX)) };
                return GlobalMemoryStatusEx(ref m) ? (long)m.ullTotalPhys : 16L * 1073741824L;
            }
            catch { return 16L * 1073741824L; }
        }
    }

    // the app in a browser's app window (Edge or Chrome, own profile folder, page title "NextGen-Amplicon"):
    // the fallback when the built-in window (WebView2) is missing or chosen against from the tray menu
    public static class AppWindow
    {
        public static string Browser = "edge";            // "edge" or "chrome"

        static string ProcName { get { return Browser == "chrome" ? "chrome" : "msedge"; } }

        public static List<IntPtr> Find()
        {
            var found = new List<IntPtr>();
            int self = Process.GetCurrentProcess().Id;
            var pids = new HashSet<uint>();
            foreach (var n in new[] { "msedge", "chrome" })
                foreach (var p in Process.GetProcessesByName(n)) { pids.Add((uint)p.Id); p.Dispose(); }
            if (pids.Count == 0) return found;
            Native.EnumWindows((h, l) =>
            {
                if (!Native.IsWindowVisible(h)) return true;
                uint pid; Native.GetWindowThreadProcessId(h, out pid);
                if (pid == self || !pids.Contains(pid)) return true;
                var sb = new StringBuilder(256);
                Native.GetWindowText(h, sb, 256);
                // app windows carry the page title only; a normal browser window adds " - Google Chrome" /
                // "Microsoft Edge" — those are the user's own and are never focused or closed from here
                var t = sb.ToString();
                if (t.StartsWith(App.Name) && !t.Contains("Google Chrome") && !t.Contains("Microsoft") && !t.Contains("Edge"))
                    found.Add(h);
                return true;
            }, IntPtr.Zero);
            return found;
        }

        public static bool IsOpen() { return Find().Count > 0; }

        public static bool Focus()
        {
            var w = Find();
            if (w.Count == 0) return false;
            if (Native.IsIconic(w[0])) Native.ShowWindow(w[0], 9);    // SW_RESTORE
            Native.SetForegroundWindow(w[0]);
            return true;
        }

        public static bool Available(string browser)
        {
            return (browser == "chrome" ? Chrome.Find() : Edge.Find()) != null;
        }

        public static bool Open()
        {
            if (Focus()) return true;
            var exe = Browser == "chrome" ? Chrome.Find() : Edge.Find();
            if (exe == null && Browser == "chrome") { Browser = "edge"; exe = Edge.Find(); }
            if (exe == null) return false;
            // Chrome: the user's own Chrome and profile (the app window opens in the Chrome that already runs, the
            // one that draws this page smoothly); Edge: a profile of the program's own
            var prof = Browser == "chrome" ? null : App.EdgeProfile;
            if (prof != null) Directory.CreateDirectory(prof);
            Process.Start(new ProcessStartInfo(exe, Edge.Args(App.PageUrl, prof)) { UseShellExecute = false });
            return true;
        }
    }
}
