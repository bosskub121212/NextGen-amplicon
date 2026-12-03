// The program's own window: the console (http://localhost:8000) inside a WebView2 control, so nothing opens in
// a browser. WebView2 is the Edge engine that Windows 10/11 already have (the "WebView2 Runtime"); its two .NET
// libraries and the native loader travel inside this exe (resources) and are unpacked on first use.
// If the runtime is missing the launcher falls back to the Edge app window (AppWindow) it used before.
using System;
using System.Diagnostics;
using System.Drawing;
using System.IO;
using System.Linq;
using System.Reflection;
using System.Runtime.CompilerServices;
using System.Threading.Tasks;
using System.Windows.Forms;
using Microsoft.Web.WebView2.Core;
using Microsoft.Web.WebView2.WinForms;

namespace NgAmp
{
    // ── the WebView2 libraries inside the exe ────────────────────────────────
    public static class WebViewDlls
    {
        static bool hooked;

        // call first thing in Main, before any type that touches WebView2 is used
        public static void Hook()
        {
            if (hooked) return;
            hooked = true;
            AppDomain.CurrentDomain.AssemblyResolve += (s, e) =>
            {
                var name = new AssemblyName(e.Name).Name;
                if (name != "Microsoft.Web.WebView2.Core" && name != "Microsoft.Web.WebView2.WinForms") return null;
                using (var rs = Assembly.GetExecutingAssembly().GetManifestResourceStream(name + ".dll"))
                {
                    if (rs == null) return null;
                    var b = new byte[rs.Length];
                    int off = 0, n;
                    while (off < b.Length && (n = rs.Read(b, off, b.Length - off)) > 0) off += n;
                    return Assembly.Load(b);
                }
            };
        }

        // the native WebView2Loader.dll for this process, unpacked next to the WebView2 profile
        public static string LoaderFolder()
        {
            var arch = Environment.Is64BitProcess ? "x64" : "x86";
            var dir = Path.Combine(App.DataDir, "webview2-loader", arch);
            var dst = Path.Combine(dir, "WebView2Loader.dll");
            using (var rs = Assembly.GetExecutingAssembly().GetManifestResourceStream("WebView2Loader." + arch + ".dll"))
            {
                if (rs == null) throw new FileNotFoundException("WebView2Loader." + arch + ".dll not in the exe");
                if (!File.Exists(dst) || new FileInfo(dst).Length != rs.Length)
                {
                    Directory.CreateDirectory(dir);
                    var tmp = dst + ".tmp";
                    using (var fs = File.Create(tmp)) rs.CopyTo(fs);
                    if (File.Exists(dst)) File.Delete(dst);
                    File.Move(tmp, dst);
                }
            }
            return dir;
        }
    }

    // ── which window the app is shown in ─────────────────────────────────────
    public static class AppView
    {
        static MainWindow main;
        // "own" = the built-in window (WebView2), "chrome" / "edge" = that browser's app window; picked from the tray
        // menu and remembered. Edge and WebView2 share one engine: on a PC where it draws animations badly, Chrome may not.
        static string view = Init();
        static bool edge = view != "own";            // a browser app window is in use
        public static string View { get { return edge ? AppWindow.Browser : "own"; } }

        static string Init()
        {
            var v = Config.Get("view");
            if (v == "chrome" || v == "edge") { AppWindow.Browser = v; return v; }
            return "own";
        }

        public static void Switch(string to)
        {
            Config.Set("view", to);
            CloseAll();
            view = to;
            edge = to != "own";
            if (edge) AppWindow.Browser = to;
            else MainWindow.Broken = false;
            Open();
        }

        public static string Why = "";

        public static bool IsOpen()
        {
            if (edge) return AppWindow.IsOpen();
            return main != null && !main.IsDisposed && main.Visible;
        }

        public static bool Open()
        {
            if (MainWindow.Broken) edge = true;
            if (!edge)
            {
                try { if (OpenOwn()) return true; }
                catch (Exception e) { Why = e.Message; }
                edge = true;              // stay on a browser window for the rest of this session
                if (!AppWindow.Available(AppWindow.Browser)) AppWindow.Browser = AppWindow.Available("edge") ? "edge" : "chrome";
            }
            return AppWindow.Open();
        }

        [MethodImpl(MethodImplOptions.NoInlining)]
        static bool OpenOwn()
        {
            if (!MainWindow.RuntimeReady(out Why)) return false;
            if (main == null || main.IsDisposed) main = new MainWindow(App.PageUrl, true);
            if (!main.Visible) main.Show();
            if (main.WindowState == FormWindowState.Minimized) main.WindowState = FormWindowState.Normal;
            main.Activate();
            return true;
        }

        public static void CloseAll()
        {
            try { if (main != null && !main.IsDisposed) { main.ClosingForQuit = true; main.Close(); } } catch { }
            foreach (var h in AppWindow.Find()) Native.PostMessage(h, 0x10, IntPtr.Zero, IntPtr.Zero);   // WM_CLOSE
            foreach (Form f in Application.OpenForms.Cast<Form>().ToArray())
                if (f is MainWindow && !f.IsDisposed) { try { f.Close(); } catch { } }
        }
    }

    public class MainWindow : Form
    {
        readonly WebView2 web;
        readonly Label wait;
        readonly bool isMain;
        public bool ClosingForQuit;
        public static bool Broken;        // the WebView2 control could not start on this PC
        static string loaderSet;

        public static bool RuntimeReady(out string why)
        {
            why = "";
            try
            {
                if (loaderSet == null) { loaderSet = WebViewDlls.LoaderFolder(); CoreWebView2Environment.SetLoaderDllFolderPath(loaderSet); }
                var v = CoreWebView2Environment.GetAvailableBrowserVersionString();
                if (string.IsNullOrEmpty(v)) { why = "WebView2 Runtime not installed"; return false; }
                return true;
            }
            catch (Exception e) { why = e.Message; return false; }
        }

        public MainWindow(string url, bool isMain)
        {
            this.isMain = isMain;
            Text = App.Name;
            Icon = Ui.AppIcon;
            BackColor = Color.White;
            MinimumSize = new Size(980, 640);
            StartPosition = FormStartPosition.Manual;
            var wa = Screen.PrimaryScreen.WorkingArea;
            var saved = isMain ? Config.Get("window") : "";
            var p = saved.Split(',');
            int x, y, w, h;
            if (p.Length == 5 && int.TryParse(p[0], out x) && int.TryParse(p[1], out y) && int.TryParse(p[2], out w)
                && int.TryParse(p[3], out h) && Screen.AllScreens.Any(sc => sc.WorkingArea.IntersectsWith(new Rectangle(x, y, w, h))))
            {
                Bounds = new Rectangle(x, y, Math.Max(w, 980), Math.Max(h, 640));
                if (p[4] == "1") WindowState = FormWindowState.Maximized;
            }
            else
            {
                w = Math.Min(1500, (int)(wa.Width * 0.92)); h = Math.Min(960, (int)(wa.Height * 0.92));
                Bounds = new Rectangle(wa.Left + (wa.Width - w) / 2, wa.Top + (wa.Height - h) / 2, w, h);
                if (isMain && wa.Width < 1500) WindowState = FormWindowState.Maximized;
            }

            wait = Ui.Text("กำลังเปิด " + App.Name + "...", 11f, Ui.Muted);
            wait.Dock = DockStyle.Fill; wait.TextAlign = ContentAlignment.MiddleCenter;
            web = new WebView2 { Dock = DockStyle.Fill, Visible = false };
            web.DefaultBackgroundColor = Color.White;
            Controls.Add(web);
            Controls.Add(wait);
            Load += async (s, e) => await Init(url);
            FormClosing += (s, e) =>
            {
                if (!this.isMain) return;
                var b = WindowState == FormWindowState.Normal ? Bounds : RestoreBounds;
                Config.Set("window", b.X + "," + b.Y + "," + b.Width + "," + b.Height + "," + (WindowState == FormWindowState.Maximized ? "1" : "0"));
            };
        }

        static bool Local(string u)
        {
            return u.StartsWith(App.Url, StringComparison.OrdinalIgnoreCase)
                || u.StartsWith("http://127.0.0.1:8000", StringComparison.OrdinalIgnoreCase)
                || u.StartsWith("about:", StringComparison.OrdinalIgnoreCase)
                || u.StartsWith("data:", StringComparison.OrdinalIgnoreCase)
                || u.StartsWith("blob:", StringComparison.OrdinalIgnoreCase);
        }

        static void External(string u)
        {
            try { Process.Start(new ProcessStartInfo(u) { UseShellExecute = true }); } catch { }
        }

        async Task Init(string url)
        {
            try
            {
                Directory.CreateDirectory(App.WebViewData);
                // Chromium switches that keep animations smooth inside a host window: no "is this window covered?"
                // guess (a wrong guess throttles the frames), no slowing of timers / rendering in the background
                var opts = new CoreWebView2EnvironmentOptions(
                    "--disable-features=CalculateNativeWinOcclusion --disable-background-timer-throttling "
                    + "--disable-renderer-backgrounding --disable-backgrounding-occluded-windows");
                var env = await CoreWebView2Environment.CreateAsync(null, App.WebViewData, opts);
                await web.EnsureCoreWebView2Async(env);
                var c = web.CoreWebView2;
                c.Settings.IsStatusBarEnabled = false;
                c.Settings.IsGeneralAutofillEnabled = false;
                c.Settings.IsPasswordAutosaveEnabled = false;
                // a program update changes the console's files: start from the server's copy, no Ctrl+F5 needed
                if (isMain)
                    try { await c.Profile.ClearBrowsingDataAsync(CoreWebView2BrowsingDataKinds.DiskCache); } catch { }
                c.DocumentTitleChanged += (s, e) =>
                {
                    var t = c.DocumentTitle ?? "";
                    Text = string.IsNullOrWhiteSpace(t) || t.StartsWith("http") ? App.Name
                         : t.Contains(App.Name) ? t : t + " — " + App.Name;
                };
                // reports and other "new tab" links: a window of our own; outside links: the default browser
                c.NewWindowRequested += (s, e) =>
                {
                    e.Handled = true;
                    if (Local(e.Uri)) new MainWindow(e.Uri, false).Show();
                    else External(e.Uri);
                };
                c.NavigationStarting += (s, e) =>
                {
                    if (!Local(e.Uri)) { e.Cancel = true; External(e.Uri); }
                };
                c.NavigationCompleted += (s, e) => { wait.Visible = false; web.Visible = true; };
                c.Navigate(url);
            }
            catch (Exception ex)
            {
                Broken = true;
                wait.ForeColor = Ui.Bad;
                wait.Text = "เปิดหน้าต่างโปรแกรมไม่สำเร็จ: " + ex.Message + "\n\nปิดหน้าต่างนี้แล้วเปิดโปรแกรมใหม่ — โปรแกรมจะใช้หน้าต่าง Edge แทน";
            }
        }
    }
}
