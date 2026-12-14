// The program's own window: the console (http://localhost:8000, or the LAN server picked on the connect screen)
// inside a WebView2 control, so nothing opens in a browser. WebView2 is the Edge engine that Windows 10/11 already have (the "WebView2 Runtime"); its two .NET
// libraries and the native loader travel inside this exe (resources) and are unpacked on first use.
// If the runtime is missing the launcher falls back to the Edge app window (AppWindow) it used before.
using System;
using System.Collections.Generic;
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

    // ── a sharp program window on scaled screens ─────────────────────────────
    // The exe carries no manifest (Mono's mcs does not embed one), so Windows treats it as DPI-unaware and draws
    // its windows at 96 dpi, then stretches them on a 125-200 % screen: the page looked soft. Only the program
    // window is made per-monitor aware (its page is drawn by WebView2 at the screen's real scale); the small
    // fixed-layout windows (start-up, connect screen, widget) stay as they were. Windows 10 1607+; older: unchanged.
    public static class Dpi
    {
        static readonly IntPtr PerMonitorV2 = new IntPtr(-4);

        // run a step that creates a window (its handle) with per-monitor DPI awareness
        public static void Sharp(Action make)
        {
            IntPtr old = IntPtr.Zero;
            try { old = Native.SetThreadDpiAwarenessContext(PerMonitorV2); } catch { }
            try { make(); }
            finally { if (old != IntPtr.Zero) try { Native.SetThreadDpiAwarenessContext(old); } catch { } }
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
            Dpi.Sharp(() =>
            {
                if (main == null || main.IsDisposed) main = new MainWindow(App.PageUrl, true);
                if (!main.Visible) main.Show();
            });
            if (main.WindowState == FormWindowState.Minimized) main.WindowState = FormWindowState.Normal;
            main.Activate();
            return true;
        }

        // the user's server session (cookie "ngamp_session=...") from the program window, "" when there is none
        public static async Task<string> SessionCookie()
        {
            if (edge || main == null || main.IsDisposed) return "";
            return await main.Cookie("ngamp_session");
        }

        // the header's server switch: the Controller closes everything and starts again with these arguments
        public static event Action<string> SwitchRequested;
        public static void RequestSwitch(string args) { var h = SwitchRequested; if (h != null) h(args); }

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
            Text = Title("");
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
            // minimised: the page is told it is hidden (WebView2 IsVisible), so animations such as the 3D Home stop
            Resize += (s, e) =>
            {
                if (web.CoreWebView2 == null) return;
                bool min = WindowState == FormWindowState.Minimized;
                if (web.Visible == min) web.Visible = !min;
            };
            FormClosing += (s, e) =>
            {
                if (!this.isMain) return;
                var b = WindowState == FormWindowState.Normal ? Bounds : RestoreBounds;
                Config.Set("window", b.X + "," + b.Y + "," + b.Width + "," + b.Height + "," + (WindowState == FormWindowState.Maximized ? "1" : "0"));
            };
        }

        // this PC's backend, or the chosen LAN server (by origin: 192.168.1.20 is not 192.168.1.200)
        static bool Local(string u) { return Nav.Allowed(u); }

        // "Job page — NextGen-Amplicon", with the server's nickname when connected to one
        static string Title(string page)
        {
            var app = App.Remote && App.ServerName != "" ? App.Name + " · " + App.ServerName : App.Name;
            if (string.IsNullOrWhiteSpace(page) || page.StartsWith("http")) return app;
            return page.Contains(App.Name) ? (App.Remote ? page + " · " + App.ServerName : page) : page + " — " + app;
        }

        public async Task<string> Cookie(string name)
        {
            var c = web.CoreWebView2;
            if (c == null) return "";
            foreach (var k in await c.CookieManager.GetCookiesAsync(App.Url))
                if (k.Name == name) return k.Name + "=" + k.Value;
            return "";
        }

        // ── downloads from a LAN server: into a folder picked on this PC, asked once per batch ──
        // (the files panel starts several downloads 0.7 s apart; they share one answer)
        static DateTime? lastDownload;
        static string batchDir;                        // the folder of the current batch (null: ask)
        static bool asking;                            // the folder dialog is open
        static DateTime? cancelSeen;                   // last download dropped by a cancel (the rest of that pull follows it)
        // downloads that started while the dialog was open: they get its answer
        static readonly List<Tuple<CoreWebView2DownloadStartingEventArgs, CoreWebView2Deferral, string>> waiting =
            new List<Tuple<CoreWebView2DownloadStartingEventArgs, CoreWebView2Deferral, string>>();
        // every target handed out this session: a file still downloading does not exist yet, but its name is taken
        static readonly HashSet<string> reserved = new HashSet<string>(StringComparer.OrdinalIgnoreCase);

        void PlaceDownload(CoreWebView2DownloadStartingEventArgs e, CoreWebView2Deferral def, string name)
        {
            // the dialog's own message loop runs queued calls: these wait for its answer, no second dialog
            if (asking) { waiting.Add(Tuple.Create(e, def, name)); return; }
            // the rest of a cancelled pull (files keep starting 0.7 s apart): dropped too, no dialog per file;
            // a new pull a few seconds later asks again
            if (batchDir == null && cancelSeen != null && (DateTime.Now - cancelSeen.Value).TotalSeconds < 2.5)
            {
                cancelSeen = DateTime.Now;
                Finish(e, def, name, null);
                return;
            }
            if (batchDir != null && !Downloads.NeedAsk(lastDownload, DateTime.Now))
            {
                lastDownload = DateTime.Now;
                Finish(e, def, name, batchDir);
                return;
            }
            string dir = null;
            asking = true;
            try { dir = AskFolder(); } catch { }
            finally { asking = false; }
            var queued = waiting.ToArray();
            waiting.Clear();
            // cancelled: this download and the ones that came in meanwhile are dropped; the next pull asks again
            batchDir = dir;
            lastDownload = dir == null ? (DateTime?)null : DateTime.Now;
            cancelSeen = dir == null ? (DateTime?)DateTime.Now : null;
            if (dir != null) Config.Set("download_dir", dir);
            Finish(e, def, name, dir);
            foreach (var q in queued) Finish(q.Item1, q.Item2, q.Item3, dir);
        }

        static void Finish(CoreWebView2DownloadStartingEventArgs e, CoreWebView2Deferral def, string name, string dir)
        {
            try
            {
                if (dir == null) { e.Cancel = true; return; }
                var target = Downloads.Target(dir, name, p => File.Exists(p) || reserved.Contains(p));
                reserved.Add(target);
                e.ResultFilePath = target;
            }
            catch { }
            finally { try { def.Complete(); } catch { } }
        }

        string AskFolder()
        {
            var last = Config.Get("download_dir");
            if (string.IsNullOrEmpty(last) || !Directory.Exists(last))
                last = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.UserProfile), "Downloads");
            using (var d = new FolderBrowserDialog {
                Description = "เก็บไฟล์จาก " + App.ServerName + " ไว้ที่โฟลเดอร์ไหนในเครื่องนี้?",
                SelectedPath = last, ShowNewFolderButton = true })
            {
                return d.ShowDialog(this) == DialogResult.OK && d.SelectedPath != "" ? d.SelectedPath : null;
            }
        }

        // ── the header's "NGS1 ▾": {"cmd":"servers"} → the list; {"cmd":"switch","to":url|"local"|"pick"} ──
        static Task<bool> localInstall;           // this PC has its own install (asked once: wsl -l takes a while)
        static Task<bool> LocalInstall()
        {
            if (!App.Remote) return Task.FromResult(true);
            return localInstall ?? (localInstall = Task.Run(() => { try { return Program.LocalInstall(); } catch { return false; } }));
        }

        async void OnMessage(object sender, CoreWebView2WebMessageReceivedEventArgs e)
        {
            try
            {
                if (!Local(e.Source)) return;
                var o = Json.Parse(e.WebMessageAsJson);
                var cmd = Json.Str(o, "cmd");
                if (cmd != "servers" && cmd != "switch") return;
                var servers = Servers.Load();
                bool local = await LocalInstall();
                if (IsDisposed || web.CoreWebView2 == null) return;
                if (cmd == "servers")
                    web.CoreWebView2.PostWebMessageAsJson(Switcher.ListJson(servers, App.Remote, App.Url, local));
                else
                {
                    var args = Switcher.ArgsFor(Json.Str(o, "to"), servers, App.Remote, App.Url, local);
                    // out of the WebView2 callback first: the switch closes this window
                    if (args != null) BeginInvoke((Action)(() => AppView.RequestSwitch(args)));
                }
            }
            catch { }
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
                c.DocumentTitleChanged += (s, e) => Text = Title(c.DocumentTitle ?? "");
                // "แยกไฟล์" starts the 2nd, 3rd ... download from a timer, which Chromium asks about
                // (multiple automatic downloads): allowed for the console's own address
                c.PermissionRequested += (s, e) =>
                {
                    if (e.PermissionKind == CoreWebView2PermissionKind.MultipleAutomaticDownloads && Local(e.Uri))
                        e.State = CoreWebView2PermissionState.Allow;
                };
                if (App.Remote)
                    c.DownloadStarting += (s, e) =>
                    {
                        var def = e.GetDeferral();
                        var name = Path.GetFileName(e.ResultFilePath ?? "");
                        BeginInvoke((Action)(() => PlaceDownload(e, def, name)));
                    };
                // reports and other "new tab" links: a window of our own; outside links: the default browser
                c.NewWindowRequested += (s, e) =>
                {
                    e.Handled = true;
                    if (Local(e.Uri)) { var u = e.Uri; Dpi.Sharp(() => new MainWindow(u, false).Show()); }
                    else External(e.Uri);
                };
                c.NavigationStarting += (s, e) =>
                {
                    if (!Local(e.Uri)) { e.Cancel = true; External(e.Uri); }
                };
                c.NavigationCompleted += (s, e) => { wait.Visible = false; web.Visible = true; };
                if (isMain) c.WebMessageReceived += OnMessage;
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
