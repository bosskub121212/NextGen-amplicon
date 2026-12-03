// NextGen-Amplicon.exe — one program, three jobs:
//   NextGen-Amplicon-Setup.exe (or --install [--repair])   install everything into WSL, shortcuts, uninstaller
//   NextGen-Amplicon.exe                                    start-up screen → app window → widget while jobs run
//   NextGen-Amplicon.exe --uninstall                        remove what Setup put on Windows
using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Threading;
using System.Windows.Forms;

namespace NgAmp
{
    public static class Program
    {
        static Process backend;
        const string MutexName = @"Local\NextGen-Amplicon-Launcher";
        const string ShowEvent = @"Local\NextGen-Amplicon-Show";

        [STAThread]
        static int Main(string[] args)
        {
            WebViewDlls.Hook();               // the WebView2 libraries are inside this exe
            Application.EnableVisualStyles();
            Application.SetCompatibleTextRenderingDefault(false);
            var name = Path.GetFileName(Application.ExecutablePath).ToLowerInvariant();
            if (args.Contains("--uninstall")) return Setup.Uninstall(args.Contains("--quiet"));
            if (args.Contains("--install") || name.Contains("setup"))
            {
                Application.Run(new SetupForm(args.Contains("--repair"), args.Contains("--after-wsl")));
                return 0;
            }
            bool first;
            using (var m = new Mutex(true, MutexName, out first))
            {
                if (!first)
                {
                    try { EventWaitHandle.OpenExisting(ShowEvent).Set(); } catch { }
                    return 0;
                }
                Application.Run(new Controller());
            }
            return 0;
        }

        public static void StartBackend()
        {
            Directory.CreateDirectory(App.DataDir);
            var log = new StreamWriter(Path.Combine(App.DataDir, "backend.log"), false) { AutoFlush = true };
            var si = Wsl.Bash("cd ~/r16s-app && exec ./start.sh");
            backend = new Process { StartInfo = si };
            DataReceivedEventHandler h = (s, e) => { if (e.Data != null) lock (log) log.WriteLine(e.Data); };
            backend.OutputDataReceived += h; backend.ErrorDataReceived += h;
            backend.Start(); backend.BeginOutputReadLine(); backend.BeginErrorReadLine();
        }

        public static void StopBackend()
        {
            try { Wsl.Run(Wsl.Bash("pkill -f '[u]vicorn.*main:app' || true"), null, 20000); } catch { }
            try { if (backend != null && !backend.HasExited) backend.Kill(); } catch { }
        }

        public static void StartRepair()
        {
            var installed = Path.Combine(App.InstallDir, App.Name + ".exe");
            var exe = File.Exists(installed) ? installed : Application.ExecutablePath;
            Process.Start(new ProcessStartInfo(exe, "--install --repair") { UseShellExecute = false });
        }

        public static void ShowEventLoop(SynchronizationContext ui, Action onShow)
        {
            var ev = new EventWaitHandle(false, EventResetMode.AutoReset, ShowEvent);
            new Thread(() => { while (true) { ev.WaitOne(); ui.Post(_ => onShow(), null); } }) { IsBackground = true }.Start();
        }
    }

    // after the start-up screen: watches the app window and the jobs; widget, notifications, when to quit
    public class Controller : ApplicationContext
    {
        readonly Splash splash;
        readonly Widget widget = new Widget();
        readonly NotifyIcon tray = new NotifyIcon();
        readonly System.Windows.Forms.Timer timer = new System.Windows.Forms.Timer { Interval = 3000 };
        readonly Backend be = new Backend();
        HashSet<string> wasRunning = new HashSet<string>();
        DateTime openedAt = DateTime.Now;
        bool backendOurs, busy;
        JobsView last = new JobsView();

        public Controller()
        {
            splash = new Splash();
            splash.FormClosed += (s, e) => AfterSplash();
            splash.Show();
            Program.ShowEventLoop(SynchronizationContext.Current ?? new WindowsFormsSynchronizationContext(), ShowApp);

            tray.Icon = Ui.AppIcon;
            tray.Text = App.Name;
            var menu = new ContextMenuStrip();
            menu.Items.Add("เปิดโปรแกรม", null, (s, e) => ShowApp());
            // which window shows the app: built-in, or Chrome / Edge app window (if one draws badly on this PC)
            var view = new ToolStripMenuItem("หน้าต่างโปรแกรม");
            var vOwn = new ToolStripMenuItem("หน้าต่างของโปรแกรม (WebView2)");
            var vChrome = new ToolStripMenuItem("Google Chrome (แบบแอป)");
            var vEdge = new ToolStripMenuItem("Microsoft Edge (แบบแอป)");
            vOwn.Click += (s, e) => { AppView.Switch("own"); openedAt = DateTime.Now; };
            vChrome.Click += (s, e) => { AppView.Switch("chrome"); openedAt = DateTime.Now; };
            vEdge.Click += (s, e) => { AppView.Switch("edge"); openedAt = DateTime.Now; };
            view.DropDownItems.AddRange(new ToolStripItem[] { vOwn, vChrome, vEdge });
            menu.Opening += (s, e) =>
            {
                var v = AppView.View;
                vOwn.Checked = v == "own"; vChrome.Checked = v == "chrome"; vEdge.Checked = v == "edge";
                vChrome.Enabled = AppWindow.Available("chrome"); vEdge.Enabled = AppWindow.Available("edge");
            };
            menu.Items.Add(view);
            menu.Items.Add("ปิด NextGen-Amplicon", null, (s, e) => Quit());
            tray.ContextMenuStrip = menu;
            tray.DoubleClick += (s, e) => ShowApp();
            widget.OpenRequested += ShowApp;
            widget.QuitRequested += Quit;
            timer.Tick += (s, e) => Tick();
        }

        void AfterSplash()
        {
            backendOurs = splash.BackendIsOurs;
            if (!splash.Succeeded)
            {
                if (backendOurs) Program.StopBackend();
                Exit();
                return;
            }
            tray.Visible = true;
            openedAt = DateTime.Now;
            timer.Start();
        }

        void ShowApp()
        {
            if (splash != null && !splash.IsDisposed && splash.Visible) { splash.Activate(); return; }
            if (!AppView.Open())
                MessageBox.Show("เปิดหน้าต่างโปรแกรมไม่ได้ — ไม่มีทั้ง WebView2 Runtime และ Microsoft Edge\n(" + AppView.Why + ")",
                                App.Name, MessageBoxButtons.OK, MessageBoxIcon.Warning);
            openedAt = DateTime.Now;
            widget.Hide();
        }

        // Every 3 s: ask the backend for the jobs on a worker thread, then update widget / tray on the UI thread.
        // The app window (WebView2) lives on the UI thread too: an HTTP call made there froze the page for as
        // long as the backend took to answer — the console stuttered every 3 s while a job kept the CPU busy.
        int deadTicks;

        void Tick()
        {
            if (busy) return;
            busy = true;
            var ui = SynchronizationContext.Current ?? new WindowsFormsSynchronizationContext();
            ThreadPool.QueueUserWorkItem(_ =>
            {
                JobsView v = null;
                bool alive = true;
                try { v = JobsView.From(be.Get("/jobs", 8000)); }
                catch { alive = be.Alive(5000); }
                ui.Post(__ =>
                {
                    try { Apply(v, alive); }
                    finally { busy = false; }
                }, null);
            });
        }

        void Apply(JobsView v, bool alive)
        {
            bool windowOpen = AppView.IsOpen();
            if (v == null)
            {
                // a busy backend can miss one answer: only three misses in a row (about 10 s) count as gone
                deadTicks = alive ? 0 : deadTicks + 1;
                if (deadTicks < 3 || windowOpen) return;
                if ((DateTime.Now - openedAt).TotalSeconds >= 25) Exit();
                return;
            }
            deadTicks = 0;
            last = v;

            foreach (var j in JobsView.Finished(wasRunning, v))
            {
                bool ok = j.Status == "completed";
                tray.ShowBalloonTip(8000, App.Name, (ok ? "✓ " + j.Name + " เสร็จแล้ว" : "✗ " + j.Name + " หยุด (" + j.Status + ")"),
                                    ok ? ToolTipIcon.Info : ToolTipIcon.Warning);
                if (!windowOpen) { widget.ShowDone(j); ShowWidget(); }
            }
            wasRunning = new HashSet<string>(v.Running.Select(r => r.Id));

            if (windowOpen) { if (widget.Visible) widget.Hide(); return; }
            if (v.Active) { widget.ShowJobs(v); ShowWidget(); }
            else if (!widget.ShowingDone && widget.Visible) widget.Hide();

            // the Edge fallback takes a few seconds to show its window after a (re)open: no decision before that
            if ((DateTime.Now - openedAt).TotalSeconds < 25) return;
            var act = Lifecycle.Decide(false, v.Active || widget.ShowingDone, backendOurs);
            if (act == LifeAction.StopBackendAndExit) { Program.StopBackend(); Exit(); }
            else if (act == LifeAction.Exit) Exit();
        }

        void ShowWidget()
        {
            if (!widget.Visible) { widget.PlaceBottomRight(); widget.Show(); }
        }

        void Quit()
        {
            if (last.Active)
            {
                var r = MessageBox.Show("มีงานกำลังรันหรือรอคิวอยู่ (" + last.Text + ")\n\nถ้าปิดโปรแกรมตอนนี้ งานจะหยุด ต้องการปิดไหม?",
                                        App.Name, MessageBoxButtons.YesNo, MessageBoxIcon.Warning, MessageBoxDefaultButton.Button2);
                if (r != DialogResult.Yes) return;
            }
            AppView.CloseAll();
            if (backendOurs || last.Active) Program.StopBackend();
            Exit();
        }

        void Exit()
        {
            timer.Stop();
            tray.Visible = false;
            widget.Close();
            ExitThread();
        }
    }
}
