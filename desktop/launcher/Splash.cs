// Start-up screen: icon, name, version, a % bar and the last two things it is doing.
// Checks the WSL side (desktop_check.sh), starts or reuses the backend, then hands over.
// Connected to a LAN server (App.Remote): only asks the server whether it answers and runs in server mode —
// no WSL, no backend start, no licence here (the server's licence applies).
using System;
using System.Diagnostics;
using System.IO;
using System.Drawing;
using System.Threading;
using System.Windows.Forms;

namespace NgAmp
{
    public class Splash : Form
    {
        readonly Label title, version, log1, log2;
        readonly Bar bar;
        readonly Button repair, close, pick;
        public bool Succeeded { get; private set; }
        public bool BackendIsOurs { get; private set; }

        public Splash()
        {
            FormBorderStyle = FormBorderStyle.None;
            StartPosition = FormStartPosition.CenterScreen;
            ClientSize = new Size(520, 300);
            BackColor = Color.White;
            ShowInTaskbar = true;
            Text = App.Name;
            Icon = Ui.AppIcon;
            Paint += (s, e) => { using (var p = new Pen(Ui.Line)) e.Graphics.DrawRectangle(p, 0, 0, Width - 1, Height - 1); };

            var pic = new PictureBox { Image = Ui.Logo, SizeMode = PictureBoxSizeMode.Zoom, Size = new Size(72, 72),
                                       Location = new Point((520 - 72) / 2, 34), BackColor = Color.Transparent };
            title = Ui.Text(App.Name, 17f, Ui.Ink, FontStyle.Bold);
            title.TextAlign = ContentAlignment.MiddleCenter; title.SetBounds(0, 112, 520, 34);
            version = Ui.Text("", 9.5f, Ui.Muted);
            version.TextAlign = ContentAlignment.MiddleCenter; version.SetBounds(0, 146, 520, 20);
            bar = new Bar(); bar.SetBounds(60, 188, 400, 8);
            log1 = Ui.Text("", 9f, Ui.Muted); log1.SetBounds(60, 206, 400, 20);
            log2 = Ui.Text("", 9f, Ui.Ink); log2.SetBounds(60, 226, 400, 20);
            repair = Ui.Btn("ซ่อมการติดตั้ง", true); repair.SetBounds(150, 252, 130, 34); repair.Visible = false;
            close = Ui.Btn("ปิด", false); close.SetBounds(290, 252, 80, 34); close.Visible = false;
            repair.Click += (s, e) =>
            {
                if (retry != null) { var r = retry; retry = null; Reset(); new Thread(() => r()) { IsBackground = true }.Start(); return; }
                Program.StartRepair(); Close();
            };
            close.Click += (s, e) => Close();
            // to the connect screen, when this PC has no install of its own
            pick = Ui.Btn("เชื่อมต่อ server", false); pick.SetBounds(40, 252, 140, 34); pick.Visible = false;
            pick.Click += (s, e) => { Program.Relaunch("--pick"); Close(); };
            Controls.AddRange(new Control[] { pic, title, version, bar, log1, log2, repair, close, pick });
            foreach (Control c in Controls) if (!(c is Button)) Ui.Draggable(c, this);
            Ui.Draggable(this, this);
            Shown += (s, e) => new Thread(Work) { IsBackground = true }.Start();
        }

        void UI(Action a) { if (IsHandleCreated && !IsDisposed) BeginInvoke(a); }

        void Say(string line, int pct = -1)
        {
            UI(() => { log1.Text = log2.Text; log2.Text = line; if (pct >= 0) bar.Value = pct; });
        }

        Action retry;            // set: the left button runs this instead of the repair

        void Reset()
        {
            bar.Failed = false; log1.ForeColor = Ui.Muted; repair.Visible = false; close.Visible = false; pick.Visible = false;
        }

        void FailRetry(string what, string fix, string button, Action action)
        {
            retry = action;
            UI(() => { repair.Text = button; repair.Width = 170; repair.Left = 100; close.Left = 290; });
            Fail(what, fix, true);
        }

        void Fail(string what, string fix, bool canRepair)
        {
            UI(() =>
            {
                bar.Failed = true;
                log1.Text = "✗ " + what; log1.ForeColor = Ui.Bad;
                log2.Text = fix;
                repair.Visible = canRepair; close.Visible = true;
                if (!canRepair) close.Left = (520 - close.Width) / 2;
            });
        }

        void Work()
        {
            if (App.Remote) { WorkRemote(); return; }
            try
            {
                Say("ตรวจ WSL...", 4);
                if (Path.IsPathRooted(Wsl.Exe) ? !File.Exists(Wsl.Exe) : Environment.GetFolderPath(Environment.SpecialFolder.Windows) != "")
                {
                    Fail("ไม่พบ WSL ในเครื่องนี้", "ติดตั้ง WSL + Ubuntu ก่อน (PowerShell: wsl --install) แล้วเปิดตัวติดตั้งของโปรแกรม", false);
                    ShowPick();
                    return;
                }
                string list = Wsl.ListVerbose(20000);
                // the app's own distro, or an install that is already there (~/r16s-app in e.g. Ubuntu)
                Say("หาโปรแกรมใน WSL...", 7);
                var picked = Wsl.PickDistro(list, Config.Get("distro"), d =>
                {
                    App.Distro = d;
                    return Wsl.Run(Wsl.Bash("test -f ~/r16s-app/backend/main.py"), null, 60000) == 0;
                });
                if (picked == null)
                {
                    App.Distro = App.OwnDistro;
                    Fail("ไม่พบ NextGen-Amplicon ใน WSL ของเครื่องนี้ (~/r16s-app)",
                         "เปิดตัวติดตั้ง (NextGen-Amplicon-Setup.exe) หรือกด \"ซ่อมการติดตั้ง\" — ใช้ server ในวง LAN: กด \"เชื่อมต่อ server\"", true);
                    ShowPick();
                    return;
                }
                App.Distro = picked;
                Config.Set("distro", picked);
                bool own = picked == App.OwnDistro;
                Say("✓ WSL: " + picked + (own ? "" : " (ติดตั้งเดิม ~/r16s-app)"), 10);

                bool appMissing = false, fatal = false;
                string firstFail = "";
                int i = 0, warns = 0;
                var raw = new System.Text.StringBuilder();
                // an older install has no desktop/ folder yet: then only the essentials are checked
                const string fallback = "A=~/r16s-app; [ -d $A/backend ] && echo '@@CHECK app ok program folder ~/r16s-app' "
                    + "|| echo '@@CHECK app fail program folder ~/r16s-app not found'; "
                    + "V=$(python3 -c \"import json;print(json.load(open('$HOME/r16s-app/version.json'))['version'])\" 2>/dev/null); "
                    + "[ -n \"$V\" ] && echo \"@@CHECK version ok version $V\" && echo \"@@VERSION $V\" "
                    + "|| echo '@@CHECK version fail version.json not readable'; "
                    + "[ -e $A/venv/bin/uvicorn ] && echo '@@CHECK venv ok backend environment (venv)' "
                    + "|| echo '@@CHECK venv fail backend environment (venv) missing'";
                Wsl.Run(Wsl.Bash("if [ -f ~/r16s-app/desktop/desktop_check.sh ]; then bash ~/r16s-app/desktop/desktop_check.sh; else " + fallback + "; fi"), line =>
                {
                    lock (raw) raw.AppendLine(line);
                    var p = Proto.Parse(line);
                    if (p.Kind == "VERSION") UI(() => version.Text = "v" + p.Args[0] + "  ·  WSL " + App.Distro);
                    var c = Checks.From(p);
                    if (c == null) return;
                    i++;
                    bool bad = !c.Ok && Checks.Fatal(c.Id);
                    if (!c.Ok && !bad) warns++;
                    Say((c.Ok ? "✓ " : bad ? "✗ " : "! ") + c.Text, 10 + i * 6);
                    if (bad) { fatal = true; if (firstFail == "") firstFail = c.Text; if (c.Id == "app") appMissing = true; }
                }, 120000);
                try { Directory.CreateDirectory(App.DataDir); File.WriteAllText(Path.Combine(App.DataDir, "checks.log"), raw.ToString()); } catch { }
                if (i == 0)
                {
                    Fail("ตรวจระบบใน WSL " + App.Distro + " ไม่ได้ (ไม่มีผลตรวจกลับมา)",
                         "ดู %LOCALAPPDATA%\\NextGen-Amplicon\\checks.log", false);
                    return;
                }
                if (fatal)
                {
                    Fail(appMissing ? "ยังไม่ได้ติดตั้งโปรแกรมใน WSL" : firstFail,
                         own ? "เปิดตัวติดตั้งแล้วเลือก \"ซ่อมการติดตั้ง\" — ระบบจะลงเฉพาะส่วนที่ขาด"
                             : "ติดตั้งเดิมใน WSL " + App.Distro + " ไม่ครบ — รัน bash ~/r16s-app/setup.sh ใน WSL", own);
                    return;
                }
                if (warns > 0) Say("! " + warns + " ส่วนเสริมยังไม่ได้ติดตั้ง (pipeline อื่นใช้ได้ตามปกติ)", 60);

                if (!BackendUp()) return;
                OpenRest();
            }
            catch (Exception ex)
            {
                Fail("เปิดโปรแกรมไม่สำเร็จ: " + ex.Message, "ลองเปิดใหม่ ถ้ายังไม่ได้ ให้เปิดตัวติดตั้งแล้วเลือกซ่อม", true);
            }
        }

        void ShowPick()
        {
            UI(() => { pick.Visible = true; repair.Left = 190; repair.Width = 130; close.Left = 330; });
        }

        // a LAN server: does it answer, is it our program, is server mode on (no login there = open to anyone)
        void WorkRemote()
        {
            try
            {
                var host = App.Url.Replace("http://", "").Replace("https://", "");
                UI(() => version.Text = App.ServerName + "  ·  " + host);
                Say("เชื่อมต่อ " + App.ServerName + " (" + host + ")...", 20);
                string js;
                try { js = new Backend().Get("/server/status", 6000); }
                catch (Exception e)
                {
                    FailRetry("ติดต่อ " + App.ServerName + " (" + host + ") ไม่ได้",
                              "ตรวจว่าเครื่อง server เปิดอยู่ และเครื่องนี้อยู่ในวง LAN เดียวกัน (" + Short(e.Message) + ")",
                              "ลองใหม่", WorkRemote);
                    ShowPick();
                    return;
                }
                var st = ServerStatus.Parse(js);
                if (!st.Ok)
                {
                    Fail("ที่อยู่ " + host + " ไม่ใช่ NextGen-Amplicon (หรือเป็นเวอร์ชันก่อน v2.57)", "แก้ที่อยู่ในหน้าเลือก server", false);
                    ShowPick();
                    return;
                }
                if (!st.Enabled)
                {
                    Fail(App.ServerName + " ยังไม่ได้เปิดโหมด server", "ให้ admin เปิดโหมด server บนเครื่องนั้นก่อน (คู่มือ desktop/SERVER-TH.md)", false);
                    ShowPick();
                    return;
                }
                UI(() => version.Text = "v" + st.Version + "  ·  " + App.ServerName + " (" + host + ")");
                Say("✓ " + App.ServerName + (st.Nickname != "" && st.Nickname != App.ServerName ? " (" + st.Nickname + ")" : "")
                    + " ออนไลน์ · v" + st.Version, 80);
                OpenRest();
            }
            catch (Exception ex)
            {
                Fail("เชื่อมต่อไม่สำเร็จ: " + ex.Message, "ลองเปิดใหม่ หรือเลือก server อื่น", false);
                ShowPick();
            }
        }

        static string Short(string s) { s = s ?? ""; return s.Length <= 60 ? s : s.Substring(0, 59) + "…"; }

        static string BackendLog { get { return Path.Combine(App.DataDir, "backend.log"); } }

        static string ReadLog()
        {
            try { using (var fs = new FileStream(BackendLog, FileMode.Open, FileAccess.Read, FileShare.ReadWrite))
                  using (var sr = new StreamReader(fs)) return sr.ReadToEnd(); }
            catch { return ""; }
        }

        // the backend answering on port 8000: reuse one that runs, else start ~/r16s-app/start.sh and wait
        bool BackendUp(bool restart = false)
        {
                var be = new Backend();
                if (restart)
                {
                    Say("ปิด backend ตัวเดิม...", 64);
                    Program.StopBackend();
                    Thread.Sleep(2000);
                }
                if (!restart && be.Alive())
                {
                    Say("✓ backend เปิดอยู่แล้ว (port 8000)", 82);
                }
                else
                {
                    Say("กำลังเปิด backend (port 8000)...", 66);
                    Program.StartBackend();
                    BackendIsOurs = true;
                    var t0 = DateTime.Now;
                    while (!be.Alive())
                    {
                        var lg = ReadLog();
                        if (lg.Contains("address already in use"))
                        {
                            FailRetry("พอร์ต 8000 มี backend ตัวเดิมค้างอยู่ แต่ไม่ตอบ",
                                      "กด \"ปิดตัวเดิมแล้วเปิดใหม่\" (งานที่กำลังรันใน backend ตัวเดิมจะหยุด)",
                                      "ปิดตัวเดิมแล้วเปิดใหม่", () => { if (BackendUp(true)) OpenRest(); });
                            return false;
                        }
                        if ((DateTime.Now - t0).TotalSeconds > 120)
                        {
                            Fail("backend ไม่ตอบภายใน 2 นาที", "ดู log: %LOCALAPPDATA%\\NextGen-Amplicon\\backend.log", false);
                            return false;
                        }
                        int pct = 66 + (int)Math.Min(16, (DateTime.Now - t0).TotalSeconds / 4);
                        UI(() => bar.Value = pct);
                        Thread.Sleep(700);
                    }
                    Say("✓ backend พร้อม", 84);
                }
                return true;
        }

        void OpenRest()
        {
            try
            {
                var be = new Backend();

                string st = "";
                // on a LAN server the server's own licence decides; nothing to activate on this PC
                if (!App.Remote)
                {
                    Say("ตรวจ license...", 90);
                    try { st = be.Get("/license/status", 8000); } catch { }
                }
                if (!App.Remote && !License.IsActive(st))
                {
                    bool ok = false;
                    Invoke((Action)(() => { using (var lf = new LicenseForm(st)) ok = lf.ShowDialog(this) == DialogResult.OK; }));
                    if (!ok) { UI(Close); return; }
                }
                Say("กำลังเปิดหน้าต่างโปรแกรม...", 96);
                bool opened = false;
                Invoke((Action)(() => opened = AppView.Open()));
                if (!opened)
                {
                    Fail("เปิดหน้าต่างโปรแกรมไม่ได้", "ไม่มีทั้ง WebView2 Runtime และ Microsoft Edge — ติดตั้ง Microsoft Edge แล้วเปิดใหม่", false);
                    return;
                }
                UI(() => bar.Value = 100);
                Thread.Sleep(900);                      // let the window come up before this one goes
                Succeeded = true;
                UI(Close);
            }
            catch (Exception ex)
            {
                Fail("เปิดโปรแกรมไม่สำเร็จ: " + ex.Message, "ลองเปิดใหม่ ถ้ายังไม่ได้ ให้เปิดตัวติดตั้งแล้วเลือกซ่อม", true);
            }
        }
    }
}
