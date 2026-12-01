// Start-up screen: icon, name, version, a % bar and the last two things it is doing.
// Checks the WSL side (desktop_check.sh), starts or reuses the backend, then hands over.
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
        readonly Button repair, close;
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
            repair.Click += (s, e) => { Program.StartRepair(); Close(); };
            close.Click += (s, e) => Close();
            Controls.AddRange(new Control[] { pic, title, version, bar, log1, log2, repair, close });
            foreach (Control c in Controls) if (!(c is Button)) Ui.Draggable(c, this);
            Ui.Draggable(this, this);
            Shown += (s, e) => new Thread(Work) { IsBackground = true }.Start();
        }

        void UI(Action a) { if (IsHandleCreated && !IsDisposed) BeginInvoke(a); }

        void Say(string line, int pct = -1)
        {
            UI(() => { log1.Text = log2.Text; log2.Text = line; if (pct >= 0) bar.Value = pct; });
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
            try
            {
                Say("ตรวจ WSL...", 4);
                if (Path.IsPathRooted(Wsl.Exe) ? !File.Exists(Wsl.Exe) : Environment.GetFolderPath(Environment.SpecialFolder.Windows) != "")
                {
                    Fail("ไม่พบ WSL ในเครื่องนี้", "ติดตั้ง WSL + Ubuntu ก่อน (PowerShell: wsl --install) แล้วเปิดตัวติดตั้งของโปรแกรม", false);
                    return;
                }
                string list = "";
                Wsl.Run(new ProcessStartInfo(Wsl.Exe, "-l -v") {
                    UseShellExecute = false, CreateNoWindow = true, RedirectStandardOutput = true,
                    RedirectStandardError = true, StandardOutputEncoding = System.Text.Encoding.Unicode },
                    l => list += l + "\n", 20000);
                if (!Wsl.HasDistro(list, App.Distro))
                {
                    Fail("ยังไม่ได้ติดตั้ง NextGen-Amplicon ในเครื่องนี้ (WSL: " + App.Distro + ")",
                         "เปิดตัวติดตั้ง (NextGen-Amplicon-Setup.exe) หรือกด \"ซ่อมการติดตั้ง\"", true);
                    return;
                }
                Say("✓ WSL: " + App.Distro, 10);

                bool appMissing = false, anyFail = false;
                string firstFail = "";
                int i = 0;
                Wsl.Run(Wsl.Bash("bash ~/r16s-app/desktop/desktop_check.sh 2>/dev/null || echo '@@CHECK app fail ~/r16s-app/desktop not found'"), line =>
                {
                    var p = Proto.Parse(line);
                    if (p.Kind == "VERSION") UI(() => version.Text = "v" + p.Args[0]);
                    var c = Checks.From(p);
                    if (c == null) return;
                    i++;
                    Say((c.Ok ? "✓ " : "✗ ") + c.Text, 10 + i * 6);
                    if (!c.Ok) { anyFail = true; if (firstFail == "") firstFail = c.Text; if (c.Id == "app") appMissing = true; }
                }, 120000);
                if (appMissing || anyFail)
                {
                    Fail(appMissing ? "ยังไม่ได้ติดตั้งโปรแกรมใน WSL" : firstFail,
                         "เปิดตัวติดตั้งแล้วเลือก \"ซ่อมการติดตั้ง\" — ระบบจะลงเฉพาะส่วนที่ขาด", true);
                    return;
                }

                var be = new Backend();
                if (be.Alive())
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
                        if ((DateTime.Now - t0).TotalSeconds > 120)
                        {
                            Fail("backend ไม่ตอบภายใน 2 นาที", "ดู log: %LOCALAPPDATA%\\NextGen-Amplicon\\backend.log", false);
                            return;
                        }
                        int pct = 66 + (int)Math.Min(16, (DateTime.Now - t0).TotalSeconds / 4);
                        UI(() => bar.Value = pct);
                        Thread.Sleep(700);
                    }
                    Say("✓ backend พร้อม", 84);
                }

                Say("ตรวจ license...", 90);
                string st = "";
                try { st = be.Get("/license/status", 8000); } catch { }
                if (!License.IsActive(st))
                {
                    bool ok = false;
                    Invoke((Action)(() => { using (var lf = new LicenseForm(st)) ok = lf.ShowDialog(this) == DialogResult.OK; }));
                    if (!ok) { UI(Close); return; }
                }
                Say("กำลังเปิดหน้าต่างโปรแกรม...", 96);
                bool opened = false;
                Invoke((Action)(() => opened = AppWindow.Open()));
                if (!opened)
                {
                    Fail("ไม่พบ Microsoft Edge", "โปรแกรมเปิดหน้าต่างผ่าน Edge — ติดตั้ง Microsoft Edge แล้วเปิดใหม่", false);
                    return;
                }
                UI(() => bar.Value = 100);
                Thread.Sleep(1200);                     // let the Edge window come up before this one goes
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
