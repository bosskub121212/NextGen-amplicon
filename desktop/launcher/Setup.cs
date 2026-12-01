// NextGen-Amplicon-Setup.exe: one window, four pages — what gets installed → checks → install (bar + log) → done.
// Inside WSL it runs desktop/install_desktop.sh from GitHub; on Windows it copies the launcher, makes the
// shortcuts and an uninstall entry (per user, no admin rights).
using System;
using System.Diagnostics;
using System.Drawing;
using System.IO;
using System.Reflection;
using System.Text;
using System.Threading;
using System.Windows.Forms;
using Microsoft.Win32;

namespace NgAmp
{
    public class SetupForm : Form
    {
        readonly bool repair;
        readonly Panel page = new Panel();
        readonly Button next, cancel;
        readonly Label head;
        int step;
        string wslUser = "";
        CheckBox memBox;
        string wslPlan;                 // new .wslconfig content, or null
        Process run;
        volatile bool cancelled, running;
        StreamWriter log;
        Bar bar;
        Label stepLab, l1, l2, l3;

        public SetupForm(bool repair)
        {
            this.repair = repair;
            Text = App.Name + (repair ? " — ซ่อมการติดตั้ง" : " — ติดตั้ง");
            Icon = Ui.AppIcon;
            FormBorderStyle = FormBorderStyle.FixedSingle;
            MaximizeBox = false;
            StartPosition = FormStartPosition.CenterScreen;
            BackColor = Color.White;
            ClientSize = new Size(640, 530);

            var top = new Panel { BackColor = Ui.Accent, Bounds = new Rectangle(0, 0, 640, 76) };
            var pic = new PictureBox { Image = Ui.Logo, SizeMode = PictureBoxSizeMode.Zoom, Bounds = new Rectangle(20, 14, 48, 48) };
            head = Ui.Text(App.Name, 15f, Color.White, FontStyle.Bold); head.SetBounds(80, 12, 540, 30);
            var sub = Ui.Text(repair ? "ซ่อมการติดตั้ง: ลงเฉพาะส่วนที่ขาด" : "ตัวติดตั้งสำหรับ Windows + WSL", 9.5f, Color.FromArgb(0xdf, 0xee, 0xf0));
            sub.SetBounds(80, 42, 540, 22);
            top.Controls.AddRange(new Control[] { pic, head, sub });
            page.SetBounds(28, 92, 584, 370);
            next = Ui.Btn("ถัดไป", true); next.SetBounds(420, 480, 100, 34);
            cancel = Ui.Btn("ยกเลิก", false); cancel.SetBounds(528, 480, 84, 34);
            next.Click += (s, e) => Next();
            cancel.Click += (s, e) => Close();
            Controls.AddRange(new Control[] { top, page, next, cancel });
            FormClosing += OnClosing;
            ShowWelcome();
        }

        Label Para(string t, int y, int h, float size = 9.5f, Color? c = null, FontStyle st = FontStyle.Regular)
        {
            var l = Ui.Text(t, size, c ?? Ui.Ink, st);
            l.SetBounds(0, y, 584, h);
            page.Controls.Add(l);
            return l;
        }

        void ShowWelcome()
        {
            step = 0;
            page.Controls.Clear();
            Para(repair ? "ซ่อมการติดตั้ง NextGen-Amplicon" : "ติดตั้ง NextGen-Amplicon", 0, 28, 13f, null, FontStyle.Bold);
            Para("ตัวติดตั้งจะลงทุกอย่างในครั้งเดียว:\n"
               + "  • โปรแกรมจาก GitHub และหน้าจอโปรแกรม\n"
               + "  • Amplicon ทั้งหมด: R + DADA2, QIIME2 / VSEARCH, Emu, PICRUSt2, Tax4Fun2,\n"
               + "    LULU, BLAST, FastQC / fastp\n"
               + "  • ฐานข้อมูล SILVA, UNITE, PR2, NemaBase, MIDORI2, GTDB, fish mito\n"
               + "  • ONT WGS ทั้งหมด รวมการระบุเชื้อจาก read (Centrifuge ตาม RAM, GOTTCHA2)\n"
               + "ทั้งหมดอยู่ใน WSL ของโปรแกรมเอง (Ubuntu 24.04 ชื่อ NextGen-Amplicon) บนไดรฟ์ที่เลือกได้", 34, 140);
            Para("ใช้พื้นที่ประมาณ 60–90 GB, ต้องต่ออินเทอร์เน็ตตลอด และใช้เวลาหลายชั่วโมง ถ้าหยุดกลางทาง "
               + "เปิดตัวติดตั้งอีกครั้งจะทำต่อจากจุดเดิม", 176, 48);
            Para("ระหว่างติดตั้ง ตัวติดตั้งจะให้สิทธิ์ sudo แบบไม่ต้องใส่รหัสผ่านไว้ชั่วคราว "
               + "(ไม่ต้องพิมพ์รหัส Ubuntu ระหว่างทาง) และถอนสิทธิ์นี้คืนเมื่อติดตั้งเสร็จหรือหยุดกลางทาง", 236, 48, 9f, Ui.Muted);
            Para("ถ้า Windows ขึ้น \"Windows protected your PC\" ให้กด More info → Run anyway (ไฟล์ยังไม่มีลายเซ็นดิจิทัล)",
                 296, 40, 9f, Ui.Muted);
            next.Text = "ถัดไป"; next.Enabled = true;
        }

        void ShowChecks()
        {
            step = 1;
            page.Controls.Clear();
            Para("ตรวจเครื่องก่อนติดตั้ง", 0, 28, 13f, null, FontStyle.Bold);
            var status = Para("กำลังตรวจ...", 36, 190);
            next.Enabled = false;
            new Thread(() =>
            {
                var sb = new StringBuilder();
                bool ok = true;
                try
                {
                    string list = "";
                    if (Path.IsPathRooted(Wsl.Exe) ? !File.Exists(Wsl.Exe) : Environment.GetFolderPath(Environment.SpecialFolder.Windows) != "")
                        throw new Exception("ไม่พบ WSL — ติดตั้งก่อนด้วย PowerShell: wsl --install");
                    Wsl.Run(new ProcessStartInfo(Wsl.Exe, "-l -v") { UseShellExecute = false, CreateNoWindow = true,
                        RedirectStandardOutput = true, RedirectStandardError = true, StandardOutputEncoding = Encoding.Unicode },
                        l => list += l + "\n", 30000);
                    haveDistro = Wsl.HasDistro(list, App.Distro);
                    if (haveDistro)
                    {
                        Wsl.Run(Wsl.Bash("whoami"), l => { if (l.Trim() != "") wslUser = l.Trim(); }, 60000);
                        sb.AppendLine("✓ ใช้ WSL " + App.Distro + " ที่ติดตั้งไว้แล้ว (ผู้ใช้ " + wslUser + ")");
                        if (wslUser == "" || wslUser == "root") wslUser = App.WslUser;
                    }
                    else
                    {
                        wslUser = App.WslUser;
                        sb.AppendLine("✓ WSL พร้อม — จะสร้าง Ubuntu 24.04 ชื่อ " + App.Distro + " แยกไว้ต่างหาก");
                        sb.AppendLine("   (Ubuntu ตัวอื่นที่ใช้อยู่ในเครื่องนี้ไม่ถูกแตะ)");
                    }
                    string cur = File.Exists(WslConfig.FilePath) ? File.ReadAllText(WslConfig.FilePath) : null;
                    var have = WslConfig.ExistingMemory(cur);
                    if (have != null) sb.AppendLine("✓ WSL จำกัด RAM ไว้แล้ว (memory=" + have + ") — ไม่แก้ไข");
                    else wslPlan = WslConfig.Plan(cur, Native.RamBytes());
                }
                catch (Exception ex) { ok = false; sb.AppendLine("✗ ตรวจไม่สำเร็จ: " + ex.Message); }
                BeginInvoke((Action)(() =>
                {
                    status.Text = sb.ToString();
                    if (ok && !haveDistro) { status.Height = 82; AddLocationPicker(); }
                    if (wslPlan != null)
                    {
                        int gb = WslConfig.HalfRamGb(Native.RamBytes());
                        memBox = new CheckBox { Text = "ตั้งให้ WSL ใช้ RAM ได้ " + gb + " GB (50% ของเครื่อง) + swap 16 GB  (.wslconfig)",
                                                Checked = true, Font = Ui.F(9.5f), AutoSize = false };
                        memBox.SetBounds(0, 236, 584, 26);
                        page.Controls.Add(memBox);
                    }
                    next.Text = repair ? "เริ่มซ่อม" : "เริ่มติดตั้ง";
                    checksOk = ok;
                    UpdateFree();
                }));
            }) { IsBackground = true }.Start();
        }

        bool haveDistro, checksOk;
        TextBox locBox;
        Label freeLab;
        string location = "";

        void AddLocationPicker()
        {
            Para("เก็บ WSL ของโปรแกรม (โปรแกรม, ฐานข้อมูล, ผลงาน) ไว้ที่โฟลเดอร์:", 120, 22, 9.5f);
            locBox = new TextBox { Text = Storage.DefaultDir(Storage.FixedDrives()), Font = Ui.F(10f) };
            locBox.SetBounds(0, 146, 470, 26);
            var browse = Ui.Btn("เลือก...", false); browse.SetBounds(480, 144, 104, 30);
            browse.Click += (s, e) =>
            {
                using (var d = new FolderBrowserDialog { Description = "เลือกโฟลเดอร์ (ไดรฟ์ที่มีพื้นที่ว่างมาก)", ShowNewFolderButton = true })
                    if (d.ShowDialog(this) == DialogResult.OK) locBox.Text = Path.Combine(d.SelectedPath, "NextGen-Amplicon", "wsl");
            };
            freeLab = Para("", 178, 22, 9f, Ui.Muted);
            locBox.TextChanged += (s, e) => UpdateFree();
            page.Controls.Add(locBox); page.Controls.Add(browse);
        }

        void UpdateFree()
        {
            bool spaceOk = true;
            if (locBox != null)
            {
                long free = Storage.FreeBytes(locBox.Text);
                bool exists = Directory.Exists(locBox.Text) && Directory.GetFileSystemEntries(locBox.Text).Length > 0;
                spaceOk = free >= 100L * 1073741824L && !exists;
                freeLab.ForeColor = spaceOk ? Ui.Muted : Ui.Bad;
                freeLab.Text = free < 0 ? "ไดรฟ์นี้ใช้ไม่ได้"
                             : exists ? "โฟลเดอร์นี้มีไฟล์อยู่แล้ว — เลือกโฟลเดอร์ว่าง"
                             : "ว่าง " + (free / 1073741824L) + " GB" + (spaceOk ? " (ต้องการประมาณ 60–90 GB)" : " — ต้องการอย่างน้อย 100 GB");
            }
            else if (!haveDistro) spaceOk = false;
            next.Enabled = checksOk && spaceOk;
        }

        void ShowInstall()
        {
            if (locBox != null) location = locBox.Text.Trim();
            step = 2;
            page.Controls.Clear();
            Para(repair ? "กำลังซ่อมการติดตั้ง" : "กำลังติดตั้ง", 0, 28, 13f, null, FontStyle.Bold);
            stepLab = Para("เตรียมการ...", 40, 24, 10f);
            bar = new Bar(); bar.SetBounds(0, 72, 584, 10); page.Controls.Add(bar);
            l1 = Para("", 96, 22, 9f, Ui.Muted); l2 = Para("", 118, 22, 9f, Ui.Muted); l3 = Para("", 140, 22, 9f, Ui.Ink);
            Para("ปิดเครื่องหรือเน็ตหลุดได้ — เปิดตัวติดตั้งอีกครั้งจะทำต่อจากขั้นที่ค้าง", 180, 22, 9f, Ui.Muted);
            var logLink = new LinkLabel { Text = "เปิด log เต็ม", Font = Ui.F(9f), AutoSize = true, Location = new Point(0, 210) };
            logLink.Click += (s, e) => { try { Process.Start("notepad.exe", LogPath); } catch { } };
            page.Controls.Add(logLink);
            next.Enabled = false; next.Text = "กำลังติดตั้ง...";
            bool setMem = memBox != null && memBox.Checked;
            new Thread(() => Install(setMem)) { IsBackground = true }.Start();
        }

        static string LogPath { get { return Path.Combine(App.DataDir, "install.log"); } }

        void Line(string s)
        {
            lock (this) { try { log.WriteLine(s); } catch { } }
            var p = Proto.Parse(s);
            BeginInvoke((Action)(() =>
            {
                if (p.Kind == "STEP")
                    stepLab.Text = "ขั้น " + p.Args[0] + ": " + p.Args[1] + (p.Text == "skip" ? " (มีแล้ว ข้าม)" : "");
                else if (p.Kind == "PCT") { int v; if (int.TryParse(p.Args[0], out v)) bar.Value = v; }
                else if (p.Kind == "" && s.Trim() != "")
                { l1.Text = l2.Text; l2.Text = l3.Text; l3.Text = JobsView.Short(s.Trim(), 110); }
            }));
        }

        void Install(bool setMem)
        {
            Directory.CreateDirectory(App.DataDir);
            log = new StreamWriter(LogPath, true, Encoding.UTF8) { AutoFlush = true };
            log.WriteLine("==== " + DateTime.Now + (repair ? " repair" : " install") + " ====");
            bool done = false; string failMsg = "";
            running = true;
            try
            {
                if (setMem && wslPlan != null)
                {
                    File.WriteAllText(WslConfig.FilePath, wslPlan);
                    Line("ตั้ง .wslconfig แล้ว — รีสตาร์ต WSL");
                    Wsl.Run(new ProcessStartInfo(Wsl.Exe, "--shutdown") { UseShellExecute = false, CreateNoWindow = true,
                        RedirectStandardOutput = true, RedirectStandardError = true }, null, 60000);
                }
                if (!haveDistro && !Wsl.HasDistro(ListDistros(), App.Distro)) CreateDistro();
                haveDistro = true;
                Line("ตรวจ curl / git ใน " + App.Distro);
                Wsl.Run(Wsl.Bash("export DEBIAN_FRONTEND=noninteractive; command -v curl >/dev/null && command -v git >/dev/null"
                                 + " || (apt-get update -qq && apt-get install -y -qq curl git ca-certificates)", root: true), Line, 1800000);
                Line("ให้สิทธิ์ sudo ชั่วคราวแก่ " + wslUser);
                int rc = Wsl.Run(Wsl.Bash("printf '%s ALL=(ALL) NOPASSWD:ALL\\n' '" + wslUser + "' > /etc/sudoers.d/ngamp-install"
                                          + " && chmod 440 /etc/sudoers.d/ngamp-install", root: true), Line, 60000);
                if (rc != 0) throw new Exception("ตั้งสิทธิ์ sudo ไม่สำเร็จ (exit " + rc + ")");
                string cmd = "export DEBIAN_FRONTEND=noninteractive; "
                           + (repair ? "rm -f ~/.ngamp_install_state; " : "")
                           + "curl -fsSL " + App.RepoRaw + "desktop/install_desktop.sh -o /tmp/ngamp_install_desktop.sh"
                           + " && bash /tmp/ngamp_install_desktop.sh";
                var si = Wsl.Bash(cmd);
                run = new Process { StartInfo = si };
                DataReceivedEventHandler h = (s, e) =>
                {
                    if (e.Data == null) return;
                    Line(e.Data);
                    var p = Proto.Parse(e.Data);
                    if (p.Kind == "DONE") done = true;
                    if (p.Kind == "FAIL") failMsg = "ขั้น " + p.Args[0] + " ไม่สำเร็จ";
                };
                run.OutputDataReceived += h; run.ErrorDataReceived += h;
                run.Start(); run.BeginOutputReadLine(); run.BeginErrorReadLine();
                run.WaitForExit();
                if (!done && failMsg == "") failMsg = cancelled ? "ยกเลิกแล้ว" : "การติดตั้งหยุดกลางทาง (exit " + run.ExitCode + ")";
                if (done)
                {
                    try { InstallWindowsSide(); }
                    catch (Exception ex)
                    {
                        done = false;
                        failMsg = "ติดตั้งใน WSL เสร็จแล้ว แต่สร้างไอคอน / ตัวเปิดโปรแกรมไม่สำเร็จ: " + ex.Message;
                        Line("ERROR: " + ex);
                    }
                }
            }
            catch (Exception ex) { failMsg = ex.Message; Line("ERROR: " + ex); }
            finally
            {
                try { Wsl.Run(Wsl.Bash("rm -f /etc/sudoers.d/ngamp-install", root: true), Line, 60000); } catch { }
                Line("ถอนสิทธิ์ sudo ชั่วคราวแล้ว");
                running = false;
            }
            BeginInvoke((Action)(() => { if (done) ShowDone(); else ShowFailed(failMsg); }));
        }

        static ProcessStartInfo WslPlain(string args, bool unicode)
        {
            var si = new ProcessStartInfo(Wsl.Exe, args) { UseShellExecute = false, CreateNoWindow = true,
                RedirectStandardOutput = true, RedirectStandardError = true };
            if (unicode) si.StandardOutputEncoding = Encoding.Unicode;
            return si;
        }

        static string ListDistros()
        {
            string list = "";
            Wsl.Run(WslPlain("-l -v", true), l => list += l + "\n", 30000);
            return list;
        }

        // Ubuntu 24.04 for WSL from Canonical (checksum checked), imported as the app's own distro in `location`
        void CreateDistro()
        {
            if (string.IsNullOrEmpty(location)) throw new Exception("ยังไม่ได้เลือกโฟลเดอร์ที่เก็บ WSL");
            Directory.CreateDirectory(location);
            System.Net.ServicePointManager.SecurityProtocol |= System.Net.SecurityProtocolType.Tls12;
            var tar = Path.Combine(location, App.RootfsFile);
            string sums;
            using (var wc = new System.Net.WebClient()) sums = wc.DownloadString(App.RootfsDir + "SHA256SUMS");
            var want = Storage.ShaFor(sums, App.RootfsFile);
            if (want == null) throw new Exception("ไม่พบ checksum ของ " + App.RootfsFile);
            Line("ดาวน์โหลด Ubuntu 24.04 สำหรับ WSL (ประมาณ 350 MB)...");
            var rq = (System.Net.HttpWebRequest)System.Net.WebRequest.Create(App.RootfsDir + App.RootfsFile);
            using (var rs = rq.GetResponse())
            using (var src = rs.GetResponseStream())
            using (var dst = File.Create(tar))
            {
                long total = rs.ContentLength, got = 0; int lastPct = -1;
                var buf = new byte[1 << 20]; int n;
                while ((n = src.Read(buf, 0, buf.Length)) > 0)
                {
                    if (cancelled) throw new Exception("ยกเลิกแล้ว");
                    dst.Write(buf, 0, n); got += n;
                    int pct = total > 0 ? (int)(got * 100 / total) : -1;
                    if (pct >= 0 && pct / 10 != lastPct / 10) { lastPct = pct; Line("ดาวน์โหลด Ubuntu " + pct + "%"); }
                }
            }
            if (Storage.Sha256(tar) != want) { File.Delete(tar); throw new Exception("ไฟล์ Ubuntu ที่ดาวน์โหลดเสียหาย (checksum ไม่ตรง) — ลองใหม่"); }
            Line("สร้าง WSL " + App.Distro + " ที่ " + location + "...");
            int rc = Wsl.Run(WslPlain("--import " + App.Distro + " " + Wsl.Quote(location) + " " + Wsl.Quote(tar) + " --version 2", true), Line, 1800000);
            try { File.Delete(tar); } catch { }
            if (rc != 0 || !Wsl.HasDistro(ListDistros(), App.Distro)) throw new Exception("สร้าง WSL " + App.Distro + " ไม่สำเร็จ (exit " + rc + ")");
            rc = Wsl.Run(Wsl.Bash("id -u " + App.WslUser + " >/dev/null 2>&1 || useradd -m -s /bin/bash -G sudo " + App.WslUser
                                  + "; printf '[user]\\ndefault=" + App.WslUser + "\\n' > /etc/wsl.conf", root: true), Line, 120000);
            if (rc != 0) throw new Exception("สร้างผู้ใช้ " + App.WslUser + " ไม่สำเร็จ (exit " + rc + ")");
            Wsl.Run(WslPlain("--terminate " + App.Distro, true), null, 60000);
            Line("✓ WSL " + App.Distro + " พร้อม (ผู้ใช้ " + App.WslUser + ")");
        }

        void InstallWindowsSide()
        {
            Directory.CreateDirectory(App.InstallDir);
            var exe = Path.Combine(App.InstallDir, App.Name + ".exe");
            if (!string.Equals(Path.GetFullPath(Application.ExecutablePath), Path.GetFullPath(exe), StringComparison.OrdinalIgnoreCase))
                File.Copy(Application.ExecutablePath, exe, true);
            Shortcut(Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.DesktopDirectory), App.Name + ".lnk"), exe);
            var sm = Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.Programs), App.Name);
            Directory.CreateDirectory(sm);
            Shortcut(Path.Combine(sm, App.Name + ".lnk"), exe);
            Shortcut(Path.Combine(sm, "ซ่อมการติดตั้ง " + App.Name + ".lnk"), exe, "--install --repair");
            using (var k = Registry.CurrentUser.CreateSubKey(@"Software\Microsoft\Windows\CurrentVersion\Uninstall\" + App.Name))
            {
                k.SetValue("DisplayName", App.Name);
                k.SetValue("DisplayIcon", exe);
                k.SetValue("Publisher", "NextGen Network Corporation");
                k.SetValue("UninstallString", "\"" + exe + "\" --uninstall");
                k.SetValue("InstallLocation", App.InstallDir);
                k.SetValue("NoModify", 1); k.SetValue("NoRepair", 1);
            }
            Line("สร้างไอคอนบน Desktop และ Start menu แล้ว");
        }

        static void Shortcut(string lnk, string target, string args = "")
        {
            var t = Type.GetTypeFromProgID("WScript.Shell");
            object sh = Activator.CreateInstance(t);
            object sc = t.InvokeMember("CreateShortcut", BindingFlags.InvokeMethod, null, sh, new object[] { lnk });
            var st = sc.GetType();
            st.InvokeMember("TargetPath", BindingFlags.SetProperty, null, sc, new object[] { target });
            st.InvokeMember("Arguments", BindingFlags.SetProperty, null, sc, new object[] { args });
            st.InvokeMember("WorkingDirectory", BindingFlags.SetProperty, null, sc, new object[] { Path.GetDirectoryName(target) });
            st.InvokeMember("IconLocation", BindingFlags.SetProperty, null, sc, new object[] { target + ",0" });
            st.InvokeMember("Save", BindingFlags.InvokeMethod, null, sc, null);
        }

        CheckBox openNow;
        void ShowDone()
        {
            step = 3;
            page.Controls.Clear();
            Para("ติดตั้งเสร็จแล้ว", 0, 34, 14f, Ui.Accent, FontStyle.Bold);
            Para("เปิดโปรแกรมได้จากไอคอน NextGen-Amplicon บน Desktop หรือ Start menu\n"
               + "ครั้งแรกที่เปิด ถ้าเครื่องยังไม่มี license จะมีหน้าต่างให้คัดลอก Machine ID ไปขอ key จากเจ้าหน้าที่", 44, 60);
            openNow = new CheckBox { Text = "เปิด NextGen-Amplicon ตอนนี้", Checked = true, Font = Ui.F(10f), AutoSize = true, Location = new Point(0, 120) };
            page.Controls.Add(openNow);
            next.Text = "เสร็จสิ้น"; next.Enabled = true;
            cancel.Visible = false;
        }

        void ShowFailed(string why)
        {
            step = 4;
            bar.Failed = true;
            stepLab.ForeColor = Ui.Bad;
            stepLab.Text = "✗ " + why;
            l3.Text = "กด \"ลองอีกครั้ง\" จะทำต่อจากขั้นที่ค้าง · log อยู่ที่ " + LogPath;
            next.Text = "ลองอีกครั้ง"; next.Enabled = true;
        }

        void Next()
        {
            if (step == 0) ShowChecks();
            else if (step == 1) ShowInstall();
            else if (step == 3)
            {
                if (openNow != null && openNow.Checked)
                    Process.Start(new ProcessStartInfo(Path.Combine(App.InstallDir, App.Name + ".exe")) { UseShellExecute = false });
                Close();
            }
            else if (step == 4) ShowInstall();
        }

        void OnClosing(object s, FormClosingEventArgs e)
        {
            if (!running) return;
            var r = MessageBox.Show("กำลังติดตั้งอยู่ หยุดตอนนี้ไหม?\nเปิดตัวติดตั้งอีกครั้งจะทำต่อจากขั้นที่ค้าง", App.Name,
                                    MessageBoxButtons.YesNo, MessageBoxIcon.Question, MessageBoxDefaultButton.Button2);
            if (r != DialogResult.Yes) { e.Cancel = true; return; }
            cancelled = true;
            try { Wsl.Run(Wsl.Bash("pkill -f ngamp_install_desktop.sh; true"), null, 20000); } catch { }
            try { if (run != null && !run.HasExited) run.Kill(); } catch { }
            try { Wsl.Run(Wsl.Bash("rm -f /etc/sudoers.d/ngamp-install", root: true), null, 60000); } catch { }
        }
    }

    public static class Setup
    {
        public static int Uninstall(bool quiet)
        {
            if (!quiet && MessageBox.Show("ถอนการติดตั้ง NextGen-Amplicon ออกจาก Windows?\n\n"
                    + "ไอคอน ตัวเปิดโปรแกรม และหน้าต่างโปรแกรมจะถูกลบ\n(ขั้นถัดไปจะถามว่าจะลบ WSL ของโปรแกรมด้วยไหม)", App.Name, MessageBoxButtons.YesNo,
                    MessageBoxIcon.Question) != DialogResult.Yes) return 1;
            try { File.Delete(Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.DesktopDirectory), App.Name + ".lnk")); } catch { }
            try { Directory.Delete(Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.Programs), App.Name), true); } catch { }
            try { Registry.CurrentUser.DeleteSubKeyTree(@"Software\Microsoft\Windows\CurrentVersion\Uninstall\" + App.Name, false); } catch { }
            try { Directory.Delete(App.DataDir, true); } catch { }
            if (!quiet && MessageBox.Show("ลบ WSL \"" + App.Distro + "\" ด้วยไหม?\n\nโปรแกรม ผลงานทุกงาน และฐานข้อมูลทั้งหมดที่อยู่ในนั้นจะถูกลบถาวร "
                    + "กู้คืนไม่ได้ (Ubuntu ตัวอื่นในเครื่องไม่ถูกแตะ)\n\nกด No เพื่อเก็บไว้", App.Name, MessageBoxButtons.YesNo,
                    MessageBoxIcon.Warning, MessageBoxDefaultButton.Button2) == DialogResult.Yes)
            {
                try
                {
                    Wsl.Run(new ProcessStartInfo(Wsl.Exe, "--unregister " + App.Distro) { UseShellExecute = false, CreateNoWindow = true,
                        RedirectStandardOutput = true, RedirectStandardError = true }, null, 600000);
                }
                catch { }
            }
            // the running exe cannot delete itself: a short-lived cmd removes the folder once it has exited
            Process.Start(new ProcessStartInfo("cmd.exe", "/c ping -n 3 127.0.0.1 >nul & rmdir /s /q \"" + App.InstallDir + "\"")
                          { CreateNoWindow = true, UseShellExecute = false });
            if (!quiet) MessageBox.Show("ถอนการติดตั้งแล้ว", App.Name);
            return 0;
        }
    }
}
