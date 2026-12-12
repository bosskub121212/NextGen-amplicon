// The connect screen (LAN server mode, phase 2): the servers saved on this PC by nickname, whether each answers
// and which version it runs, plus "This PC" when a local WSL install may be here. Picks where the program
// connects before anything else starts; add / edit / remove are kept in %LOCALAPPDATA%\NextGen-Amplicon\servers.json.
using System;
using System.Collections.Generic;
using System.Drawing;
using System.Linq;
using System.Threading;
using System.Windows.Forms;

namespace NgAmp
{
    public class ServerPicker : Form
    {
        readonly List<ServerEntry> servers;
        bool localFound;
        readonly ListView list;
        readonly Button connect, add, edit, remove, refresh, close;
        int checkRound;
        bool userPicked;                  // the user moved the selection: a late "This PC" row does not take it

        // what was picked: a server, or null with Local = true for this PC
        public ServerEntry Choice { get; private set; }
        public bool Local { get; private set; }

        // probe: look for a WSL install in the background and add "This PC" when there is one
        public ServerPicker(List<ServerEntry> servers, bool localFound, bool probe = false)
        {
            this.servers = servers;
            this.localFound = localFound;
            Text = App.Name + " — เลือก server";
            Icon = Ui.AppIcon;
            FormBorderStyle = FormBorderStyle.FixedDialog;
            MaximizeBox = MinimizeBox = false;
            StartPosition = FormStartPosition.CenterScreen;
            BackColor = Color.White;
            ClientSize = new Size(700, 440);
            ShowInTaskbar = true;

            var pic = new PictureBox { Image = Ui.Logo, SizeMode = PictureBoxSizeMode.Zoom, Size = new Size(44, 44), Location = new Point(24, 18) };
            var head = Ui.Text(App.Name, 15f, Ui.Ink, FontStyle.Bold); head.SetBounds(78, 16, 560, 30);
            var sub = Ui.Text("เลือกเครื่องที่จะใช้งาน แล้วกด เชื่อมต่อ (หรือดับเบิลคลิก)", 9.5f, Ui.Muted); sub.SetBounds(80, 44, 560, 20);

            list = new ListView {
                View = View.Details, FullRowSelect = true, MultiSelect = false, HideSelection = false,
                Font = Ui.F(10f), BorderStyle = BorderStyle.FixedSingle, HeaderStyle = ColumnHeaderStyle.Nonclickable };
            list.SetBounds(24, 80, 652, 290);
            list.Columns.Add("ชื่อเล่น", 150);
            list.Columns.Add("ที่อยู่", 210);
            list.Columns.Add("สถานะ", 190);
            list.Columns.Add("เวอร์ชัน", 80);
            list.DoubleClick += (s, e) => Connect();
            list.SelectedIndexChanged += (s, e) => Buttons();
            list.KeyDown += (s, e) => { userPicked = true; if (e.KeyCode == Keys.Delete) Remove(); };
            list.MouseDown += (s, e) => userPicked = true;

            add = Ui.Btn("เพิ่ม...", false); add.SetBounds(24, 386, 86, 34);
            edit = Ui.Btn("แก้ไข...", false); edit.SetBounds(116, 386, 86, 34);
            remove = Ui.Btn("ลบ", false); remove.SetBounds(208, 386, 70, 34);
            refresh = Ui.Btn("ตรวจใหม่", false); refresh.SetBounds(284, 386, 90, 34);
            connect = Ui.Btn("เชื่อมต่อ", true); connect.SetBounds(476, 386, 110, 34);
            close = Ui.Btn("ปิด", false); close.SetBounds(594, 386, 82, 34);
            add.Click += (s, e) => Edit(-1);
            edit.Click += (s, e) => { var i = SelectedServer(); if (i >= 0) Edit(i); };
            remove.Click += (s, e) => Remove();
            refresh.Click += (s, e) => CheckAll();
            connect.Click += (s, e) => Connect();
            close.Click += (s, e) => { DialogResult = DialogResult.Cancel; Close(); };
            AcceptButton = connect; CancelButton = close;
            Controls.AddRange(new Control[] { pic, head, sub, list, add, edit, remove, refresh, connect, close });
            Fill(Config.Get("target"));
            Shown += (s, e) =>
            {
                if (probe)
                    new Thread(() =>
                    {
                        bool l = Program.LocalInstall();
                        try { BeginInvoke((Action)(() => { if (l && !localFound) { localFound = true; Fill(userPicked ? CurrentKey() : Config.Get("target")); CheckAll(); } })); } catch { }
                    }) { IsBackground = true }.Start();
                if (servers.Count == 0 && !localFound) Edit(-1);
                CheckAll();
            };
        }

        const string LocalTag = "\u0001local";

        void Fill(string select)
        {
            list.BeginUpdate();
            list.Items.Clear();
            foreach (var sv in servers)
            {
                var it = new ListViewItem(new[] { sv.Name, Host(sv.Url), "กำลังตรวจ...", "" }) { Tag = sv };
                list.Items.Add(it);
            }
            if (localFound)
                list.Items.Add(new ListViewItem(new[] { "เครื่องนี้ (This PC)", "WSL ในเครื่องนี้", "", "" }) { Tag = LocalTag, ForeColor = Ui.Muted });
            list.EndUpdate();
            ListViewItem pick = null;
            foreach (ListViewItem it in list.Items)
            {
                var sv = it.Tag as ServerEntry;
                if ((sv != null && string.Equals(sv.Name, select, StringComparison.OrdinalIgnoreCase)) || (select == "local" && it.Tag as string == LocalTag))
                    pick = it;
            }
            if (pick == null && list.Items.Count > 0) pick = list.Items[0];
            if (pick != null) { pick.Selected = true; pick.Focused = true; pick.EnsureVisible(); }
            Buttons();
        }

        // the selected row as Fill takes it: a nickname, or "local"
        string CurrentKey()
        {
            if (list.SelectedItems.Count == 0) return Config.Get("target");
            var sv = list.SelectedItems[0].Tag as ServerEntry;
            return sv != null ? sv.Name : "local";
        }

        static string Host(string url) { return url.Replace("http://", "").Replace("https://", ""); }

        int SelectedServer()
        {
            if (list.SelectedItems.Count == 0) return -1;
            var sv = list.SelectedItems[0].Tag as ServerEntry;
            return sv == null ? -1 : servers.IndexOf(sv);
        }

        void Buttons()
        {
            bool any = list.SelectedItems.Count > 0;
            bool srv = SelectedServer() >= 0;
            connect.Enabled = any; edit.Enabled = srv; remove.Enabled = srv;
        }

        // every server's /server/status on a worker thread; rows update as answers come in
        void CheckAll()
        {
            int round = ++checkRound;
            foreach (ListViewItem it in list.Items)
            {
                var sv = it.Tag as ServerEntry;
                if (sv == null) continue;
                it.SubItems[2].Text = "กำลังตรวจ..."; it.SubItems[2].ForeColor = Ui.Muted; it.SubItems[3].Text = "";
                it.UseItemStyleForSubItems = false;
                var row = it;
                ThreadPool.QueueUserWorkItem(_ =>
                {
                    string text, ver = ""; Color col;
                    try
                    {
                        var st = ServerStatus.Parse(new Backend(sv.Url).Get("/server/status", 3000));
                        ver = st.Version;
                        if (!st.Ok) { text = "ไม่ใช่ NextGen-Amplicon"; col = Ui.Bad; }
                        else if (!st.Enabled) { text = "ออนไลน์ แต่ยังไม่เปิดโหมด server"; col = Ui.Bad; }
                        else
                        {
                            text = "● ออนไลน์" + (st.Nickname != "" && !string.Equals(st.Nickname, sv.Name, StringComparison.OrdinalIgnoreCase)
                                                  ? " (" + st.Nickname + ")" : "");
                            col = Color.FromArgb(0x1e, 0x84, 0x49);
                        }
                    }
                    catch (Exception e)
                    {
                        text = Backend.IsUnauthorized(e) ? "ออนไลน์" : "○ ติดต่อไม่ได้";
                        col = Backend.IsUnauthorized(e) ? Ui.Ink : Ui.Bad;
                    }
                    try
                    {
                        BeginInvoke((Action)(() =>
                        {
                            if (round != checkRound || row.ListView == null) return;
                            row.SubItems[2].Text = text; row.SubItems[2].ForeColor = col;
                            row.SubItems[3].Text = ver == "" ? "" : "v" + ver;
                        }));
                    }
                    catch { }
                });
            }
        }

        void Edit(int index)
        {
            var cur = index >= 0 ? servers[index] : null;
            using (var f = new ServerEditForm(servers, index))
            {
                if (f.ShowDialog(this) != DialogResult.OK) return;
                if (cur != null) { cur.Name = f.EntryName; cur.Url = f.EntryUrl; }
                else servers.Add(new ServerEntry { Name = f.EntryName, Url = f.EntryUrl });
                if (!Save()) return;
                Fill(f.EntryName);
                CheckAll();
            }
        }

        void Remove()
        {
            int i = SelectedServer();
            if (i < 0) return;
            if (MessageBox.Show(this, "ลบ \"" + servers[i].Name + "\" (" + Host(servers[i].Url) + ") ออกจากรายการ?\n\n(ลบแค่ในเครื่องนี้ ไม่แตะอะไรบน server)",
                                App.Name, MessageBoxButtons.YesNo, MessageBoxIcon.Question, MessageBoxDefaultButton.Button2) != DialogResult.Yes)
                return;
            servers.RemoveAt(i);
            if (!Save()) return;
            Fill(Config.Get("target"));
            CheckAll();
        }

        bool Save()
        {
            try { Servers.Save(servers); return true; }
            catch (Exception e)
            {
                MessageBox.Show(this, "บันทึกรายการ server ไม่ได้: " + e.Message, App.Name, MessageBoxButtons.OK, MessageBoxIcon.Warning);
                return false;
            }
        }

        void Connect()
        {
            if (list.SelectedItems.Count == 0) return;
            var it = list.SelectedItems[0];
            if (it.Tag as string == LocalTag) { Local = true; Config.Set("target", "local"); }
            else
            {
                Choice = (ServerEntry)it.Tag;
                Config.Set("target", Choice.Name);
            }
            DialogResult = DialogResult.OK;
            Close();
        }
    }

    // add / edit one server: nickname + address
    public class ServerEditForm : Form
    {
        readonly TextBox name, addr;
        readonly Label err;
        readonly List<ServerEntry> servers;
        readonly int index;
        public string EntryName { get; private set; }
        public string EntryUrl { get; private set; }

        public ServerEditForm(List<ServerEntry> servers, int index)
        {
            this.servers = servers; this.index = index;
            Text = index >= 0 ? "แก้ไข server" : "เพิ่ม server";
            Icon = Ui.AppIcon;
            FormBorderStyle = FormBorderStyle.FixedDialog;
            MaximizeBox = MinimizeBox = false;
            StartPosition = FormStartPosition.CenterParent;
            BackColor = Color.White;
            ClientSize = new Size(460, 250);
            ShowInTaskbar = false;

            var l1 = Ui.Text("ชื่อเล่น (ตั้งเองได้ เช่น NGS1)", 9.5f, Ui.Muted); l1.SetBounds(24, 18, 400, 20);
            name = new TextBox { Font = Ui.F(11f), BorderStyle = BorderStyle.FixedSingle };
            name.SetBounds(24, 40, 412, 28);
            var l2 = Ui.Text("ที่อยู่ของ server (IP หรือ IP:port — port เริ่มต้น 8000)", 9.5f, Ui.Muted); l2.SetBounds(24, 82, 412, 20);
            addr = new TextBox { Font = new Font("Consolas", 11f), BorderStyle = BorderStyle.FixedSingle };
            addr.SetBounds(24, 104, 412, 28);
            var hint = Ui.Text("เช่น 192.168.1.200  หรือ  192.168.1.140:8000", 9f, Ui.Muted); hint.SetBounds(24, 136, 412, 20);
            err = Ui.Text("", 9f, Ui.Bad); err.SetBounds(24, 160, 412, 36);
            var ok = Ui.Btn("บันทึก", true); ok.SetBounds(254, 202, 100, 34);
            var cancel = Ui.Btn("ยกเลิก", false); cancel.SetBounds(360, 202, 76, 34);
            ok.Click += (s, e) => Ok();
            cancel.Click += (s, e) => { DialogResult = DialogResult.Cancel; Close(); };
            AcceptButton = ok; CancelButton = cancel;
            if (index >= 0) { name.Text = servers[index].Name; addr.Text = servers[index].Url.Replace("http://", ""); }
            Controls.AddRange(new Control[] { l1, name, l2, addr, hint, err, ok, cancel });
        }

        void Ok()
        {
            var why = Servers.Validate(servers, name.Text, addr.Text, index);
            if (why != null) { err.Text = why; return; }
            EntryName = name.Text.Trim();
            EntryUrl = Servers.Normalize(addr.Text);
            DialogResult = DialogResult.OK;
            Close();
        }
    }
}
