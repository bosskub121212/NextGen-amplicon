// The licence popup, centred on screen: no key on this PC yet → contact staff, Machine ID to copy, a key box.
using System;
using System.Drawing;
using System.Windows.Forms;

namespace NgAmp
{
    public class LicenseForm : Form
    {
        readonly TextBox key;
        readonly Label status;
        readonly Button activate;

        public LicenseForm(string statusJson)
        {
            Text = App.Name + " — License";
            Icon = Ui.AppIcon;
            FormBorderStyle = FormBorderStyle.FixedDialog;
            MaximizeBox = MinimizeBox = false;
            StartPosition = FormStartPosition.CenterScreen;
            TopMost = true;
            BackColor = Color.White;
            ClientSize = new Size(500, 300);

            var warn = new PictureBox { Image = SystemIcons.Warning.ToBitmap(), Size = new Size(32, 32), Location = new Point(28, 26) };
            var head = Ui.Text("ยังไม่มี License", 15f, Ui.Ink, FontStyle.Bold); head.SetBounds(72, 24, 400, 34);
            var msg = Ui.Text("โปรดติดต่อเจ้าหน้าที่เพื่อขอ license key", 11f, Ui.Ink); msg.SetBounds(72, 58, 400, 26);
            var why = License.Message(statusJson);
            var sub = Ui.Text(string.IsNullOrEmpty(why) ? "ส่ง Machine ID ด้านล่างให้เจ้าหน้าที่ แล้ววาง key ที่ได้รับ" : why, 9f, Ui.Muted);
            sub.SetBounds(72, 84, 400, 20);

            var midLab = Ui.Text("Machine ID", 9f, Ui.Muted); midLab.SetBounds(28, 124, 100, 20);
            string mid = "";
            try { mid = License.MachineId(new Backend().Get("/license/machine-id", 5000)); } catch { }
            var midBox = new TextBox { Text = mid, ReadOnly = true, Font = new Font("Consolas", 10f), BackColor = Ui.AccentSoft,
                                       BorderStyle = BorderStyle.FixedSingle };
            midBox.SetBounds(28, 146, 340, 26);
            var copy = Ui.Btn("คัดลอก", false); copy.SetBounds(378, 144, 94, 30);
            copy.Click += (s, e) => { if (mid != "") { Clipboard.SetText(mid); copy.Text = "คัดลอกแล้ว ✓"; } };

            var keyLab = Ui.Text("License key", 9f, Ui.Muted); keyLab.SetBounds(28, 184, 100, 20);
            key = new TextBox { Font = new Font("Consolas", 10f), BorderStyle = BorderStyle.FixedSingle };
            key.SetBounds(28, 206, 444, 26);
            status = Ui.Text("", 9f, Ui.Bad); status.SetBounds(28, 236, 444, 20);

            activate = Ui.Btn("เปิดใช้งาน", true); activate.SetBounds(282, 256, 110, 34);
            var close = Ui.Btn("ปิด", false); close.SetBounds(400, 256, 72, 34);
            activate.Click += (s, e) => Activate();
            close.Click += (s, e) => { DialogResult = DialogResult.Cancel; Close(); };
            AcceptButton = activate; CancelButton = close;
            Controls.AddRange(new Control[] { warn, head, msg, sub, midLab, midBox, copy, keyLab, key, status, activate, close });
        }

        new void Activate()
        {
            var k = key.Text.Trim();
            if (k == "") { status.Text = "วาง license key ก่อน"; return; }
            activate.Enabled = false; status.ForeColor = Ui.Muted; status.Text = "กำลังตรวจ key...";
            try
            {
                var r = new Backend().Post("/license/activate", "{\"license_key\":" + Json.Quote(k) + "}");
                var st = new Backend().Get("/license/status", 5000);
                if (License.IsActive(st)) { DialogResult = DialogResult.OK; Close(); return; }
                var m = License.Message(r);
                status.ForeColor = Ui.Bad;
                status.Text = "key ใช้ไม่ได้" + (m != "" ? ": " + m : "") + " — ตรวจว่าออกให้ Machine ID นี้";
            }
            catch (Exception ex) { status.ForeColor = Ui.Bad; status.Text = "ติดต่อ backend ไม่ได้: " + ex.Message; }
            activate.Enabled = true;
        }
    }
}
