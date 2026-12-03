// The small faded box at the bottom-right while jobs run with the window closed.
// Mouse over → full opacity; click → the app window again; right-click → Open / Quit.
using System;
using System.Drawing;
using System.Windows.Forms;

namespace NgAmp
{
    public class Widget : Form
    {
        const double Faded = 0.4;
        readonly Label line;
        readonly Bar bar;
        readonly PictureBox pic;
        public event Action OpenRequested;
        public event Action QuitRequested;
        public bool ShowingDone { get; private set; }

        public Widget()
        {
            FormBorderStyle = FormBorderStyle.None;
            ShowInTaskbar = false;
            TopMost = true;
            StartPosition = FormStartPosition.Manual;
            BackColor = Color.White;
            ClientSize = new Size(430, 54);
            Opacity = Faded;
            DoubleBuffered = true;
            Text = App.Name;
            Cursor = Cursors.Hand;

            pic = new PictureBox { Image = Ui.Logo, SizeMode = PictureBoxSizeMode.Zoom, Size = new Size(30, 30), Location = new Point(12, 12) };
            line = Ui.Text("", 9.5f, Ui.Ink); line.SetBounds(52, 9, 366, 22); line.AutoEllipsis = true;
            bar = new Bar { Height = 5 }; bar.SetBounds(52, 36, 366, 5);
            Controls.AddRange(new Control[] { pic, line, bar });

            var menu = new ContextMenuStrip();
            menu.Items.Add("เปิดโปรแกรม", null, (s, e) => { if (OpenRequested != null) OpenRequested(); });
            menu.Items.Add("ปิด NextGen-Amplicon", null, (s, e) => { if (QuitRequested != null) QuitRequested(); });
            ContextMenuStrip = menu;

            foreach (Control c in new Control[] { this, pic, line, bar })
            {
                c.MouseEnter += (s, e) => Opacity = 1.0;
                c.MouseLeave += (s, e) => { if (!ClientRectangle.Contains(PointToClient(Cursor.Position))) Opacity = Faded; };
                c.MouseClick += (s, e) =>
                {
                    if (e.Button != MouseButtons.Left) return;
                    ShowingDone = false;
                    if (OpenRequested != null) OpenRequested();
                };
                c.ContextMenuStrip = menu;
            }
            Paint += (s, e) => { using (var p = new Pen(Ui.Line)) e.Graphics.DrawRectangle(p, 0, 0, Width - 1, Height - 1); };
        }

        protected override bool ShowWithoutActivation { get { return true; } }

        protected override CreateParams CreateParams
        {
            get { var cp = base.CreateParams; cp.ExStyle |= 0x80; return cp; }   // WS_EX_TOOLWINDOW: not in Alt+Tab
        }

        public void PlaceBottomRight()
        {
            var wa = Screen.PrimaryScreen.WorkingArea;
            Location = new Point(wa.Right - Width - 16, wa.Bottom - Height - 16);
        }

        public void ShowJobs(JobsView v)
        {
            if (ShowingDone && !v.Active) return;     // keep the "done" line until clicked
            ShowingDone = false;
            // only what changed: a repaint every 3 s for nothing made the faded box flicker
            if (line.ForeColor != Ui.Ink) line.ForeColor = Ui.Ink;
            var t = "⟳ " + v.Text;
            if (line.Text != t) line.Text = t;
            if (bar.Failed) bar.Failed = false;
            if (bar.Value != v.Percent) bar.Value = v.Percent;
            if (bar.Visible != (v.Running.Count > 0)) bar.Visible = v.Running.Count > 0;
        }

        public void ShowDone(JobInfo j)
        {
            ShowingDone = true;
            bool ok = j.Status == "completed";
            line.ForeColor = ok ? Ui.Accent : Ui.Bad;
            line.Text = ok ? "✓ " + JobsView.Short(j.Name, 34) + " เสร็จแล้ว" : "✗ " + JobsView.Short(j.Name, 30) + " หยุด (" + j.Status + ")";
            bar.Failed = !ok;
            bar.Value = 100;
            bar.Visible = true;
        }
    }
}
