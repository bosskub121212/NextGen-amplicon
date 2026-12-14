// NextGen-Amplicon desktop — logic with no window in it (unit-tested under Mono: desktop/build.sh test).
// Talks to the WSL side through the @@ lines of desktop/desktop_check.sh and desktop/install_desktop.sh,
// and to the app's backend: http://localhost:8000, or a LAN server picked on the connect screen.
using System;
using System.Collections;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Net;
using System.Text;
using System.Text.RegularExpressions;
using System.Web.Script.Serialization;

namespace NgAmp
{
    public static class App
    {
        public const string Name = "NextGen-Amplicon";
        public const string LocalUrl = "http://localhost:8000";
        public const string LocalApiUrl = "http://127.0.0.1:8000";
        // where the console is: this PC's backend, or a LAN server picked on the connect screen (phase 2)
        public static string Url = LocalUrl;
        public static string ApiUrl = LocalApiUrl;
        public static bool Remote;
        public static string ServerName = "";
        // the console as this program shows it: ?app=desktop turns on Settings → Appearance (skins)
        public static string PageUrl { get { return Url + "/?app=desktop"; } }

        public static void UseServer(string url, string name)
        {
            Url = ApiUrl = url.TrimEnd('/');
            ServerName = name ?? "";
            Remote = true;
        }

        public static void UseLocal()
        {
            Url = LocalUrl; ApiUrl = LocalApiUrl; ServerName = ""; Remote = false;
        }
        public const string RepoRaw = "https://raw.githubusercontent.com/bosskub121212/NextGen-amplicon/main/";
        // the app's own WSL distro, on the drive chosen at install (the PC's other distros are not touched)
        public const string OwnDistro = "NextGen-Amplicon";
        // the distro the launcher talks to: its own one, or an existing install (~/r16s-app in e.g. Ubuntu),
        // picked at start-up by Wsl.PickDistro
        public static string Distro = OwnDistro;
        public const string WslUser = "ngamp";
        public const string RootfsDir = "https://cloud-images.ubuntu.com/wsl/releases/24.04/current/";
        public const string RootfsFile = "ubuntu-noble-wsl-amd64-24.04lts.rootfs.tar.gz";
        public static string DataDir
        {
            get
            {
                return Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData), Name);
            }
        }
        public static string InstallDir
        {
            get
            {
                return Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
                                    "Programs", Name);
            }
        }
        public static string EdgeProfile { get { return Path.Combine(DataDir, "edge-profile"); } }
        public static string ChromeProfile { get { return Path.Combine(DataDir, "chrome-profile"); } }
        public static string WebViewData { get { return Path.Combine(DataDir, "webview2"); } }
        public static string ConfigFile { get { return Path.Combine(DataDir, "launcher.json"); } }
        public static string ServersFile { get { return Path.Combine(DataDir, "servers.json"); } }
    }

    // ── LAN servers saved on this PC (%LOCALAPPDATA%\NextGen-Amplicon\servers.json) ──
    public class ServerEntry
    {
        public string Name = "", Url = "";
    }

    public static class Servers
    {
        // "192.168.1.200" → "http://192.168.1.200:8000"; own port kept; path dropped; null when not an address
        public static string Normalize(string input)
        {
            var s = (input ?? "").Trim();
            if (s == "" || s.Any(char.IsWhiteSpace)) return null;
            if (!s.Contains("://")) s = "http://" + s;
            Uri u;
            if (!Uri.TryCreate(s, UriKind.Absolute, out u)) return null;
            if (u.Scheme != "http" && u.Scheme != "https") return null;
            if (string.IsNullOrEmpty(u.Host)) return null;
            int port = u.IsDefaultPort && !Regex.IsMatch(s, @"^\w+://[^/]+:\d+") ? 8000 : u.Port;
            if (port <= 0 || port > 65535) return null;
            return u.Scheme + "://" + u.Host + ":" + port;
        }

        // null = fine; else the reason in Thai. editIndex: the row being edited (-1 = a new one)
        public static string Validate(List<ServerEntry> list, string name, string url, int editIndex)
        {
            var n = (name ?? "").Trim();
            if (n == "") return "ใส่ชื่อเล่นของ server (เช่น NGS1)";
            if (Normalize(url) == null) return "ที่อยู่ไม่ถูกต้อง — ใส่ IP หรือชื่อเครื่อง เช่น 192.168.1.200 หรือ 192.168.1.200:8000";
            for (int i = 0; i < list.Count; i++)
                if (i != editIndex && string.Equals(list[i].Name.Trim(), n, StringComparison.OrdinalIgnoreCase))
                    return "มีชื่อเล่น \"" + n + "\" อยู่แล้ว";
            return null;
        }

        public static List<ServerEntry> Load(string path = null)
        {
            var outp = new List<ServerEntry>();
            try
            {
                var o = Json.Parse(File.ReadAllText(path ?? App.ServersFile, Encoding.UTF8));
                foreach (var s in Json.List(o, "servers"))
                {
                    var url = Normalize(Json.Str(s, "url"));
                    var name = Json.Str(s, "name").Trim();
                    if (url != null && name != "") outp.Add(new ServerEntry { Name = name, Url = url });
                }
            }
            catch { }
            return outp;
        }

        public static void Save(List<ServerEntry> list, string path = null)
        {
            var f = path ?? App.ServersFile;
            Directory.CreateDirectory(Path.GetDirectoryName(f));
            var rows = list.Select(s => new Dictionary<string, object> { { "name", s.Name }, { "url", s.Url } }).ToList();
            var tmp = f + ".tmp";
            File.WriteAllText(tmp, new JavaScriptSerializer().Serialize(new Dictionary<string, object> { { "servers", rows } }), Encoding.UTF8);
            if (File.Exists(f)) File.Delete(f);
            File.Move(tmp, f);
        }
    }

    // ── the console's server switch: the header's "NGS1 ▾" asks the program window (WebView2 messages) ──
    public static class Switcher
    {
        // what the page lists: the saved servers (the one in use marked) and whether "this PC" is offered
        public static string ListJson(List<ServerEntry> servers, bool remote, string url, bool local)
        {
            var rows = servers.Select(s => new Dictionary<string, object> {
                { "name", s.Name }, { "url", s.Url }, { "current", remote && s.Url == url } }).ToList();
            return new JavaScriptSerializer().Serialize(new Dictionary<string, object> {
                { "type", "servers" }, { "servers", rows }, { "local", local || !remote }, { "on_local", !remote } });
        }

        // the arguments the program restarts with for {"cmd":"switch","to":...} from the page; null = refused.
        // Only a saved server, this PC (when it has an install) or the connect screen: the page is the server's,
        // it cannot send the program anywhere else.
        public static string ArgsFor(string to, List<ServerEntry> servers, bool remote, string url, bool local)
        {
            to = (to ?? "").Trim();
            if (to == "pick") return "--pick";
            if (to == "local") return remote && local ? "--local" : null;
            var u = Servers.Normalize(to);
            if (u == null || (remote && u == url) || !servers.Any(s => s.Url == u)) return null;
            return Launch.RelaunchArgs(true, u);
        }
    }

    // ── GET /server/status ────────────────────────────────────────────────────
    public class ServerStatus
    {
        public bool Ok, Enabled;
        public string Nickname = "", Version = "", User = "";

        public static ServerStatus Parse(string json)
        {
            var o = Json.Parse(json) as IDictionary<string, object>;
            var s = new ServerStatus();
            if (o == null || !o.ContainsKey("enabled")) return s;
            s.Ok = true;
            s.Enabled = Json.Get(o, "enabled") is bool && (bool)Json.Get(o, "enabled");
            s.Nickname = Json.Str(o, "nickname");
            s.Version = Json.Str(o, "version");
            s.User = Json.Str(Json.Get(o, "user"), "name");
            return s;
        }
    }

    // ── which addresses the program window may show itself (the rest open in the browser) ──
    public static class Nav
    {
        public static bool SameOrigin(string url, string origin)
        {
            Uri a, b;
            if (!Uri.TryCreate(url ?? "", UriKind.Absolute, out a) || !Uri.TryCreate(origin ?? "", UriKind.Absolute, out b)) return false;
            return a.Scheme == b.Scheme && string.Equals(a.Host, b.Host, StringComparison.OrdinalIgnoreCase) && a.Port == b.Port;
        }

        public static bool Allowed(string u)
        {
            u = u ?? "";
            if (u.StartsWith("about:", StringComparison.OrdinalIgnoreCase) || u.StartsWith("data:", StringComparison.OrdinalIgnoreCase))
                return true;
            if (u.StartsWith("blob:", StringComparison.OrdinalIgnoreCase)) u = u.Substring(5);
            if (SameOrigin(u, App.Url)) return true;
            return !App.Remote && (SameOrigin(u, App.LocalUrl) || SameOrigin(u, App.LocalApiUrl));
        }
    }

    // ── connect screen or straight to this PC ────────────────────────────────
    public static class Launch
    {
        // this PC may have the app: wsl.exe and at least one distro (docker-desktop ones do not count)
        public static bool LocalFound(bool wslExe, string wslList)
        {
            return wslExe && Wsl.Names(wslList).Count > 0;
        }

        // no saved servers and a local install: start as before, no extra screen
        public static bool NeedPicker(bool force, int servers, bool localFound)
        {
            return force || servers > 0 || !localFound;
        }

        // "--connect <nickname>": straight to that server (after a self-update), or null
        public static string ConnectArg(string[] args)
        {
            var i = Array.IndexOf(args ?? new string[0], "--connect");
            return i >= 0 && i + 1 < args.Length && args[i + 1].Trim() != "" ? args[i + 1] : null;
        }

        // the arguments that bring the user back where they were after the program restarts itself (the server's
        // address, not its nickname: two saved servers may share a name)
        public static string RelaunchArgs(bool remote, string serverUrl)
        {
            return remote ? "--connect \"" + (serverUrl ?? "").Replace("\"", "") + "\"" : "--local";
        }
    }

    // ── version numbers: "2.60.0" against "2.59.0" ──────────────────────────
    public static class Versions
    {
        public static int Compare(string a, string b)
        {
            var x = Parts(a); var y = Parts(b);
            if (x.Length == 0 || y.Length == 0) return x.Length.CompareTo(y.Length);
            for (int i = 0; i < Math.Max(x.Length, y.Length); i++)
            {
                int p = i < x.Length ? x[i] : 0, q = i < y.Length ? y[i] : 0;
                if (p != q) return p.CompareTo(q);
            }
            return 0;
        }

        static int[] Parts(string v)
        {
            var outp = new List<int>();
            foreach (var s in (v ?? "").Trim().Split('.'))
            {
                int n;
                if (!int.TryParse(Regex.Match(s, @"^\d+").Value, out n)) break;
                outp.Add(n);
            }
            return outp.ToArray();
        }
    }

    // ── /desktop/launcher.json on the server: the newest NextGen-Amplicon.exe it hands out ──
    public class LauncherRelease
    {
        public bool Ok;
        public string Version = "", Sha256 = "";
        public long Size;

        public static LauncherRelease Parse(string json)
        {
            var o = Json.Parse(json);
            var r = new LauncherRelease { Version = Json.Str(o, "version").Trim(), Sha256 = Json.Str(o, "sha256").Trim().ToLowerInvariant(),
                                          Size = (long)Json.Num(o, "size") };
            /* a release without a full checksum and size is not one: a proxy page or a cut-off answer must never be installed */
            r.Ok = r.Version != "" && Versions.Compare(r.Version, "0") > 0 && Regex.IsMatch(r.Sha256, "^[0-9a-f]{64}$") && r.Size > 0;
            return r;
        }
    }

    // ── the program updates itself from the server it talks to ───────────────
    // A running exe can be renamed but not overwritten: the new one is downloaded beside it (.new), checked against
    // the server's SHA-256, then the running file becomes .old and the new one takes its name; the next start removes .old.
    public static class SelfUpdate
    {
        public const string InfoPath = "/desktop/launcher.json";
        public const string ExePath = "/desktop/NextGen-Amplicon.exe";

        // the same release is also published on GitHub (HTTPS): an exe from the LAN is installed only when GitHub lists
        // the same version and checksum — a fake or tampered server on the LAN cannot push a program to the notebooks
        public const string GitHubInfo = "desktop/release/launcher.json";

        public static bool Newer(LauncherRelease r, string mine)
        {
            return r != null && r.Ok && Versions.Compare(r.Version, mine) > 0;
        }

        public static bool Confirmed(LauncherRelease server, LauncherRelease github)
        {
            return server != null && github != null && server.Ok && github.Ok && server.Version == github.Version
                && server.Sha256 == github.Sha256 && server.Size == github.Size;
        }

        // can the program write beside itself (not Program Files, not a read-only share)
        public static bool CanWrite(string dir)
        {
            try
            {
                var t = Path.Combine(dir, ".ngamp_write_" + Guid.NewGuid().ToString("N"));
                File.WriteAllText(t, "x"); File.Delete(t);
                return true;
            }
            catch { return false; }
        }

        // null = downloaded and verified into dest; else why not (dest removed)
        public static string Download(Backend be, LauncherRelease r, string dest, int timeoutMs = 120000)
        {
            try
            {
                if (File.Exists(dest)) File.Delete(dest);
                var rq = (HttpWebRequest)WebRequest.Create(be.Base + ExePath);
                rq.Timeout = timeoutMs; rq.ReadWriteTimeout = timeoutMs; rq.Proxy = null;
                using (var rs = (HttpWebResponse)rq.GetResponse())
                using (var src = rs.GetResponseStream())
                using (var fs = File.Create(dest))
                    src.CopyTo(fs);
                var len = new FileInfo(dest).Length;
                var sha = Storage.Sha256(dest);
                if ((r.Size > 0 && len != r.Size) || (r.Sha256 != "" && sha != r.Sha256))
                {
                    File.Delete(dest);
                    return "ไฟล์ที่ได้ไม่ตรงกับบน server (ขนาด / checksum) — ลองใหม่อีกครั้ง";
                }
                return null;
            }
            catch (Exception e)
            {
                try { if (File.Exists(dest)) File.Delete(dest); } catch { }
                return e.Message;
            }
        }

        // null = the new file now has the exe's name (the running one is exe.old); else why not (exe untouched)
        public static string Swap(string exe, string newFile)
        {
            if (!File.Exists(newFile)) return "ไม่พบไฟล์ใหม่ " + newFile;
            var old = exe + ".old";
            try
            {
                if (File.Exists(old)) File.Delete(old);
                File.Move(exe, old);
            }
            catch (Exception e) { return "เปลี่ยนชื่อไฟล์เดิมไม่ได้: " + e.Message; }
            try { File.Move(newFile, exe); return null; }
            catch (Exception e)
            {
                try { File.Move(old, exe); } catch { }
                return "วางไฟล์ใหม่ไม่ได้: " + e.Message;
            }
        }

        // a download that did not finish
        public static void CleanupNew(string exe)
        {
            try { if (File.Exists(exe + ".new")) File.Delete(exe + ".new"); } catch { }
        }

        // the previous version, once the new one has started properly (its process may still be ending: retried)
        public static bool RemoveOld(string exe)
        {
            try { if (File.Exists(exe + ".old")) File.Delete(exe + ".old"); return true; } catch { return false; }
        }

        // the new version did not start: the previous one gets its name back (the new one is kept as .bad)
        public static string Rollback(string exe)
        {
            var old = exe + ".old";
            if (!File.Exists(old)) return "ไม่มีเวอร์ชันเดิมเก็บไว้";
            try
            {
                if (File.Exists(exe + ".bad")) File.Delete(exe + ".bad");
                if (File.Exists(exe)) File.Move(exe, exe + ".bad");
                File.Move(old, exe);
                return null;
            }
            catch (Exception e) { return e.Message; }
        }
    }

    // ── downloads from a server into a folder picked on this PC ──────────────
    public static class Downloads
    {
        // downloads that start within 20 s of the last one belong to the same batch: one folder question
        public static bool NeedAsk(DateTime? last, DateTime now)
        {
            return last == null || (now - last.Value).TotalSeconds > 20;
        }

        // dir\name, or dir\name (2).ext … when taken; Windows-unsafe characters become _
        public static string Target(string dir, string name, Func<string, bool> taken)
        {
            var n = (name ?? "").Trim();
            foreach (var c in Path.GetInvalidFileNameChars().Concat(new[] { ':', '?', '*', '"', '<', '>', '|', '/', '\\' }))
                n = n.Replace(c, '_');
            if (n == "" || n.Trim('.') == "") n = "download";
            // "a.fastq.gz" → stem "a", ext ".fastq.gz"; "report.v2.pdf" → "report.v2", ".pdf"
            string stem = n, ext = "";
            var m = Regex.Match(n, @"^(.+?)((\.[A-Za-z0-9]{1,5})?\.(gz|bz2|xz|zst))$", RegexOptions.IgnoreCase);
            if (m.Success) { stem = m.Groups[1].Value; ext = m.Groups[2].Value; }
            else
            {
                int dot = n.LastIndexOf('.');
                if (dot > 0) { stem = n.Substring(0, dot); ext = n.Substring(dot); }
            }
            var d = (dir ?? "").TrimEnd('\\');
            var p = d + "\\" + stem + ext;
            for (int i = 2; taken(p); i++) p = d + "\\" + stem + " (" + i + ")" + ext;
            return p;
        }
    }

    // ── %LOCALAPPDATA%\NextGen-Amplicon\launcher.json: the distro picked last time, the window size ──
    public static class Config
    {
        public static Dictionary<string, object> Load(string path = null)
        {
            try
            {
                var o = new JavaScriptSerializer().DeserializeObject(File.ReadAllText(path ?? App.ConfigFile, Encoding.UTF8))
                        as Dictionary<string, object>;
                if (o != null) return o;
            }
            catch { }
            return new Dictionary<string, object>();
        }

        public static string Get(string key, string path = null)
        {
            object v;
            return Load(path).TryGetValue(key, out v) && v != null ? v.ToString() : "";
        }

        public static void Set(string key, string value, string path = null)
        {
            try
            {
                var d = Load(path);
                d[key] = value;
                var f = path ?? App.ConfigFile;
                Directory.CreateDirectory(Path.GetDirectoryName(f));
                File.WriteAllText(f, new JavaScriptSerializer().Serialize(d), Encoding.UTF8);
            }
            catch { }
        }
    }

    // ── @@ lines ────────────────────────────────────────────────────────────
    public class ProtoLine
    {
        public string Kind = "";          // CHECK, VERSION, STEP, PCT, DONE, FAIL, or "" for a plain log line
        public string[] Args = new string[0];
        public string Text = "";          // the rest of the line after the fixed arguments
        public string Raw = "";
    }

    public static class Proto
    {
        // fixed arguments before the free text, per kind
        static readonly Dictionary<string, int> Fixed = new Dictionary<string, int> {
            {"CHECK", 2}, {"VERSION", 1}, {"STEP", 2}, {"PCT", 1}, {"DONE", 0}, {"FAIL", 1} };

        public static ProtoLine Parse(string line)
        {
            var p = new ProtoLine { Raw = line ?? "" };
            var s = (line ?? "").TrimEnd('\r', '\n');
            if (!s.StartsWith("@@")) { p.Text = s; return p; }
            var parts = s.Substring(2).Split(new[] { ' ' }, StringSplitOptions.None);
            int n;
            if (parts.Length == 0 || !Fixed.TryGetValue(parts[0], out n)) { p.Text = s; return p; }
            p.Kind = parts[0];
            p.Args = parts.Skip(1).Take(n).ToArray();
            p.Text = string.Join(" ", parts.Skip(1 + n)).Trim();
            return p;
        }
    }

    public class CheckResult
    {
        public string Id = "";
        public bool Ok;
        public string Text = "";
    }

    public static class Checks
    {
        public static readonly string[] Order = { "app", "version", "venv", "env_amp", "env_r", "env_emu", "env_wgs", "databases" };

        // without these the app cannot start; any other failed check is a warning (e.g. no ONT WGS env on an
        // amplicon-only machine) and the program still opens
        public static bool Fatal(string id) { return id == "app" || id == "version" || id == "venv"; }

        public static CheckResult From(ProtoLine p)
        {
            if (p.Kind != "CHECK" || p.Args.Length < 2) return null;
            return new CheckResult { Id = p.Args[0], Ok = p.Args[1] == "ok", Text = p.Text };
        }
    }

    // ── JSON ────────────────────────────────────────────────────────────────
    public static class Json
    {
        public static object Parse(string s)
        {
            if (string.IsNullOrWhiteSpace(s)) return null;
            try { return new JavaScriptSerializer { MaxJsonLength = int.MaxValue }.DeserializeObject(s); }
            catch { return null; }
        }

        public static object Get(object o, string key)
        {
            var d = o as IDictionary<string, object>;
            object v;
            return d != null && d.TryGetValue(key, out v) ? v : null;
        }

        public static string Str(object o, string key)
        {
            var v = Get(o, key);
            return v == null ? "" : Convert.ToString(v, System.Globalization.CultureInfo.InvariantCulture);
        }

        public static double Num(object o, string key)
        {
            var v = Get(o, key);
            try { return v == null ? 0 : Convert.ToDouble(v, System.Globalization.CultureInfo.InvariantCulture); }
            catch { return 0; }
        }

        public static IEnumerable<object> List(object o, string key)
        {
            var v = Get(o, key) as IEnumerable;
            if (v == null || v is string) return new object[0];
            return v.Cast<object>();
        }

        public static string Quote(string s)
        {
            return new JavaScriptSerializer().Serialize(s ?? "");
        }
    }

    // ── /license/status ─────────────────────────────────────────────────────
    public static class License
    {
        public static bool IsActive(string statusJson)
        {
            var o = Json.Parse(statusJson);
            var st = Json.Str(o, "status").ToLowerInvariant();
            return st == "active" || st == "dev" || st == "disabled";
        }

        public static string Message(string statusJson)
        {
            return Json.Str(Json.Parse(statusJson), "message");
        }

        public static string MachineId(string json)
        {
            return Json.Str(Json.Parse(json), "machine_id");
        }
    }

    // ── /jobs → the widget's line ────────────────────────────────────────────
    public class JobInfo
    {
        public string Id = "", Name = "", Status = "", Step = "", Owner = "";
        public int Percent;
    }

    public class JobsView
    {
        public List<JobInfo> Jobs = new List<JobInfo>();
        public List<JobInfo> Running = new List<JobInfo>();
        public int Queued;
        public bool Active { get { return Running.Count > 0 || Queued > 0; } }

        public static JobsView From(string json)
        {
            var v = new JobsView();
            foreach (var j in Json.List(Json.Parse(json), "jobs"))
            {
                var ji = new JobInfo {
                    Id = Json.Str(j, "job_id"), Name = Json.Str(j, "job_name"), Status = Json.Str(j, "status"),
                    Step = Json.Str(j, "step_label"), Percent = (int)Math.Round(Json.Num(j, "progress")),
                    Owner = Json.Str(j, "owner") };
                if (string.IsNullOrEmpty(ji.Name)) ji.Name = ji.Id;
                v.Jobs.Add(ji);
                if (ji.Status == "running") v.Running.Add(ji);
                else if (ji.Status == "queued" || ji.Status == "pending") v.Queued++;
            }
            return v;
        }

        // only the jobs this user started (a LAN server lists everyone's); nobody known yet → none
        public JobsView ForOwner(string user)
        {
            var v = new JobsView();
            if (string.IsNullOrEmpty(user)) return v;
            foreach (var j in Jobs)
            {
                if (!string.Equals(j.Owner, user, StringComparison.OrdinalIgnoreCase)) continue;
                v.Jobs.Add(j);
                if (j.Status == "running") v.Running.Add(j);
                else if (j.Status == "queued" || j.Status == "pending") v.Queued++;
            }
            return v;
        }

        public static string Short(string s, int max)
        {
            s = (s ?? "").Trim().TrimEnd('.');
            return s.Length <= max ? s : s.Substring(0, max - 1).TrimEnd() + "…";
        }

        // "U2BI-188 · DADA2 denoising 72%  +2 ในคิว"
        public string Text
        {
            get
            {
                if (Running.Count == 0)
                    return Queued > 0 ? Queued + " งานรอในคิว" : "ไม่มีงานรัน";
                var r = Running[0];
                var t = Short(r.Name, 28) + (string.IsNullOrEmpty(r.Step) ? "" : " · " + Short(r.Step, 26))
                        + " " + r.Percent + "%";
                int more = Running.Count - 1 + Queued;
                return more > 0 ? t + "  +" + more + " ในคิว" : t;
            }
        }

        public int Percent { get { return Running.Count == 0 ? 0 : Math.Max(0, Math.Min(100, Running[0].Percent)); } }

        // jobs that were running last time and are not any more: (name, status)
        public static List<JobInfo> Finished(ICollection<string> wasRunning, JobsView now)
        {
            var outp = new List<JobInfo>();
            foreach (var j in now.Jobs)
                if (wasRunning.Contains(j.Id) && j.Status != "running" && j.Status != "queued" && j.Status != "pending")
                    outp.Add(j);
            return outp;
        }
    }

    // ── when the launcher may go ─────────────────────────────────────────────
    public enum LifeAction { Stay, Exit, StopBackendAndExit }

    public static class Lifecycle
    {
        public static LifeAction Decide(bool windowOpen, bool jobsActive, bool backendIsOurs)
        {
            if (windowOpen || jobsActive) return LifeAction.Stay;
            return backendIsOurs ? LifeAction.StopBackendAndExit : LifeAction.Exit;
        }
    }

    // ── %USERPROFILE%\.wslconfig ─────────────────────────────────────────────
    public static class WslConfig
    {
        public static string FilePath
        {
            get { return Path.Combine(Environment.GetFolderPath(Environment.SpecialFolder.UserProfile), ".wslconfig"); }
        }

        public static int HalfRamGb(long ramBytes)
        {
            return (int)Math.Max(4, Math.Floor(ramBytes / 1073741824.0 / 2));
        }

        // memory limit already set (e.g. "64GB"), or null
        public static string ExistingMemory(string text)
        {
            if (text == null) return null;
            var m = Regex.Match(text, @"^\s*memory\s*=\s*(\S+)", RegexOptions.Multiline | RegexOptions.IgnoreCase);
            return m.Success ? m.Groups[1].Value : null;
        }

        // the new file content when a limit must be added, or null when the file already has one
        public static string Plan(string text, long ramBytes)
        {
            if (ExistingMemory(text) != null) return null;
            var add = "memory=" + HalfRamGb(ramBytes) + "GB\nswap=16GB\n";
            if (string.IsNullOrWhiteSpace(text)) return "[wsl2]\n" + add;
            var m = Regex.Match(text, @"^\s*\[wsl2\]\s*$", RegexOptions.Multiline | RegexOptions.IgnoreCase);
            if (!m.Success) return text.TrimEnd() + "\n\n[wsl2]\n" + add;
            int at = m.Index + m.Length;
            return text.Substring(0, at) + "\n" + add.TrimEnd('\n') + text.Substring(at);
        }
    }

    // ── HTTP to the backend ──────────────────────────────────────────────────
    public class Backend
    {
        public string Base;
        readonly string[] alts;
        // no URL: 127.0.0.1 first, then localhost — Windows resolves localhost to ::1 first, and a request to a
        // WSL backend over ::1 can wait out the whole timeout although the browser reaches it fine
        public Backend(string baseUrl = null)
        {
            alts = baseUrl != null ? new[] { baseUrl.TrimEnd('/') } : new[] { App.ApiUrl, App.Url }.Distinct().ToArray();
            Base = alts[0];
        }

        // the user's session on a LAN server ("ngamp_session=..."), taken from the program window
        public string Cookie = "";

        HttpWebRequest Make(string url, int timeoutMs)
        {
            var rq = (HttpWebRequest)WebRequest.Create(url);
            rq.Timeout = timeoutMs; rq.ReadWriteTimeout = timeoutMs; rq.Proxy = null;
            if (!string.IsNullOrEmpty(Cookie)) rq.Headers[HttpRequestHeader.Cookie] = Cookie;
            return rq;
        }

        // the server answered 401: nobody is logged in (yet), or the session ended
        public static bool IsUnauthorized(Exception e)
        {
            var h = e as HttpStatusException;
            return h != null && h.Code == 401;
        }

        static Backend() { try { ServicePointManager.DefaultConnectionLimit = Math.Max(8, ServicePointManager.DefaultConnectionLimit); } catch { } }

        public string Get(string path, int timeoutMs = 3000)
        {
            WebException last = null;
            foreach (var b in new[] { Base }.Concat(alts.Where(x => x != Base)).ToArray())
            {
                try
                {
                    var rq = Make(b + path, timeoutMs);
                    using (var rs = (HttpWebResponse)rq.GetResponse())
                    using (var sr = new StreamReader(rs.GetResponseStream(), Encoding.UTF8))
                    {
                        var t = sr.ReadToEnd();
                        Base = b;
                        return t;
                    }
                }
                catch (WebException e)
                {
                    var r = e.Response as HttpWebResponse;
                    if (r == null && e.Response == null) { last = e; continue; }
                    // the server answered with an error: release that response (.NET Framework keeps only 2
                    // connections per host, and an unreleased one blocks later requests) and pass the code on
                    var code = r != null ? (int)r.StatusCode : 0;
                    try { e.Response.Close(); } catch { }
                    throw new HttpStatusException(code, e.Message);
                }
            }
            throw last ?? new WebException("backend not reachable");
        }

        public string Post(string path, string json, int timeoutMs = 15000)
        {
            var rq = Make(Base + path, timeoutMs);
            rq.Method = "POST"; rq.ContentType = "application/json";
            var b = Encoding.UTF8.GetBytes(json);
            using (var s = rq.GetRequestStream()) s.Write(b, 0, b.Length);
            try
            {
                using (var rs = (HttpWebResponse)rq.GetResponse())
                using (var sr = new StreamReader(rs.GetResponseStream(), Encoding.UTF8))
                    return sr.ReadToEnd();
            }
            catch (WebException e)
            {
                if (e.Response == null) throw;
                using (var sr = new StreamReader(e.Response.GetResponseStream(), Encoding.UTF8))
                    return sr.ReadToEnd();
            }
        }

        public bool Alive(int timeoutMs = 3000)
        {
            try { Get("/version", timeoutMs); return true; } catch { return false; }
        }
    }

    // the backend answered with an HTTP error (the response itself is already released)
    public class HttpStatusException : WebException
    {
        public readonly int Code;
        public HttpStatusException(int code, string message) : base(message, WebExceptionStatus.ProtocolError) { Code = code; }
    }

    // ── wsl.exe ──────────────────────────────────────────────────────────────
    public static class Wsl
    {
        public static string Exe
        {
            get
            {
                var sys = Environment.GetFolderPath(Environment.SpecialFolder.Windows);
                foreach (var d in new[] { "Sysnative", "System32" })      // Sysnative: 32-bit process on 64-bit Windows
                {
                    var p = Path.Combine(sys, d, "wsl.exe");
                    if (File.Exists(p)) return p;
                }
                return "wsl.exe";
            }
        }

        // a bash command for the default distro, as the default user (or root)
        public static ProcessStartInfo Bash(string command, bool root = false)
        {
            var si = new ProcessStartInfo(Exe, BashArgs(App.Distro, command, root)) {
                UseShellExecute = false, CreateNoWindow = true,
                RedirectStandardOutput = true, RedirectStandardError = true,
                StandardOutputEncoding = Encoding.UTF8, StandardErrorEncoding = Encoding.UTF8 };
            return si;
        }

        // wsl.exe arguments for a bash command. "--exec" runs bash directly: with "--" WSL first hands the line to
        // the default shell, which expands $VAR / $(...) and re-parses the quotes before bash sees them (a command
        // with $(...) and quotes in it came out as a syntax error and printed nothing). The command itself
        // travels base64-encoded, so no character in it can be taken apart on the way.
        public static string BashArgs(string distro, string command, bool root = false)
        {
            var b64 = Convert.ToBase64String(Encoding.UTF8.GetBytes(command));
            return "-d " + distro + " " + (root ? "-u root " : "") + "--exec bash -lc "
                   + Quote("eval \"$(printf %s " + b64 + " | base64 -d)\"");
        }

        // Windows command-line quoting of one argument
        public static string Quote(string a)
        {
            return "\"" + a.Replace("\\", "\\\\").Replace("\"", "\\\"") + "\"";
        }

        // run, feed every output line to onLine, return the exit code
        public static int Run(ProcessStartInfo si, Action<string> onLine, int timeoutMs = -1)
        {
            using (var p = new Process { StartInfo = si })
            {
                DataReceivedEventHandler h = (s, e) => { if (e.Data != null && onLine != null) onLine(e.Data); };
                p.OutputDataReceived += h; p.ErrorDataReceived += h;
                p.Start(); p.BeginOutputReadLine(); p.BeginErrorReadLine();
                if (timeoutMs > 0 && !p.WaitForExit(timeoutMs)) { try { p.Kill(); } catch { } return -1; }
                p.WaitForExit();
                return p.ExitCode;
            }
        }

        // "wsl -l -v" (UTF-16 output), "" when wsl.exe is not there or does not answer
        public static string ListVerbose(int timeoutMs = 20000)
        {
            var sb = new StringBuilder();
            try
            {
                if (Path.IsPathRooted(Exe) && !File.Exists(Exe)) return "";
                Run(new ProcessStartInfo(Exe, "-l -v") {
                    UseShellExecute = false, CreateNoWindow = true, RedirectStandardOutput = true,
                    RedirectStandardError = true, StandardOutputEncoding = Encoding.Unicode },
                    l => { lock (sb) sb.Append(l).Append('\n'); }, timeoutMs);
            }
            catch { }
            return sb.ToString();
        }

        // "wsl -l -v": is a distro of this name there (the list is UTF-16; stray zero bytes ignored)
        public static bool HasDistro(string wslListVerbose, string name)
        {
            foreach (var raw in (wslListVerbose ?? "").Replace("\0", "").Split('\n'))
            {
                var parts = raw.Trim().TrimStart('*').Trim().Split(new[] { ' ', '\t' }, StringSplitOptions.RemoveEmptyEntries);
                if (parts.Length > 0 && string.Equals(parts[0], name, StringComparison.OrdinalIgnoreCase)) return true;
            }
            return false;
        }

        // every distro name in "wsl -l -v" (header and docker-desktop distros left out)
        public static List<string> Names(string wslListVerbose)
        {
            var names = new List<string>();
            foreach (var raw in (wslListVerbose ?? "").Replace("\0", "").Split('\n'))
            {
                var parts = raw.Trim().TrimStart('*').Trim().Split(new[] { ' ', '\t' }, StringSplitOptions.RemoveEmptyEntries);
                // a distro row is NAME STATE VERSION: the "no installed distributions" sentence is not one
                if (parts.Length < 3 || parts[0] == "NAME" || !parts[parts.Length - 1].All(char.IsDigit)) continue;
                if (parts[0].StartsWith("docker-desktop", StringComparison.OrdinalIgnoreCase)) continue;
                names.Add(parts[0]);
            }
            return names;
        }

        // the distro to use: the one picked last time if it is still there and still has the app, then the app's
        // own distro, then the default distro, then any other — the first that has ~/r16s-app (hasApp asks WSL)
        public static string PickDistro(string wslListVerbose, string remembered, Func<string, bool> hasApp)
        {
            var names = Names(wslListVerbose);
            var order = new List<string>();
            if (!string.IsNullOrEmpty(remembered) && names.Contains(remembered)) order.Add(remembered);
            if (names.Contains(App.OwnDistro) && !order.Contains(App.OwnDistro)) order.Add(App.OwnDistro);
            var def = DefaultDistro(wslListVerbose);
            if (def != null && names.Contains(def) && !order.Contains(def)) order.Add(def);
            foreach (var n in names) if (!order.Contains(n)) order.Add(n);
            foreach (var n in order) if (hasApp(n)) return n;
            return null;
        }

        // "wsl -l -q" is UTF-16: the default distro and whether any exists
        public static string DefaultDistro(string wslListVerbose)
        {
            foreach (var raw in (wslListVerbose ?? "").Replace("\0", "").Split('\n'))
            {
                var l = raw.Trim();
                if (l.StartsWith("*")) return l.Substring(1).Trim().Split(new[] { ' ' }, StringSplitOptions.RemoveEmptyEntries)[0];
            }
            return null;
        }
    }

    // ── where the app's distro lives ─────────────────────────────────────────
    public class DriveSpace
    {
        public string Root; public long Free; public bool IsSystem;
        public DriveSpace(string root, long free, bool isSystem) { Root = root; Free = free; IsSystem = isSystem; }
    }

    public static class Storage
    {
        // the fixed drive with the most room, preferring one that is not the Windows drive
        public static string DefaultDir(IEnumerable<DriveSpace> drives)
        {
            var list = drives.ToList();
            var pick = list.Where(d => !d.IsSystem).OrderByDescending(d => d.Free).FirstOrDefault()
                       ?? list.OrderByDescending(d => d.Free).FirstOrDefault();
            var root = pick != null ? pick.Root : "C:\\";
            return root.TrimEnd('\\') + "\\NextGen-Amplicon\\wsl";
        }

        public static List<DriveSpace> FixedDrives()
        {
            var win = Environment.GetFolderPath(Environment.SpecialFolder.Windows);
            var sys = string.IsNullOrEmpty(win) ? "C:\\" : (Path.GetPathRoot(win) ?? "C:\\");
            var outp = new List<DriveSpace>();
            foreach (var d in DriveInfo.GetDrives())
            {
                try
                {
                    if (d.DriveType == DriveType.Fixed && d.IsReady)
                        outp.Add(new DriveSpace(d.Name, d.AvailableFreeSpace, string.Equals(d.Name, sys, StringComparison.OrdinalIgnoreCase)));
                }
                catch { }
            }
            return outp;
        }

        public static long FreeBytes(string dir)
        {
            try { return new DriveInfo(Path.GetPathRoot(Path.GetFullPath(dir))).AvailableFreeSpace; } catch { return -1; }
        }

        // the SHA-256 of one file from a SHA256SUMS listing
        public static string ShaFor(string sums, string file)
        {
            foreach (var l in (sums ?? "").Split('\n'))
            {
                var p = l.Trim().Split(new[] { ' ', '*' }, StringSplitOptions.RemoveEmptyEntries);
                if (p.Length == 2 && p[1] == file) return p[0].ToLowerInvariant();
            }
            return null;
        }

        public static string Sha256(string path)
        {
            using (var sha = System.Security.Cryptography.SHA256.Create())
            using (var f = File.OpenRead(path))
                return BitConverter.ToString(sha.ComputeHash(f)).Replace("-", "").ToLowerInvariant();
        }
    }

    // ── is WSL itself usable (not just wsl.exe, which Windows ships as a stub) ──
    public static class WslReady
    {
        // from "wsl --status" (exit code + output, UTF-16 already decoded): false when WSL still has to be installed
        public static bool FromStatus(int exitCode, string output)
        {
            var t = (output ?? "").Replace("\0", "").ToLowerInvariant();
            if (t.Contains("not installed") || t.Contains("wsl --install") || t.Contains("ไม่ได้ติดตั้ง")
                || t.Contains("virtual machine platform") || t.Contains("enable the virtual") || t.Contains("0x8004032d")
                || t.Contains("0x80370102"))
                return false;
            return exitCode == 0;
        }

        // the restart is the user's decision; the installer opens itself again after it (RunOnce, this user only)
        public static string RunOnceValue(string exe) { return "\"" + exe + "\" --install --after-wsl"; }
    }

    // ── the installer's progress: %, and minutes left from what each step usually takes ──
    public static class Eta
    {
        // name → (share of the bar, usual minutes on a PC with a good connection); same names as install_desktop.sh
        public static readonly Dictionary<string, int[]> Steps = new Dictionary<string, int[]>
        {
            {"repo", new[] {2, 1}}, {"conda", new[] {3, 4}}, {"base", new[] {32, 70}}, {"java", new[] {2, 2}},
            {"extensions", new[] {8, 15}}, {"amplicon_tools", new[] {6, 10}}, {"lulu", new[] {2, 3}},
            {"amplicon_dbs", new[] {11, 30}}, {"emu_db", new[] {2, 3}}, {"wgs", new[] {15, 40}},
            {"wgs_readtax", new[] {12, 60}}, {"popgen", new[] {3, 8}}, {"check", new[] {2, 1}}
        };
        public const int PrepMinutes = 6;                 // Ubuntu download + import, before the first step

        static int Min(string name) { int[] v; return Steps.TryGetValue(name, out v) ? v[1] : 5; }

        // speed of this PC against the usual minutes, from the steps that really ran (skipped ones say nothing)
        public static double Factor(IDictionary<string, double> doneMinutes)
        {
            double act = 0, exp = 0;
            foreach (var kv in doneMinutes)
            {
                int m = Min(kv.Key);
                if (m < 2) continue;
                act += kv.Value; exp += m;
            }
            if (exp < 2) return 1.0;
            return Math.Max(0.5, Math.Min(3.0, act / exp));
        }

        // minutes left: the rest of the current step (never below a tenth of it) + every later step
        public static double MinutesLeft(IList<string> order, string current, double minutesInStep,
                                         IDictionary<string, double> doneMinutes, ICollection<string> skipped)
        {
            double f = Factor(doneMinutes);
            int i = current == null ? -1 : order.IndexOf(current);
            double left = 0;
            if (i >= 0)
            {
                double cur = Min(current) * f;
                left += Math.Max(cur - minutesInStep, cur * 0.1);
            }
            for (int k = i + 1; k < order.Count; k++)
                if (!skipped.Contains(order[k]) && !doneMinutes.ContainsKey(order[k])) left += Min(order[k]) * f;
            return left;
        }

        // the bar inside a step: from its start % towards its end %, never reaching the end before @@PCT says so
        public static int Pct(int startPct, string current, double minutesInStep, double factor)
        {
            int[] v;
            if (current == null || !Steps.TryGetValue(current, out v)) return startPct;
            double frac = Math.Min(0.95, minutesInStep / Math.Max(0.5, v[1] * factor));
            return Math.Min(99, startPct + (int)(v[0] * frac));
        }

        public static string Text(double minutes)
        {
            if (minutes < 1.5) return "อีกไม่ถึง 2 นาที";
            int m = (int)Math.Round(minutes);
            if (m < 60) return "อีกประมาณ " + m + " นาที";
            int h = m / 60; m = (m % 60) / 5 * 5;
            return "อีกประมาณ " + h + " ชม." + (m > 0 ? " " + m + " นาที" : "");
        }
    }

    // ── Microsoft Edge in app mode ───────────────────────────────────────────
    public static class Chrome
    {
        public static string Find()
        {
            var cands = new List<string>();
            foreach (var env in new[] { "ProgramFiles", "ProgramFiles(x86)", "LOCALAPPDATA" })
            {
                var b = Environment.GetEnvironmentVariable(env);
                if (!string.IsNullOrEmpty(b)) cands.Add(Path.Combine(b, "Google", "Chrome", "Application", "chrome.exe"));
            }
            return cands.FirstOrDefault(File.Exists);
        }
    }

    public static class Edge
    {
        public static string Find()
        {
            var cands = new List<string>();
            foreach (var env in new[] { "ProgramFiles(x86)", "ProgramFiles", "LOCALAPPDATA" })
            {
                var b = Environment.GetEnvironmentVariable(env);
                if (!string.IsNullOrEmpty(b)) cands.Add(Path.Combine(b, "Microsoft", "Edge", "Application", "msedge.exe"));
            }
            return cands.FirstOrDefault(File.Exists);
        }

        public static string Args(string url, string profileDir, bool remote = false)
        {
            return "--app=" + url + (profileDir == null ? "" : " --user-data-dir=" + Wsl.Quote(profileDir))
                   + " --no-first-run --no-default-browser-check --disable-features=msEdgeStartupBoost"
                   + " --window-size=1440,920" + (remote ? " " + RemoteArgs : "");
        }

        // over Remote Desktop every animated frame is sent across the network: the spinner and the moving bar of
        // the job page arrive as jerky jumps. The page already stops its animations for "reduce motion"; this
        // asks the engine for exactly that while the program runs in a remote session.
        public const string RemoteArgs = "--force-prefers-reduced-motion";
    }
}
