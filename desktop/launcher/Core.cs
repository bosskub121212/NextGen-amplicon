// NextGen-Amplicon desktop — logic with no window in it (unit-tested under Mono: desktop/build.sh test).
// Talks to the WSL side through the @@ lines of desktop/desktop_check.sh and desktop/install_desktop.sh,
// and to the app's backend at http://localhost:8000.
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
        public const string Url = "http://localhost:8000";
        public const string RepoRaw = "https://raw.githubusercontent.com/bosskub121212/NextGen-amplicon/main/";
        // the app's own WSL distro, on the drive chosen at install (the PC's other distros are not touched)
        public const string Distro = "NextGen-Amplicon";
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
        public string Id = "", Name = "", Status = "", Step = "";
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
                    Step = Json.Str(j, "step_label"), Percent = (int)Math.Round(Json.Num(j, "progress")) };
                if (string.IsNullOrEmpty(ji.Name)) ji.Name = ji.Id;
                v.Jobs.Add(ji);
                if (ji.Status == "running") v.Running.Add(ji);
                else if (ji.Status == "queued" || ji.Status == "pending") v.Queued++;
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
        public Backend(string baseUrl = App.Url) { Base = baseUrl.TrimEnd('/'); }

        public string Get(string path, int timeoutMs = 3000)
        {
            var rq = (HttpWebRequest)WebRequest.Create(Base + path);
            rq.Timeout = timeoutMs; rq.ReadWriteTimeout = timeoutMs; rq.Proxy = null;
            using (var rs = (HttpWebResponse)rq.GetResponse())
            using (var sr = new StreamReader(rs.GetResponseStream(), Encoding.UTF8))
                return sr.ReadToEnd();
        }

        public string Post(string path, string json, int timeoutMs = 15000)
        {
            var rq = (HttpWebRequest)WebRequest.Create(Base + path);
            rq.Method = "POST"; rq.ContentType = "application/json"; rq.Timeout = timeoutMs; rq.Proxy = null;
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

        public bool Alive(int timeoutMs = 1500)
        {
            try { Get("/version", timeoutMs); return true; } catch { return false; }
        }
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
            var si = new ProcessStartInfo(Exe, "-d " + App.Distro + " " + (root ? "-u root " : "") + "-- bash -lc " + Quote(command)) {
                UseShellExecute = false, CreateNoWindow = true,
                RedirectStandardOutput = true, RedirectStandardError = true,
                StandardOutputEncoding = Encoding.UTF8, StandardErrorEncoding = Encoding.UTF8 };
            return si;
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

    // ── Microsoft Edge in app mode ───────────────────────────────────────────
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

        public static string Args(string url, string profileDir)
        {
            return "--app=" + url + " --user-data-dir=" + Wsl.Quote(profileDir)
                   + " --no-first-run --no-default-browser-check --disable-features=msEdgeStartupBoost"
                   + " --window-size=1440,920";
        }
    }
}
