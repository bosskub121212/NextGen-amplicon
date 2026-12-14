// desktop/build.sh test — the launcher's logic, no windows. Exit code 1 on any failure.
using System;
using System.Collections.Generic;
using System.IO;
using System.Linq;
using System.Net;
using NgAmp;

static class CoreTests
{
    static int fails;
    static void Check(string name, bool ok, string detail = "")
    {
        Console.WriteLine((ok ? "  ok    " : "  FAIL  ") + name + (ok ? "" : "  " + detail));
        if (!ok) fails++;
    }

    static int Main(string[] args)
    {
        Console.WriteLine("Launcher core");
        var c = Checks.From(Proto.Parse("@@CHECK env_amp fail conda env ngamp-amp missing (BLAST, FastQC)"));
        Check("@@CHECK parsed: id, fail, text", c.Id == "env_amp" && !c.Ok && c.Text == "conda env ngamp-amp missing (BLAST, FastQC)", c.Text);
        var s = Proto.Parse("@@STEP 3/10 java");
        Check("@@STEP parsed", s.Kind == "STEP" && s.Args[0] == "3/10" && s.Args[1] == "java" && s.Text == "");
        Check("@@STEP skip keeps 'skip' as text", Proto.Parse("@@STEP 2/10 base skip").Text == "skip");
        Check("@@PCT / @@DONE / @@FAIL", Proto.Parse("@@PCT 47").Args[0] == "47" && Proto.Parse("@@DONE").Kind == "DONE"
              && Proto.Parse("@@FAIL wgs step 'wgs' stopped").Args[0] == "wgs");
        Check("plain line stays a log line", Proto.Parse("== reference databases").Kind == "" && Proto.Parse("@@NOPE x").Kind == "");
        Check("@@VERSION", Proto.Parse("@@VERSION 2.47.0").Args[0] == "2.47.0");

        Check("licence: active / dev / disabled open the app", License.IsActive("{\"status\":\"active\"}")
              && License.IsActive("{\"status\":\"dev\"}") && License.IsActive("{\"status\":\"disabled\"}"));
        Check("licence: no_license / expired / invalid / garbage ask for a key", !License.IsActive("{\"status\":\"no_license\"}")
              && !License.IsActive("{\"status\":\"expired\"}") && !License.IsActive("{\"status\":\"invalid\"}") && !License.IsActive("<html>"));
        Check("licence: machine id", License.MachineId("{\"machine_id\":\"3f9a12c4ab\"}") == "3f9a12c4ab");

        var jobs = "{\"jobs\":[{\"job_id\":\"a1\",\"job_name\":\"U2BI-188\",\"status\":\"running\",\"progress\":72.4,"
                 + "\"step_label\":\"DADA2 denoising...\"},{\"job_id\":\"b2\",\"job_name\":\"COI\",\"status\":\"queued\",\"progress\":0},"
                 + "{\"job_id\":\"c3\",\"job_name\":\"12S\",\"status\":\"queued\"},{\"job_id\":\"d4\",\"job_name\":\"old\",\"status\":\"completed\",\"progress\":100}]}";
        var v = JobsView.From(jobs);
        Check("jobs: 1 running, 2 queued, active", v.Running.Count == 1 && v.Queued == 2 && v.Active);
        Check("jobs: widget line", v.Text == "U2BI-188 · DADA2 denoising 72%  +2 ในคิว", v.Text);
        Check("jobs: percent", v.Percent == 72, v.Percent.ToString());
        var mixed = JobsView.From("{\"jobs\":[{\"job_id\":\"1\",\"job_name\":\"mine\",\"status\":\"running\",\"owner\":\"Boss\"},"
                  + "{\"job_id\":\"2\",\"job_name\":\"theirs\",\"status\":\"running\",\"owner\":\"bi1\"},"
                  + "{\"job_id\":\"3\",\"status\":\"queued\",\"owner\":\"bi1\"},{\"job_id\":\"4\",\"status\":\"queued\",\"owner\":\"boss\"}]}");
        var mine = mixed.ForOwner("boss");
        Check("jobs: on a server the box follows the user's own jobs (any case)", mine.Jobs.Count == 2 && mine.Running.Count == 1
              && mine.Running[0].Name == "mine" && mine.Queued == 1, mine.Text);
        Check("jobs: someone else's job does not keep the program open", !mixed.ForOwner("bi2").Active);
        Check("jobs: user not known yet -> nothing", !mixed.ForOwner("").Active && mixed.ForOwner("").Jobs.Count == 0);
        Check("jobs: owner (server mode)", JobsView.From("{\"jobs\":[{\"job_id\":\"x\",\"status\":\"running\",\"owner\":\"boss\"}]}").Jobs[0].Owner == "boss"
              && v.Jobs[0].Owner == "");
        var idle = JobsView.From("{\"jobs\":[{\"job_id\":\"d4\",\"status\":\"completed\"}]}");
        Check("jobs: none active", !idle.Active && idle.Text == "ไม่มีงานรัน", idle.Text);
        Check("jobs: long names are cut", JobsView.Short(new string('x', 40), 28).Length == 28);
        var done = JobsView.Finished(new HashSet<string> { "a1", "zz" },
                     JobsView.From("{\"jobs\":[{\"job_id\":\"a1\",\"job_name\":\"U2BI-188\",\"status\":\"completed\"}]}"));
        Check("jobs: a job that was running and is now completed is reported once", done.Count == 1 && done[0].Name == "U2BI-188");

        Check("lifecycle: window open -> stay", Lifecycle.Decide(true, false, true) == LifeAction.Stay);
        Check("lifecycle: job active, window closed -> stay", Lifecycle.Decide(false, true, true) == LifeAction.Stay);
        Check("lifecycle: nothing left, our backend -> stop it and exit", Lifecycle.Decide(false, false, true) == LifeAction.StopBackendAndExit);
        Check("lifecycle: nothing left, backend started by someone else -> exit, leave it", Lifecycle.Decide(false, false, false) == LifeAction.Exit);

        long ram128 = 128L * 1073741824L;
        Check(".wslconfig: none -> [wsl2] memory=64GB (50 %) swap=16GB", WslConfig.Plan(null, ram128) == "[wsl2]\nmemory=64GB\nswap=16GB\n", WslConfig.Plan(null, ram128));
        var withLimit = "[wsl2]\nprocessors=16\nmemory=48GB\n";
        Check(".wslconfig: a memory limit already there -> left alone", WslConfig.Plan(withLimit, ram128) == null && WslConfig.ExistingMemory(withLimit) == "48GB");
        var p2 = WslConfig.Plan("[wsl2]\nprocessors=16\n", ram128);
        Check(".wslconfig: [wsl2] without memory -> added under it, rest kept", p2 != null && p2.StartsWith("[wsl2]\nmemory=64GB\nswap=16GB") && p2.Contains("processors=16"), p2);
        var p3 = WslConfig.Plan("[experimental]\nsparseVhd=true\n", ram128);
        Check(".wslconfig: other sections only -> [wsl2] appended", p3 != null && p3.Contains("[experimental]") && p3.EndsWith("[wsl2]\nmemory=64GB\nswap=16GB\n"), p3);

        Check("wsl -l -v: default distro", Wsl.DefaultDistro("  NAME      STATE   VERSION\n* Ubuntu    Running 2\n  docker    Stopped 2\n") == "Ubuntu");
        Check("wsl -l -v: UTF-16 zero bytes ignored", Wsl.DefaultDistro("*\0 \0U\0b\0u\0n\0t\0u\0-\02\04\0.\00\04\0 \0R\0") == "Ubuntu-24.04");
        Check("wsl -l -v: no distro", Wsl.DefaultDistro("Windows Subsystem for Linux has no installed distributions.") == null);
        Check("own distro: listed", Wsl.HasDistro("  NAME              STATE    VERSION\n* Ubuntu            Running  2\n  NextGen-Amplicon  Stopped  2\n", App.OwnDistro)
              && !Wsl.HasDistro("* Ubuntu Running 2\n", App.OwnDistro) && Wsl.HasDistro("*\0 \0N\0e\0x\0t\0G\0e\0n\0-\0A\0m\0p\0l\0i\0c\0o\0n\0 \0R\0", App.OwnDistro));
        var bsi = Wsl.Bash("whoami");
        Check("every WSL command goes to the app's own distro", bsi.Arguments.StartsWith("-d NextGen-Amplicon --exec bash -lc "), bsi.Arguments);
        Check("root commands too", Wsl.Bash("id", root: true).Arguments.StartsWith("-d NextGen-Amplicon -u root --exec "), Wsl.Bash("id", root: true).Arguments);
        var drives = new[] { new DriveSpace("C:\\", 300L << 30, true), new DriveSpace("D:\\", 2200L << 30, false), new DriveSpace("E:\\", 500L << 30, false) };
        Check("storage: default on the drive with most room, not C:", Storage.DefaultDir(drives) == "D:\\NextGen-Amplicon\\wsl", Storage.DefaultDir(drives));
        Check("storage: only C: -> C:", Storage.DefaultDir(new[] { new DriveSpace("C:\\", 900L << 30, true) }) == "C:\\NextGen-Amplicon\\wsl");
        Check("rootfs checksum line found", Storage.ShaFor("aa11  other.tar.gz\n2a79bb  ubuntu-noble-wsl-amd64-24.04lts.rootfs.tar.gz\n", "ubuntu-noble-wsl-amd64-24.04lts.rootfs.tar.gz") == "2a79bb");
        Check("command quoting", Wsl.Quote("cd ~/r16s-app && \"x\"") == "\"cd ~/r16s-app && \\\"x\\\"\"");
        Check("remote desktop: animations off (reduced motion), local: unchanged",
              Edge.Args(App.Url, "p", true).EndsWith(" --force-prefers-reduced-motion") && !Edge.Args(App.Url, "p").Contains("reduced-motion"));
        Check("edge args: app window, own profile", Edge.Args(App.Url, @"C:\p\edge-profile").StartsWith("--app=http://localhost:8000 --user-data-dir=\"C:\\\\p\\\\edge-profile\""), Edge.Args(App.Url, @"C:\p\edge-profile"));

        // existing install (no own distro): use the distro that has ~/r16s-app
        var lv = "  NAME              STATE    VERSION\n* Ubuntu            Running  2\n  docker-desktop    Stopped  2\n  Debian            Stopped  2\n";
        Check("distros: names, header and docker-desktop left out",
              string.Join(",", Wsl.Names(lv)) == "Ubuntu,Debian", string.Join(",", Wsl.Names(lv)));
        Check("pick: existing install in the default distro", Wsl.PickDistro(lv, "", n => n == "Ubuntu") == "Ubuntu");
        Check("pick: the app in another distro", Wsl.PickDistro(lv, "", n => n == "Debian") == "Debian");
        Check("pick: nowhere -> null", Wsl.PickDistro(lv, "", n => false) == null);
        var asked = new List<string>();
        Wsl.PickDistro(lv + "  NextGen-Amplicon  Stopped  2\n", "Debian", n => { asked.Add(n); return false; });
        Check("pick: remembered first, then own distro, then default, then the rest",
              string.Join(",", asked) == "Debian,NextGen-Amplicon,Ubuntu", string.Join(",", asked));
        Check("pick: remembered distro gone -> not asked", !asked.Contains("Gone")
              && Wsl.PickDistro(lv, "Gone", n => n == "Ubuntu") == "Ubuntu");
        Check("checks: app / version / venv fatal, the rest warnings",
              Checks.Fatal("app") && Checks.Fatal("venv") && !Checks.Fatal("env_wgs") && !Checks.Fatal("databases"));
        var cf = Path.Combine(Path.GetTempPath(), "ngamp_cfg_" + Guid.NewGuid().ToString("N") + ".json");
        Config.Set("distro", "Ubuntu", cf); Config.Set("window", "10,10,800,600,0", cf);
        Check("config: values kept across calls", Config.Get("distro", cf) == "Ubuntu" && Config.Get("window", cf) == "10,10,800,600,0"
              && Config.Get("nothing", cf) == "" && Config.Get("distro", cf + ".missing") == "");
        try { File.Delete(cf); } catch { }

        // wsl.exe: --exec (no default shell in between), the command base64-encoded so $(...) and quotes survive
        var cmd = "V=$(python3 -c \"import json;print(1)\"); [ -n \"$V\" ] && echo '@@CHECK x ok a b'";
        var wa = Wsl.BashArgs("Ubuntu", cmd);
        var m64 = System.Text.RegularExpressions.Regex.Match(wa, @"printf %s ([A-Za-z0-9+/=]+) \| base64 -d");
        Check("wsl args: --exec bash -lc, base64 command decodes back",
              wa.StartsWith("-d Ubuntu --exec bash -lc \"eval \\\"$(printf %s ") && m64.Success
              && System.Text.Encoding.UTF8.GetString(Convert.FromBase64String(m64.Groups[1].Value)) == cmd, wa);
        Check("wsl args: root", Wsl.BashArgs("NextGen-Amplicon", "id", true).StartsWith("-d NextGen-Amplicon -u root --exec bash -lc "));
        Check("backend: default tries 127.0.0.1 first (localhost can mean ::1)", new Backend().Base == "http://127.0.0.1:8000");

        // installer: WSL readiness, minutes left
        Check("wsl --status: installed", WslReady.FromStatus(0, "Default Distribution: Ubuntu\nDefault Version: 2\n"));
        Check("wsl --status: stub says not installed",
              !WslReady.FromStatus(1, "Windows Subsystem for Linux is not installed. You can install by running 'wsl.exe --install'.")
              && !WslReady.FromStatus(0, "W\0S\0L\0 \0n\0o\0t\0 \0i\0n\0s\0t\0a\0l\0l\0e\0d\0"));
        Check("wsl --status: VM platform off", !WslReady.FromStatus(1, "Please enable the Virtual Machine Platform Windows feature"));
        Check("wsl --status: other error", !WslReady.FromStatus(-1, ""));
        Check("RunOnce reopens the installer after the restart",
              WslReady.RunOnceValue(@"C:\x\NextGen-Amplicon-Setup.exe") == "\"C:\\x\\NextGen-Amplicon-Setup.exe\" --install --after-wsl");
        var order = new List<string>(Eta.Steps.Keys);
        int wsum = 0; foreach (var sv in Eta.Steps.Values) wsum += sv[0];
        Check("eta: step shares add up to 100 %", wsum == 100, wsum.ToString());
        var none = new Dictionary<string, double>();
        double all = Eta.MinutesLeft(order, "repo", 0, none, new List<string>());
        Check("eta: whole install about 4 h at the usual speed", all > 200 && all < 280, all.ToString());
        var fin = new Dictionary<string, double> { {"repo", 1}, {"conda", 8} };        // conda twice as slow
        Check("eta: a slow PC stretches what is left", Math.Abs(Eta.Factor(fin) - 2.0) < 1e-9
              && Eta.MinutesLeft(order, "base", 0, fin, new List<string>()) > 1.9 * Eta.MinutesLeft(order, "base", 0, none, new List<string>()) - 5);
        Check("eta: skipped steps cost nothing",
              Eta.MinutesLeft(order, "repo", 0, none, new List<string> { "wgs", "wgs_readtax" }) < all - 99);
        Check("eta: an overrunning step still shows a little time left",
              Eta.MinutesLeft(order, "check", 50, none, new List<string>()) > 0);
        Check("eta: bar moves inside a step but not to its end", Eta.Pct(10, "base", 35, 1.0) == 26 && Eta.Pct(10, "base", 500, 1.0) == 40);
        Check("eta: text", Eta.Text(0.5) == "อีกไม่ถึง 2 นาที" && Eta.Text(42) == "อีกประมาณ 42 นาที"
              && Eta.Text(185) == "อีกประมาณ 3 ชม. 5 นาที" && Eta.Text(120) == "อีกประมาณ 2 ชม.");

        // ── phase 2: LAN servers ──
        Check("servers: bare IP gets http:// and :8000", Servers.Normalize("192.168.1.200") == "http://192.168.1.200:8000", Servers.Normalize("192.168.1.200"));
        Check("servers: own port kept, path and slash dropped", Servers.Normalize(" http://192.168.1.140:8001/beta/ ") == "http://192.168.1.140:8001");
        Check("servers: host name ok", Servers.Normalize("ngs1.local") == "http://ngs1.local:8000");
        Check("servers: garbage / empty / bad port -> null", Servers.Normalize("") == null && Servers.Normalize("a b") == null
              && Servers.Normalize("1.2.3.4:99999") == null && Servers.Normalize("ftp://x") == null);
        var sl = new List<ServerEntry> { new ServerEntry { Name = "NGS1", Url = "http://192.168.1.200:8000" } };
        Check("servers: nickname needed", Servers.Validate(sl, " ", "192.168.1.140", -1) != null);
        Check("servers: duplicate nickname (any case) refused", Servers.Validate(sl, "ngs1", "192.168.1.140", -1) != null);
        Check("servers: same nickname when editing that row is fine", Servers.Validate(sl, "NGS1", "192.168.1.201", 0) == null);
        Check("servers: bad address refused", Servers.Validate(sl, "NGS2", "a b", -1) != null);
        Check("servers: new one ok", Servers.Validate(sl, "NGS2", "192.168.1.140", -1) == null);
        var sf = Path.Combine(Path.GetTempPath(), "ngamp_srv_" + Guid.NewGuid().ToString("N") + ".json");
        sl.Add(new ServerEntry { Name = "NGS2 ทดสอบ", Url = "http://192.168.1.140:8000" });
        Servers.Save(sl, sf);
        var back = Servers.Load(sf);
        Check("servers: saved list loads back in order (Thai names too)", back.Count == 2 && back[1].Name == "NGS2 ทดสอบ" && back[0].Url == "http://192.168.1.200:8000");
        Check("servers: missing / broken file -> empty list", Servers.Load(sf + ".none").Count == 0);
        File.WriteAllText(sf, "{not json"); Check("servers: broken json -> empty", Servers.Load(sf).Count == 0);
        try { File.Delete(sf); } catch { }

        var st = ServerStatus.Parse("{\"enabled\":true,\"nickname\":\"NGS1\",\"version\":\"2.58.0\",\"user\":{\"name\":\"boss\"}}");
        Check("status: server mode on, nickname, version, user", st.Ok && st.Enabled && st.Nickname == "NGS1" && st.Version == "2.58.0" && st.User == "boss");
        var st2 = ServerStatus.Parse("{\"enabled\":false,\"nickname\":\"\",\"version\":\"2.58.0\",\"user\":null}");
        Check("status: server mode off", st2.Ok && !st2.Enabled && st2.User == "");
        Check("status: not our app / nothing -> not ok", !ServerStatus.Parse("<html>").Ok && !ServerStatus.Parse(null).Ok
              && !ServerStatus.Parse("{\"detail\":\"Not Found\"}").Ok);

        Check("nav: same origin", Nav.SameOrigin("http://192.168.1.200:8000/x?y", "http://192.168.1.200:8000"));
        Check("nav: .20 is not .200, other port is not ours", !Nav.SameOrigin("http://192.168.1.20:8000/", "http://192.168.1.200:8000")
              && !Nav.SameOrigin("http://192.168.1.200:8001/", "http://192.168.1.200:8000") && !Nav.SameOrigin("garbage", "http://192.168.1.200:8000"));
        Check("nav: local mode allows localhost and 127.0.0.1:8000", Nav.Allowed("http://localhost:8000/report") && Nav.Allowed("http://127.0.0.1:8000/x")
              && Nav.Allowed("blob:http://localhost:8000/1") && !Nav.Allowed("https://www.ncbi.nlm.nih.gov/"));
        App.UseServer("http://192.168.1.200:8000", "NGS1");
        Check("remote: url, page, name", App.Remote && App.Url == "http://192.168.1.200:8000" && App.ApiUrl == App.Url
              && App.PageUrl == "http://192.168.1.200:8000/?app=desktop" && App.ServerName == "NGS1");
        Check("nav: remote mode allows the server only", Nav.Allowed("http://192.168.1.200:8000/server/download?path=x")
              && !Nav.Allowed("http://127.0.0.1:8000/") && !Nav.Allowed("http://localhost:8000/") && !Nav.Allowed("http://192.168.1.20:8000/")
              && Nav.Allowed("about:blank") && Nav.Allowed("data:text/plain,x"));
        Check("backend: remote default is the server", new Backend().Base == "http://192.168.1.200:8000");
        App.UseLocal();
        Check("local again: localhost", !App.Remote && App.Url == "http://localhost:8000" && new Backend().Base == "http://127.0.0.1:8000");

        var wsl2 = "  NAME      STATE   VERSION\n* Ubuntu    Running 2\n";
        Check("launch: local found = wsl.exe and a distro", Launch.LocalFound(true, wsl2) && !Launch.LocalFound(false, wsl2)
              && !Launch.LocalFound(true, "Windows Subsystem for Linux has no installed distributions.")
              && !Launch.LocalFound(true, "  NAME STATE VERSION\n* docker-desktop Running 2\n"));
        Check("launch: no servers + local install -> straight to local (as before)", !Launch.NeedPicker(false, 0, true));
        Check("launch: servers saved, or no local, or --pick -> picker",
              Launch.NeedPicker(false, 1, true) && Launch.NeedPicker(false, 0, false) && Launch.NeedPicker(true, 0, true));

        var t0 = new DateTime(2026, 12, 12, 10, 0, 0);
        Check("downloads: first one asks", Downloads.NeedAsk(null, t0));
        Check("downloads: next one 0.7 s later goes to the same folder", !Downloads.NeedAsk(t0, t0.AddMilliseconds(700)));
        Check("downloads: a new batch later asks again", Downloads.NeedAsk(t0, t0.AddSeconds(25)));
        var taken = new HashSet<string>(StringComparer.OrdinalIgnoreCase) { @"D:\out\a.fastq.gz", @"D:\out\a (2).fastq.gz", @"D:\out\b" };
        Check("downloads: free name kept", Downloads.Target(@"D:\out", "c.txt", taken.Contains) == @"D:\out\c.txt");
        Check("downloads: taken name -> (3), double extension kept", Downloads.Target(@"D:\out", "a.fastq.gz", taken.Contains) == @"D:\out\a (3).fastq.gz",
              Downloads.Target(@"D:\out", "a.fastq.gz", taken.Contains));
        Check("downloads: no extension", Downloads.Target(@"D:\out", "b", taken.Contains) == @"D:\out\b (2)");
        Check("downloads: bad characters / empty name made safe", Downloads.Target(@"D:\out", "x:y?.txt", taken.Contains) == @"D:\out\x_y_.txt"
              && Downloads.Target(@"D:\out", "", taken.Contains) == @"D:\out\download");

        // ── self-update of the exe ──
        Check("versions: numeric compare", Versions.Compare("2.60.0", "2.59.0") > 0 && Versions.Compare("2.59.0", "2.59.0") == 0
              && Versions.Compare("2.10.0", "2.9.9") > 0 && Versions.Compare("2.59", "2.59.0") == 0 && Versions.Compare("", "2.59.0") < 0);
        var SHA = new string('A', 64);
        var rel = LauncherRelease.Parse("{\"version\":\"2.60.0\",\"sha256\":\"" + SHA + "\",\"size\":1245184}");
        Check("release info parsed (sha lower-cased)", rel.Ok && rel.Version == "2.60.0" && rel.Sha256 == new string('a', 64) && rel.Size == 1245184);
        Check("release info: garbage / no version -> not ok", !LauncherRelease.Parse("<html>").Ok && !LauncherRelease.Parse("{\"size\":3}").Ok);
        Check("release info: no full checksum or no size -> not ok (never install a proxy page)",
              !LauncherRelease.Parse("{\"version\":\"2.60.0\",\"sha256\":\"abcd\",\"size\":5}").Ok
              && !LauncherRelease.Parse("{\"version\":\"2.60.0\",\"sha256\":\"" + SHA + "\"}").Ok);
        var gh = LauncherRelease.Parse("{\"version\":\"2.60.0\",\"sha256\":\"" + SHA + "\",\"size\":1245184}");
        var gh2 = LauncherRelease.Parse("{\"version\":\"2.60.0\",\"sha256\":\"" + new string('b', 64) + "\",\"size\":1245184}");
        Check("GitHub must list the same version and checksum", SelfUpdate.Confirmed(rel, gh) && !SelfUpdate.Confirmed(rel, gh2)
              && !SelfUpdate.Confirmed(rel, null) && !SelfUpdate.Confirmed(rel, LauncherRelease.Parse("{}")));
        Check("newer only when the server has a higher version", SelfUpdate.Newer(rel, "2.59.0") && !SelfUpdate.Newer(rel, "2.60.0")
              && !SelfUpdate.Newer(rel, "2.61.0") && !SelfUpdate.Newer(LauncherRelease.Parse("x"), "1.0"));
        var dir = Path.Combine(Path.GetTempPath(), "ngamp_su_" + Guid.NewGuid().ToString("N"));
        Directory.CreateDirectory(dir);
        var exe = Path.Combine(dir, "NextGen-Amplicon.exe");
        File.WriteAllText(exe, "OLD"); File.WriteAllText(exe + ".new", "NEW");
        var err = SelfUpdate.Swap(exe, exe + ".new");
        Check("swap: new exe in place, old kept as .old", err == null && File.ReadAllText(exe) == "NEW" && File.ReadAllText(exe + ".old") == "OLD"
              && !File.Exists(exe + ".new"), err);
        var rb = SelfUpdate.Rollback(exe);
        Check("rollback: the previous version gets its name back, the new one kept as .bad", rb == null
              && File.ReadAllText(exe) == "OLD" && File.ReadAllText(exe + ".bad") == "NEW" && !File.Exists(exe + ".old"), rb);
        File.WriteAllText(exe + ".new", "NEW2");
        SelfUpdate.Swap(exe, exe + ".new");
        Check("remove .old once the new one runs", SelfUpdate.RemoveOld(exe) && !File.Exists(exe + ".old") && File.ReadAllText(exe) == "NEW2");
        File.WriteAllText(exe + ".new", "half");
        SelfUpdate.CleanupNew(exe);
        Check("an unfinished download is removed at start", !File.Exists(exe + ".new"));
        var err2 = SelfUpdate.Swap(exe, exe + ".missing");
        Check("swap with no new file: refused, exe untouched", err2 != null && File.ReadAllText(exe) == "NEW2");
        Check("can write beside the exe (temp folder yes)", SelfUpdate.CanWrite(dir));
        try { Directory.Delete(dir, true); } catch { }
        Check("args: --connect NGS1 / --local", Launch.ConnectArg(new[] { "--connect", "NGS 2" }) == "NGS 2"
              && Launch.ConnectArg(new[] { "--pick" }) == null && Launch.ConnectArg(new[] { "--connect" }) == null);
        Check("relaunch args: back to the same server (by address), or this PC",
              Launch.RelaunchArgs(true, "http://192.168.1.200:8000") == "--connect \"http://192.168.1.200:8000\""
              && Launch.RelaunchArgs(false, "") == "--local");

        // the header's server switch
        var sw = new List<ServerEntry> { new ServerEntry { Name = "NGS1", Url = "http://192.168.1.200:8000" },
                                         new ServerEntry { Name = "NGS2", Url = "http://192.168.1.140:8000" } };
        var lj = Json.Parse(Switcher.ListJson(sw, true, "http://192.168.1.200:8000", false));
        var rows = Json.List(lj, "servers").ToList();
        Check("switch: list marks the server in use; no 'this PC' without an install",
              Json.Str(lj, "type") == "servers" && rows.Count == 2 && (bool)Json.Get(rows[0], "current") && !(bool)Json.Get(rows[1], "current")
              && !(bool)Json.Get(lj, "local") && !(bool)Json.Get(lj, "on_local"));
        var lj2 = Json.Parse(Switcher.ListJson(sw, false, App.LocalUrl, false));
        Check("switch: on this PC: 'this PC' is current, no server marked",
              (bool)Json.Get(lj2, "on_local") && (bool)Json.Get(lj2, "local") && Json.List(lj2, "servers").All(r => !(bool)Json.Get(r, "current")));
        Check("switch: to another saved server (by address, also as typed)",
              Switcher.ArgsFor("http://192.168.1.140:8000", sw, true, "http://192.168.1.200:8000", false) == "--connect \"http://192.168.1.140:8000\""
              && Switcher.ArgsFor("192.168.1.140", sw, true, "http://192.168.1.200:8000", false) == "--connect \"http://192.168.1.140:8000\"");
        Check("switch: refused: not a saved server, the same one, garbage",
              Switcher.ArgsFor("http://10.0.0.9:8000", sw, true, "http://192.168.1.200:8000", true) == null
              && Switcher.ArgsFor("http://192.168.1.200:8000", sw, true, "http://192.168.1.200:8000", true) == null
              && Switcher.ArgsFor("\" --uninstall", sw, true, "http://192.168.1.200:8000", true) == null
              && Switcher.ArgsFor("", sw, true, "http://192.168.1.200:8000", true) == null);
        Check("switch: this PC only with an install and when not already on it; the connect screen always",
              Switcher.ArgsFor("local", sw, true, "http://192.168.1.200:8000", true) == "--local"
              && Switcher.ArgsFor("local", sw, true, "http://192.168.1.200:8000", false) == null
              && Switcher.ArgsFor("local", sw, false, App.LocalUrl, true) == null
              && Switcher.ArgsFor("pick", sw, false, App.LocalUrl, true) == "--pick"
              && Switcher.ArgsFor("http://192.168.1.140:8000", sw, false, App.LocalUrl, true) == "--connect \"http://192.168.1.140:8000\"");

        if (args.Length > 0)                         // fake backend URL from build.sh
        {
            var b = new Backend(args[0]);
            Check("backend: alive", b.Alive());
            Check("backend: GET /license/status", !License.IsActive(b.Get("/license/status")));
            var r = b.Post("/license/activate", "{\"license_key\":" + Json.Quote("NG-KEY") + "}");
            Check("backend: POST /license/activate, then active", License.IsActive(b.Get("/license/status")), r);
            Check("backend: GET /jobs -> widget", JobsView.From(b.Get("/jobs")).Running.Count == 1);
            Check("backend: dead port -> not alive", !new Backend("http://127.0.0.1:9").Alive(500));
            Check("backend: /server/status parsed", ServerStatus.Parse(b.Get("/server/status")).Nickname == "FAKE");
            bool unauth = false;
            try { b.Get("/srv/jobs"); } catch (Exception e) { unauth = Backend.IsUnauthorized(e); }
            Check("backend: no session -> 401 recognised", unauth);
            var bc = new Backend(args[0]) { Cookie = "ngamp_session=tok123" };
            Check("backend: cookie sent -> jobs", JobsView.From(bc.Get("/srv/jobs")).Running.Count == 1);
            Check("backend: other errors are not 401", !Backend.IsUnauthorized(new Exception("x")));
            var info = LauncherRelease.Parse(b.Get(SelfUpdate.InfoPath));
            var d2 = Path.Combine(Path.GetTempPath(), "ngamp_dl_" + Guid.NewGuid().ToString("N"));
            Directory.CreateDirectory(d2);
            var dl = SelfUpdate.Download(b, info, Path.Combine(d2, "x.new"));
            Check("download: from the server, checked against its SHA-256", info.Ok && dl == null
                  && File.ReadAllText(Path.Combine(d2, "x.new")) == "EXE-BYTES", dl);
            info.Sha256 = "00";
            var bad = SelfUpdate.Download(b, info, Path.Combine(d2, "y.new"));
            Check("download: wrong checksum -> refused, nothing left behind", bad != null && !File.Exists(Path.Combine(d2, "y.new")));
            try { Directory.Delete(d2, true); } catch { }
            // every 401 response must be released: .NET Framework keeps 2 connections per host, and two held
            // ones made every later request wait out its timeout
            int u401 = 0;
            var t401 = DateTime.Now;
            for (int i = 0; i < 6; i++) { try { b.Get("/srv/jobs", 3000); } catch (Exception e) { if (Backend.IsUnauthorized(e)) u401++; } }
            bool after = false;
            try { after = JobsView.From(bc.Get("/srv/jobs", 3000)).Running.Count == 1; } catch { }
            Check("backend: six 401s in a row, the next request still answers at once", u401 == 6 && after
                  && (DateTime.Now - t401).TotalSeconds < 5, u401 + " " + after + " " + (DateTime.Now - t401).TotalSeconds);
            bool nf = false;
            try { b.Get("/nothing-here"); } catch (Exception e) { nf = !Backend.IsUnauthorized(e) && e is WebException; }
            Check("backend: a 404 is still a WebException, not a 401", nf);
        }
        Console.WriteLine(fails == 0 ? "all launcher core checks passed" : fails + " check(s) failed");
        return fails == 0 ? 0 : 1;
    }
}
