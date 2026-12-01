// desktop/build.sh test — the launcher's logic, no windows. Exit code 1 on any failure.
using System;
using System.Collections.Generic;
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
        Check("own distro: listed", Wsl.HasDistro("  NAME              STATE    VERSION\n* Ubuntu            Running  2\n  NextGen-Amplicon  Stopped  2\n", App.Distro)
              && !Wsl.HasDistro("* Ubuntu Running 2\n", App.Distro) && Wsl.HasDistro("*\0 \0N\0e\0x\0t\0G\0e\0n\0-\0A\0m\0p\0l\0i\0c\0o\0n\0 \0R\0", App.Distro));
        var bsi = Wsl.Bash("whoami");
        Check("every WSL command goes to the app's own distro", bsi.Arguments.StartsWith("-d NextGen-Amplicon -- bash -lc "), bsi.Arguments);
        Check("root commands too", Wsl.Bash("id", root: true).Arguments.StartsWith("-d NextGen-Amplicon -u root -- "), Wsl.Bash("id", root: true).Arguments);
        var drives = new[] { new DriveSpace("C:\\", 300L << 30, true), new DriveSpace("D:\\", 2200L << 30, false), new DriveSpace("E:\\", 500L << 30, false) };
        Check("storage: default on the drive with most room, not C:", Storage.DefaultDir(drives) == "D:\\NextGen-Amplicon\\wsl", Storage.DefaultDir(drives));
        Check("storage: only C: -> C:", Storage.DefaultDir(new[] { new DriveSpace("C:\\", 900L << 30, true) }) == "C:\\NextGen-Amplicon\\wsl");
        Check("rootfs checksum line found", Storage.ShaFor("aa11  other.tar.gz\n2a79bb  ubuntu-noble-wsl-amd64-24.04lts.rootfs.tar.gz\n", "ubuntu-noble-wsl-amd64-24.04lts.rootfs.tar.gz") == "2a79bb");
        Check("command quoting", Wsl.Quote("cd ~/r16s-app && \"x\"") == "\"cd ~/r16s-app && \\\"x\\\"\"");
        Check("edge args: app window, own profile", Edge.Args(App.Url, @"C:\p\edge-profile").StartsWith("--app=http://localhost:8000 --user-data-dir=\"C:\\\\p\\\\edge-profile\""), Edge.Args(App.Url, @"C:\p\edge-profile"));

        if (args.Length > 0)                         // fake backend URL from build.sh
        {
            var b = new Backend(args[0]);
            Check("backend: alive", b.Alive());
            Check("backend: GET /license/status", !License.IsActive(b.Get("/license/status")));
            var r = b.Post("/license/activate", "{\"license_key\":" + Json.Quote("NG-KEY") + "}");
            Check("backend: POST /license/activate, then active", License.IsActive(b.Get("/license/status")), r);
            Check("backend: GET /jobs -> widget", JobsView.From(b.Get("/jobs")).Running.Count == 1);
            Check("backend: dead port -> not alive", !new Backend("http://127.0.0.1:9").Alive(500));
        }
        Console.WriteLine(fails == 0 ? "all launcher core checks passed" : fails + " check(s) failed");
        return fails == 0 ? 0 : 1;
    }
}
