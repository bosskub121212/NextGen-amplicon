<#
  NextGen-Amplicon - make this PC a LAN server (v2.57). Run once, as Administrator:

    powershell -ExecutionPolicy Bypass -File "\\wsl.localhost\Ubuntu-D\home\adminedge\r16s-app\desktop\server_setup.ps1" `
               -Distro Ubuntu-D -LinuxUser adminedge -Port 8000

  What it does:
    1. checks the WSL distro and ~/r16s-app in it
    2. copies server_boot.ps1 to %ProgramData%\NextGen-Amplicon\
    3. opens the port in Windows Firewall for Domain and Private networks only (never Public)
    4. creates the scheduled task "NextGen-Amplicon Server": at Windows start-up, with nobody logged in,
       as this Windows user (asks for the Windows password once and stores it in the task), it starts the
       backend in the distro and forwards the port from the LAN addresses to WSL (server_boot.ps1)
    5. starts it now
  It does not change any other distro (EDGE / Docker keep running as they are).
  Run it again after a port change (Admin page -> Server settings).
#>
param(
  [Parameter(Mandatory = $true)][string]$Distro,
  [Parameter(Mandatory = $true)][string]$LinuxUser,
  [int]$Port = 8000
)
$ErrorActionPreference = "Stop"

$me = [Security.Principal.WindowsPrincipal][Security.Principal.WindowsIdentity]::GetCurrent()
if (-not $me.IsInRole([Security.Principal.WindowsBuiltInRole]::Administrator)) {
  Write-Host "Run this in PowerShell opened with 'Run as Administrator'." -ForegroundColor Red
  exit 1
}

# 1. the distro and the program in it
$names = (wsl.exe -l -q) -replace "`0", "" | ForEach-Object { $_.Trim() } | Where-Object { $_ }
if ($names -notcontains $Distro) {
  Write-Host "No WSL distro named '$Distro'. Installed: $($names -join ', ')" -ForegroundColor Red
  exit 1
}
wsl.exe -d $Distro -u $LinuxUser -- test -f "/home/$LinuxUser/r16s-app/start.sh"
if ($LASTEXITCODE -ne 0) {
  Write-Host "~/r16s-app/start.sh not found for user $LinuxUser in $Distro." -ForegroundColor Red
  exit 1
}

# 2. the boot script in a fixed place
$home2 = Join-Path $env:ProgramData "NextGen-Amplicon"
New-Item -ItemType Directory -Force -Path $home2 | Out-Null
$boot = Join-Path $home2 "server_boot.ps1"
Copy-Item -Force (Join-Path $PSScriptRoot "server_boot.ps1") $boot
$state = Join-Path $home2 "server.json"

# previous port (a port change): its firewall rule and forwarding go
if (Test-Path $state) {
  try {
    $old = (Get-Content $state -Raw | ConvertFrom-Json).port
    if ($old -and $old -ne $Port) {
      netsh interface portproxy show v4tov4 | Select-String "\s$old\s" | ForEach-Object {
        $la = ($_.ToString().Trim() -split "\s+")[0]
        netsh interface portproxy delete v4tov4 listenport=$old listenaddress=$la | Out-Null
      }
    }
  } catch { }
}
Get-NetFirewallRule -DisplayName "NextGen-Amplicon *" -ErrorAction SilentlyContinue | Remove-NetFirewallRule

# 3. firewall: LAN profiles only
New-NetFirewallRule -DisplayName "NextGen-Amplicon $Port" -Direction Inbound -Protocol TCP -LocalPort $Port `
  -Action Allow -Profile Domain,Private | Out-Null
Write-Host "Firewall: TCP $Port open for Domain and Private networks."

# 4. the start-up task (runs whether anyone is logged on or not)
$cred = Get-Credential -UserName "$env:USERDOMAIN\$env:USERNAME" `
  -Message "Windows password of $env:USERNAME - the task runs as this user at start-up (WSL belongs to this user)"
$arg = "-NoProfile -ExecutionPolicy Bypass -WindowStyle Hidden -File `"$boot`" -Distro `"$Distro`" -LinuxUser `"$LinuxUser`" -Port $Port"
$action = New-ScheduledTaskAction -Execute "powershell.exe" -Argument $arg
$trigger = New-ScheduledTaskTrigger -AtStartup
$settings = New-ScheduledTaskSettingsSet -ExecutionTimeLimit ([TimeSpan]::Zero) -RestartCount 3 `
  -RestartInterval (New-TimeSpan -Minutes 1) -AllowStartIfOnBatteries -DontStopIfGoingOnBatteries -StartWhenAvailable
Register-ScheduledTask -TaskName "NextGen-Amplicon Server" -Action $action -Trigger $trigger -Settings $settings `
  -User $cred.UserName -Password $cred.GetNetworkCredential().Password -RunLevel Highest -Force | Out-Null
@{ distro = $Distro; user = $LinuxUser; port = $Port } | ConvertTo-Json | Set-Content -Encoding UTF8 $state
Write-Host "Scheduled task 'NextGen-Amplicon Server' created."

# 5. start now
Start-ScheduledTask -TaskName "NextGen-Amplicon Server"
Start-Sleep -Seconds 20
$lan = Get-NetIPAddress -AddressFamily IPv4 | Where-Object {
  $_.IPAddress -notlike "127.*" -and $_.IPAddress -notlike "169.254.*" -and $_.InterfaceAlias -notlike "vEthernet*" } |
  Select-Object -ExpandProperty IPAddress
Write-Host ""
Write-Host "Done. From a notebook on the LAN open:" -ForegroundColor Green
$lan | ForEach-Object { Write-Host "  http://$($_):$Port" -ForegroundColor Green }
Write-Host "Log: $home2\server_boot.log"
