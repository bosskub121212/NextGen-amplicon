<#
  NextGen-Amplicon - started by the scheduled task "NextGen-Amplicon Server" at Windows start-up (v2.57).
  Starts the backend in the WSL distro, forwards the port from this PC's LAN addresses to WSL (the WSL
  address changes at every start), and keeps running while the backend runs. Log: server_boot.log beside it.
#>
param(
  [Parameter(Mandatory = $true)][string]$Distro,
  [Parameter(Mandatory = $true)][string]$LinuxUser,
  [int]$Port = 8000
)
$log = Join-Path $PSScriptRoot "server_boot.log"
function Say($m) { "$(Get-Date -Format 'yyyy-MM-dd HH:mm:ss')  $m" | Add-Content -Encoding UTF8 $log }

Say "start: distro=$Distro user=$LinuxUser port=$Port"
# one argument string: Start-Process does not quote list items, and the bash command has spaces
$wslArgs = "-d $Distro -u $LinuxUser -- bash -lc `"cd ~/r16s-app && PORT=$Port bash start.sh`""
$p = Start-Process -FilePath "wsl.exe" -WindowStyle Hidden -PassThru -ArgumentList $wslArgs
Say "backend process $($p.Id)"

# the distro's address (it changes at every start)
$ip = $null
for ($i = 0; $i -lt 60 -and -not $ip; $i++) {
  Start-Sleep -Seconds 2
  $out = (wsl.exe -d $Distro -- hostname -I) 2>$null
  if ($out) { $ip = ($out.Trim() -split "\s+") | Where-Object { $_ -match '^\d+\.\d+\.\d+\.\d+$' } | Select-Object -First 1 }
}
if (-not $ip) { Say "ERROR: no WSL address after 120 s"; exit 1 }
Say "WSL address $ip"

# Forward from the LAN addresses only: 127.0.0.1:$Port belongs to WSL's own localhost relay (the program
# on this PC keeps using http://localhost:$Port), and a 0.0.0.0 listener would collide with it.
$lans = Get-NetIPAddress -AddressFamily IPv4 | Where-Object {
  $_.IPAddress -notlike "127.*" -and $_.IPAddress -notlike "169.254.*" -and $_.InterfaceAlias -notlike "vEthernet*" } |
  Select-Object -ExpandProperty IPAddress
netsh interface portproxy show v4tov4 | Select-String "\s$Port\s" | ForEach-Object {
  $la = ($_.ToString().Trim() -split "\s+")[0]
  netsh interface portproxy delete v4tov4 listenport=$Port listenaddress=$la | Out-Null
}
foreach ($lan in $lans) {
  netsh interface portproxy add v4tov4 listenport=$Port listenaddress=$lan connectport=$Port connectaddress=$ip | Out-Null
  Say "forward ${lan}:$Port -> ${ip}:$Port"
}

Wait-Process -Id $p.Id
Say "backend stopped (wsl exit)"
