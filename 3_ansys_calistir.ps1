# MAPDL ag bagimsizligi calismasi (ANSYS Student 2027 R1). Cikti: sonuc_mapdl.csv
# Not: kullanici adindaki Turkce karakter ANSYS lisans istemcisini bozuyor; bu yuzden
# TEMP, profil ve calisma klasoru (yalniz bu surec icin) ASCII bir yola alinir.
$exe = "$env:AWP_ROOT271\ansys\bin\winx64\ANSYS271.exe"
$d = 'C:\Users\Public\termal_diyot'
New-Item -ItemType Directory -Force "$d\tmp" | Out-Null
$prof = "$d\profil"
New-Item -ItemType Directory -Force "$prof\AppData\Roaming","$prof\AppData\Local" | Out-Null
$env:TEMP = "$d\tmp"; $env:TMP = "$d\tmp"; $env:USERNAME = 'ansys'
$env:USERPROFILE = $prof; $env:HOME = $prof; $env:HOMEPATH = $prof.Substring(2)
$env:APPDATA = "$prof\AppData\Roaming"; $env:LOCALAPPDATA = "$prof\AppData\Local"
Copy-Item "$PSScriptRoot\termal_diyot.inp" $d -Force
"genlik_mm,n,dugum,qi,qg,denge_yuzde,R" | Out-File "$d\sonuc_mapdl.csv" -Encoding ascii
foreach ($gg in 0,2) { foreach ($n in 1..4) {
    $p = Start-Process $exe -WorkingDirectory $d -PassThru -WindowStyle Hidden -ArgumentList "-b -smp -np 4 -j diyot -gg $gg -nn $n -i termal_diyot.inp -o g${gg}_n$n.out"
    $null = $p.Handle
    $sw = [Diagnostics.Stopwatch]::StartNew()
    if (-not $p.WaitForExit(240000)) { taskkill /PID $p.Id /T /F | Out-Null; "genlik=$gg seviye=$n ZAMAN ASIMI"; exit 1 }
    "genlik=$gg seviye=$n cikis=$($p.ExitCode) sure=$([int]$sw.Elapsed.TotalSeconds)s"
} }
Copy-Item "$d\sonuc_mapdl.csv" $PSScriptRoot -Force
Get-Content "$d\sonuc_mapdl.csv"
