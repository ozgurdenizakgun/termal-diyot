# Temas anahtari MAPDL dogrulamasi. Cikti: sonuc_anahtar_mapdl.csv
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
Copy-Item "$PSScriptRoot\temas_anahtari.inp" $d -Force
"n,dugum,qi,qg,R,bosluk_ileri,bosluk_geri,erime_ileri,erime_geri,iter_ileri,iter_geri" | Out-File "$d\sonuc_anahtar_mapdl.csv" -Encoding ascii
foreach ($n in 1..3) {
    $p = Start-Process $exe -WorkingDirectory $d -PassThru -WindowStyle Hidden -ArgumentList "-b -smp -np 4 -j anahtar -nn $n -i temas_anahtari.inp -o anahtar_n$n.out"
    $null = $p.Handle
    if (-not $p.WaitForExit(270000)) { taskkill /PID $p.Id /T /F | Out-Null; "seviye=$n ZAMAN ASIMI"; exit 1 }
    "seviye=$n cikis=$($p.ExitCode)"
}
Copy-Item "$d\sonuc_anahtar_mapdl.csv" $PSScriptRoot -Force
Get-Content "$d\sonuc_anahtar_mapdl.csv"