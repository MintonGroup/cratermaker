<#
.SYNOPSIS
  Build self-contained `Cratermaker-windows-x64.msi` for 64-bit Windows 10/11 using WiX Toolset v5.

.DESCRIPTION
  Compiles `cratermaker-gui.exe` against a `conda-forge` `libgdal-core` prefix, stages transitive
  GDAL/PROJ runtime `.dll`s and `share\{cratermaker,proj,gdal,certs}` resources, generates WiX
  component definitions for the staged tree, builds a per-user `.msi` (`%LOCALAPPDATA%\Programs\Cratermaker`),
  and optionally code-signs `.exe` and `.msi` via `signtool.exe` when `WINDOWS_SIGN_THUMBPRINT` or
  `WINDOWS_SIGN_PFX_PATH` is configured.
#>

param(
  [string]$Version = "",
  [string]$OutDir = "",
  [string]$GdalRoot = "",
  [switch]$SkipCargoBuild
)

$ErrorActionPreference = "Stop"

$ScriptDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$RepoRoot = (Resolve-Path (Join-Path $ScriptDir "..\..")).Path
if ([string]::IsNullOrWhiteSpace($OutDir)) {
  $OutDir = Join-Path $RepoRoot "dist"
}

$PythonCmd = if ($env:PYTHON_BIN) { $env:PYTHON_BIN } else { "python" }
$VerArgs = @((Join-Path $RepoRoot "packaging\normalize_version.py"))
if (-not [string]::IsNullOrWhiteSpace($Version)) {
  $VerArgs += @("--version", $Version)
}

$DisplayVersion = (& $PythonCmd @VerArgs --field display).Trim()
$MsiVersion     = (& $PythonCmd @VerArgs --field msi).Trim()

Write-Host "=== Building Cratermaker Windows x64 MSI ==="
Write-Host "  Display version : $DisplayVersion"
Write-Host "  MSI version     : $MsiVersion"

# Resolve GDAL prefix (`$GdalRoot` -> `$env:GDAL_HOME` -> `$env:CONDA_PREFIX\Library`)
if ([string]::IsNullOrWhiteSpace($GdalRoot)) {
  if ($env:GDAL_HOME -and (Test-Path $env:GDAL_HOME)) {
    $GdalRoot = $env:GDAL_HOME
  } elseif ($env:CONDA_PREFIX -and (Test-Path (Join-Path $env:CONDA_PREFIX "Library"))) {
    $GdalRoot = Join-Path $env:CONDA_PREFIX "Library"
  } else {
    throw "GDAL prefix not found. Set -GdalRoot, GDAL_HOME, or activate a micromamba/conda libgdal-core environment."
  }
}
$GdalRoot = (Resolve-Path $GdalRoot).Path
$GdalLibDir = Join-Path $GdalRoot "lib"
$GdalBinDir = Join-Path $GdalRoot "bin"
$GdalIncDir = Join-Path $GdalRoot "include"

# `gdal-sys` on `windows-msvc` expects `gdal_i.lib`; conda-forge CMake builds ship `gdal.lib`.
$GdalImportLib = Join-Path $GdalLibDir "gdal_i.lib"
$CondaGdalLib  = Join-Path $GdalLibDir "gdal.lib"
if ((-not (Test-Path $GdalImportLib)) -and (Test-Path $CondaGdalLib)) {
  Copy-Item $CondaGdalLib $GdalImportLib -Force
}

# Detect GDAL semantic version for `gdal-sys` prebuilt bindings
if (-not $env:GDAL_VERSION) {
  $GdalInfoExe = Join-Path $GdalBinDir "gdalinfo.exe"
  if (Test-Path $GdalInfoExe) {
    $VerLine = (& $GdalInfoExe --version | Select-Object -First 1)
    if ($VerLine -match "GDAL\s+(\d+\.\d+\.\d+)") {
      $env:GDAL_VERSION = $Matches[1]
    }
  }
}
if (-not $env:GDAL_VERSION) {
  $GdalHeader = Join-Path $GdalIncDir "gdal_version.h"
  if (Test-Path $GdalHeader) {
    $HdrText = Get-Content $GdalHeader -Raw
    $Maj = if ($HdrText -match "#\s*define\s+GDAL_VERSION_MAJOR\s+(\d+)") { $Matches[1] } else { "3" }
    $Min = if ($HdrText -match "#\s*define\s+GDAL_VERSION_MINOR\s+(\d+)") { $Matches[1] } else { "10" }
    $Rev = if ($HdrText -match "#\s*define\s+GDAL_VERSION_REV\s+(\d+)")   { $Matches[1] } else { "0" }
    $env:GDAL_VERSION = "$Maj.$Min.$Rev"
  }
}

Write-Host "  GDAL root       : $GdalRoot (GDAL_VERSION=$($env:GDAL_VERSION))"

if (-not $SkipCargoBuild) {
  $env:GDAL_HOME = $GdalRoot
  $env:GDAL_LIB_DIR = $GdalLibDir
  $env:GDAL_INCLUDE_DIR = $GdalIncDir
  $env:PKG_CONFIG = "nonexistent-pkg-config"
  $env:CRATERMAKER_PACKAGE_FORMAT = "msi"
  & cargo build --release -p cratermaker-gui
  if ($LASTEXITCODE -ne 0) { throw "cargo build failed with exit code $LASTEXITCODE" }
}

$ExeSource = Join-Path $RepoRoot "target\release\cratermaker-gui.exe"
if (-not (Test-Path $ExeSource)) {
  throw "Built executable not found at $ExeSource"
}

function Invoke-OptionalCodeSign([string]$FilePath) {
  if ($env:WINDOWS_SIGN_PFX_PATH -and (Test-Path $env:WINDOWS_SIGN_PFX_PATH)) {
    Write-Host "Signing $FilePath with PFX certificate..."
    & signtool.exe sign /fd SHA256 /tr "http://timestamp.digicert.com" /td SHA256 `
      /f $env:WINDOWS_SIGN_PFX_PATH /p $env:WINDOWS_SIGN_PFX_PASSWORD $FilePath
    if ($LASTEXITCODE -ne 0) { throw "signtool failed for $FilePath" }
  } elseif ($env:WINDOWS_SIGN_THUMBPRINT) {
    Write-Host "Signing $FilePath with certificate thumbprint..."
    & signtool.exe sign /fd SHA256 /tr "http://timestamp.digicert.com" /td SHA256 `
      /sha1 $env:WINDOWS_SIGN_THUMBPRINT $FilePath
    if ($LASTEXITCODE -ne 0) { throw "signtool failed for $FilePath" }
  }
}

$TempRoot = Join-Path ([System.IO.Path]::GetTempPath()) ("cratermaker-msi-" + [System.Guid]::NewGuid().ToString("N"))
$StageDir = Join-Path $TempRoot "stage"
New-Item -ItemType Directory -Path $StageDir -Force | Out-Null

try {
  $StagedExe = Join-Path $StageDir "cratermaker-gui.exe"
  Copy-Item $ExeSource $StagedExe -Force

  # Bundle runtime DLLs from minimal `$GdalBinDir` (`libgdal-core` prefix, including VC++ runtime & TLS/PROJ DLLs)
  Get-ChildItem -Path $GdalBinDir -Filter "*.dll" | ForEach-Object {
    Copy-Item $_.FullName (Join-Path $StageDir $_.Name) -Force
  }
  Write-Host "Bundled $((Get-ChildItem -Path $StageDir -Filter '*.dll').Count) runtime DLLs from $GdalBinDir."

  # Stage `share/{cratermaker,proj,gdal,certs}`
  $ShareRoot = Join-Path $StageDir "share"
  $ShareCm   = Join-Path $ShareRoot "cratermaker"
  New-Item -ItemType Directory -Path $ShareCm -Force | Out-Null
  Copy-Item (Join-Path $RepoRoot "cratermaker\components\morphology\hfield_model.nc") (Join-Path $ShareCm "hfield_model.nc") -Force

  $SrcProj = Join-Path $GdalRoot "share\proj"
  if (Test-Path $SrcProj) {
    Copy-Item $SrcProj (Join-Path $ShareRoot "proj") -Recurse -Force
  }
  $SrcGdalData = Join-Path $GdalRoot "share\gdal"
  if (Test-Path $SrcGdalData) {
    Copy-Item $SrcGdalData (Join-Path $ShareRoot "gdal") -Recurse -Force
  }
  $CondaSsl = if ($env:CONDA_PREFIX) { Join-Path $env:CONDA_PREFIX "Library\ssl\cacert.pem" } else { "" }
  $GdalSsl  = Join-Path $GdalRoot "ssl\cacert.pem"
  foreach ($CertCand in @($GdalSsl, $CondaSsl)) {
    if ($CertCand -and (Test-Path $CertCand)) {
      $CertDir = Join-Path $ShareRoot "certs"
      New-Item -ItemType Directory -Path $CertDir -Force | Out-Null
      Copy-Item $CertCand (Join-Path $CertDir "cacert.pem") -Force
      break
    }
  }

  Invoke-OptionalCodeSign $StagedExe

  # Smoke test staged self-contained executable with isolated PATH (no Conda/Mamba DLL leakage)
  $SavedPath = $env:PATH
  try {
    $env:PATH = "$env:SystemRoot\System32;$env:SystemRoot"
    $SmokeVer = (& $StagedExe --version | Out-String).Trim()
    if (-not $SmokeVer.StartsWith("cratermaker-gui")) {
      throw "Unexpected staged --version output: '$SmokeVer'"
    }
    $null = (& $StagedExe --list | Out-String)
    if ($LASTEXITCODE -ne 0) {
      throw "Staged --list smoke test failed with exit code $LASTEXITCODE"
    }
  } finally {
    $env:PATH = $SavedPath
  }
  Write-Host "Staged binary smoke test: $SmokeVer"

  # Generate deterministic per-user WiX v5 `<ComponentGroup Id="StagedAppFiles">` XML (ICE38 & ICE64 compliant)
  $HarvestWxs = Join-Path $TempRoot "harvested.wxs"
  $XmlSettings = New-Object System.Xml.XmlWriterSettings
  $XmlSettings.Indent = $true
  $XmlSettings.Encoding = [System.Text.UTF8Encoding]::new($false)
  $Writer = [System.Xml.XmlWriter]::Create($HarvestWxs, $XmlSettings)

  $Ns = "http://wixtoolset.org/schemas/v4/wxs"
  $Md5 = [System.Security.Cryptography.MD5]::Create()
  function New-DeterministicGuid([string]$Seed) {
    $Bytes = $Md5.ComputeHash([System.Text.Encoding]::UTF8.GetBytes("org.mintongroup.cratermaker:" + $Seed))
    $Bytes[7] = ($Bytes[7] -band 0x0F) -bor 0x30
    $Bytes[8] = ($Bytes[8] -band 0x3F) -bor 0x80
    return ([Guid]::new($Bytes)).ToString("D").ToUpperInvariant()
  }

  $Writer.WriteStartDocument()
  $Writer.WriteStartElement("Wix", $Ns)
  $Writer.WriteStartElement("Fragment", $Ns)

  $DirCounter = 0
  $CompIds = New-Object System.Collections.Generic.List[string]
  $SubDirIds = New-Object System.Collections.Generic.List[string]

  function Write-DirTree([string]$PhysDir, [string]$ParentDirId) {
    foreach ($File in (Get-ChildItem -Path $PhysDir -File | Sort-Object Name)) {
      $Idx = $CompIds.Count + 1
      $CompId = "Cmp_$Idx"
      $FileId = "Fil_$Idx"
      $RelPath = [System.IO.Path]::GetRelativePath($StageDir, $File.FullName).Replace("\", "/").ToLowerInvariant()
      $CompGuid = New-DeterministicGuid $RelPath
      $CompIds.Add($CompId)

      $Writer.WriteStartElement("Component", $Ns)
      $Writer.WriteAttributeString("Id", $CompId)
      $Writer.WriteAttributeString("Directory", $ParentDirId)
      $Writer.WriteAttributeString("Guid", $CompGuid)

      $Writer.WriteStartElement("RegistryValue", $Ns)
      $Writer.WriteAttributeString("Root", "HKCU")
      $Writer.WriteAttributeString("Key", "Software\MintonGroup\Cratermaker\Components")
      $Writer.WriteAttributeString("Name", $CompId)
      $Writer.WriteAttributeString("Type", "integer")
      $Writer.WriteAttributeString("Value", "1")
      $Writer.WriteAttributeString("KeyPath", "yes")
      $Writer.WriteEndElement() # RegistryValue

      $Writer.WriteStartElement("File", $Ns)
      $Writer.WriteAttributeString("Id", $FileId)
      $Writer.WriteAttributeString("Source", $File.FullName)
      $Writer.WriteEndElement() # File

      $Writer.WriteEndElement() # Component
    }

    foreach ($Sub in (Get-ChildItem -Path $PhysDir -Directory | Sort-Object Name)) {
      $script:DirCounter++
      $SubId = "SubDir_$($script:DirCounter)"
      $SubDirIds.Add($SubId)
      $Writer.WriteStartElement("DirectoryRef", $Ns)
      $Writer.WriteAttributeString("Id", $ParentDirId)
      $Writer.WriteStartElement("Directory", $Ns)
      $Writer.WriteAttributeString("Id", $SubId)
      $Writer.WriteAttributeString("Name", $Sub.Name)
      $Writer.WriteEndElement() # Directory
      $Writer.WriteEndElement() # DirectoryRef

      Write-DirTree -PhysDir $Sub.FullName -ParentDirId $SubId
    }
  }

  Write-DirTree -PhysDir $StageDir -ParentDirId "INSTALLFOLDER"

  if ($SubDirIds.Count -gt 0) {
    $CleanupCompId = "Cmp_SubDirCleanup"
    $CompIds.Add($CleanupCompId)
    $Writer.WriteStartElement("Component", $Ns)
    $Writer.WriteAttributeString("Id", $CleanupCompId)
    $Writer.WriteAttributeString("Directory", "INSTALLFOLDER")
    $Writer.WriteAttributeString("Guid", (New-DeterministicGuid "subdir-cleanup"))

    $Writer.WriteStartElement("RegistryValue", $Ns)
    $Writer.WriteAttributeString("Root", "HKCU")
    $Writer.WriteAttributeString("Key", "Software\MintonGroup\Cratermaker\Components")
    $Writer.WriteAttributeString("Name", "SubDirCleanup")
    $Writer.WriteAttributeString("Type", "integer")
    $Writer.WriteAttributeString("Value", "1")
    $Writer.WriteAttributeString("KeyPath", "yes")
    $Writer.WriteEndElement() # RegistryValue

    foreach ($Sid in $SubDirIds) {
      $Writer.WriteStartElement("RemoveFolder", $Ns)
      $Writer.WriteAttributeString("Id", "CleanUp_$Sid")
      $Writer.WriteAttributeString("Directory", $Sid)
      $Writer.WriteAttributeString("On", "uninstall")
      $Writer.WriteEndElement() # RemoveFolder
    }

    $Writer.WriteEndElement() # Component
  }

  $Writer.WriteStartElement("ComponentGroup", $Ns)
  $Writer.WriteAttributeString("Id", "StagedAppFiles")
  foreach ($Cid in $CompIds) {
    $Writer.WriteStartElement("ComponentRef", $Ns)
    $Writer.WriteAttributeString("Id", $Cid)
    $Writer.WriteEndElement()
  }
  $Writer.WriteEndElement() # ComponentGroup

  $Writer.WriteEndElement() # Fragment
  $Writer.WriteEndElement() # Wix
  $Writer.Close()

  New-Item -ItemType Directory -Path $OutDir -Force | Out-Null
  $FinalMsi = Join-Path $OutDir "Cratermaker-windows-x64.msi"
  $IconPath = Join-Path $RepoRoot "packaging\icons\Cratermaker.ico"
  $MainWxs  = Join-Path $ScriptDir "main.wxs"

  & wix build `
    -arch x64 `
    -d "MsiVersion=$MsiVersion" `
    -d "DisplayVersion=$DisplayVersion" `
    -d "IconPath=$IconPath" `
    -o $FinalMsi `
    $MainWxs `
    $HarvestWxs
  if ($LASTEXITCODE -ne 0) { throw "wix build failed with exit code $LASTEXITCODE" }

  Invoke-OptionalCodeSign $FinalMsi
  Write-Host "Built Windows MSI installer: $FinalMsi"
} finally {
  if (Test-Path $TempRoot) {
    Remove-Item -Path $TempRoot -Recurse -Force -ErrorAction SilentlyContinue
  }
}
