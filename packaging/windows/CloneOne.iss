; Inno Setup script for the CloneOne for Windows installer.
; Built by tools/build_windows_app.py, which passes the values below with /D.
; By hand: ISCC.exe /DAppVersion=2.20.0 /DSourceDir=dist\windows\CloneOne ^
;   /DOutputDir=dist\windows /DOutputBase=CloneOne-setup /DIconFile=CloneOne.ico ^
;   /DLicenseFile=LICENSE packaging\windows\CloneOne.iss

#ifndef AppVersion
  #error AppVersion is required (/DAppVersion=...)
#endif
#ifndef SourceDir
  #error SourceDir is required: the PyInstaller folder holding CloneOne.exe
#endif
#ifndef OutputDir
  #define OutputDir "."
#endif
#ifndef OutputBase
  #define OutputBase "CloneOne-" + AppVersion + "-windows-x64-setup"
#endif

[Setup]
; The AppId stays the same for every version, so a new installer upgrades the
; copy already installed instead of adding a second one. Never change it.
AppId={{CADC1285-1C4B-4F87-BA9A-3B097EA5DC23}
AppName=CloneOne
AppVersion={#AppVersion}
AppVerName=CloneOne {#AppVersion}
AppPublisher=Sayed Abdullah
AppPublisherURL=https://github.com/sayed6a/CloneOne
AppSupportURL=https://github.com/sayed6a/CloneOne/issues
AppCopyright=Copyright (c) 2026 Sayed Abdullah. All rights reserved.
DefaultDirName={autopf}\CloneOne
DefaultGroupName=CloneOne
DisableProgramGroupPage=yes
; Installs for the current user without administrator rights (lab PCs often
; have none); someone who has them may choose to install for everyone.
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=dialog
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
MinVersion=10.0
OutputDir={#OutputDir}
OutputBaseFilename={#OutputBase}
Compression=lzma2/max
SolidCompression=yes
WizardStyle=modern
ChangesAssociations=yes
UninstallDisplayIcon={app}\CloneOne.exe
UninstallDisplayName=CloneOne
#ifdef IconFile
SetupIconFile={#IconFile}
#endif
; The GPL is shown for information; it asks for no acceptance to use the program.
#ifdef LicenseFile
InfoBeforeFile={#LicenseFile}
#endif
CloseApplications=yes
RestartApplications=no

[Languages]
Name: "english"; MessagesFile: "compiler:Default.isl"

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"; Flags: unchecked

[Files]
Source: "{#SourceDir}\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[InstallDelete]
; A new version replaces the old program files completely, so nothing stale
; from an earlier build is left beside the new one. The library and settings
; live elsewhere (Documents and AppData) and are not touched.
Type: filesandordirs; Name: "{app}\_internal"

[Icons]
Name: "{autoprograms}\CloneOne"; Filename: "{app}\CloneOne.exe"
Name: "{autodesktop}\CloneOne"; Filename: "{app}\CloneOne.exe"; Tasks: desktopicon

[Registry]
; A CloneOne trial key file opens in CloneOne when it is double-clicked.
Root: HKA; Subkey: "Software\Classes\.cloneonekey"; ValueType: string; ValueName: ""; ValueData: "CloneOne.TrialKey"; Flags: uninsdeletevalue
Root: HKA; Subkey: "Software\Classes\CloneOne.TrialKey"; ValueType: string; ValueName: ""; ValueData: "CloneOne Trial Key"; Flags: uninsdeletekey
Root: HKA; Subkey: "Software\Classes\CloneOne.TrialKey\DefaultIcon"; ValueType: string; ValueName: ""; ValueData: "{app}\CloneOne.exe,0"
Root: HKA; Subkey: "Software\Classes\CloneOne.TrialKey\shell\open\command"; ValueType: string; ValueName: ""; ValueData: """{app}\CloneOne.exe"" ""%1"""

[Run]
Filename: "{app}\CloneOne.exe"; Description: "{cm:LaunchProgram,CloneOne}"; Flags: nowait postinstall skipifsilent
