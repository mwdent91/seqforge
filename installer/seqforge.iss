; Windows installer for SeqForge (Inno Setup 6). Built by .github/workflows/release.yml:
;   ISCC.exe /DAppVersion=0.2.0 /DRepoUrl=https://github.com/OWNER/seqforge installer\seqforge.iss
; after `cargo build --release -p seqforge-app -p seqforge-cli`. Writes dist\SeqForge-<version>-setup.exe.
;
; The install is per user (no administrator rights): the app writes its editable tables to a
; `data` folder beside the executable, so it must live somewhere the user can write. Installing a
; newer version over an older one keeps that folder; so does uninstalling.

#ifndef AppVersion
  #define AppVersion "0.0.0"
#endif
#ifndef RepoUrl
  #define RepoUrl "https://github.com"
#endif

[Setup]
; Keep this id: Windows matches upgrades and the uninstaller to it.
AppId={{6C1E7F0A-4B5D-4E8A-9F3C-2D7A1B9E5F40}
AppName=SeqForge
AppVersion={#AppVersion}
AppVerName=SeqForge {#AppVersion}
AppPublisher=SeqForge
AppPublisherURL={#RepoUrl}
AppSupportURL={#RepoUrl}/issues
AppUpdatesURL={#RepoUrl}/releases
DefaultDirName={localappdata}\Programs\SeqForge
DefaultGroupName=SeqForge
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
SourceDir=..
OutputDir=dist
OutputBaseFilename=SeqForge-{#AppVersion}-setup
SetupIconFile=crates\seqforge-app\assets\icon.ico
UninstallDisplayIcon={app}\seqforge-app.exe
LicenseFile=LICENSE
Compression=lzma2
SolidCompression=yes
WizardStyle=modern
; An open SeqForge is asked to close before its files are replaced.
CloseApplications=yes

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"; Flags: unchecked

[Files]
Source: "target\release\seqforge-app.exe"; DestDir: "{app}"; Flags: ignoreversion
; The command-line tool; Tools → Install 'seqforge' CLI to PATH in the app puts it on PATH.
Source: "target\release\seqforge.exe"; DestDir: "{app}"; Flags: ignoreversion
Source: "LICENSE"; DestDir: "{app}"; Flags: ignoreversion
Source: "NOTICE"; DestDir: "{app}"; Flags: ignoreversion

[Icons]
Name: "{autoprograms}\SeqForge"; Filename: "{app}\seqforge-app.exe"
Name: "{autodesktop}\SeqForge"; Filename: "{app}\seqforge-app.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\seqforge-app.exe"; Description: "{cm:LaunchProgram,SeqForge}"; Flags: nowait postinstall skipifsilent
