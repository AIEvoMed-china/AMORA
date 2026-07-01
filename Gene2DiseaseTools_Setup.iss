; Gene2DiseaseTools Inno Setup Script

[Setup]
AppName=Gene2DiseaseTools
AppVersion=1.0.0
WizardStyle=modern
SetupIconFile=Connect\assets\app_icon_lightbridge.ico
DefaultDirName=C:\Gene2Disease
UsePreviousAppDir=no
UsePreviousTasks=no
DisableDirPage=no
DisableProgramGroupPage=yes
UninstallDisplayIcon={app}\Gene2DiseaseTools.exe
Compression=lzma2
SolidCompression=yes
OutputDir=installer_output
OutputBaseFilename=Gene2DiseaseTools_Setup
PrivilegesRequired=admin
PrivilegesRequiredOverridesAllowed=dialog

[Languages]
Name: en; MessagesFile: "compiler:Default.isl"

[Files]
Source: "dist\Gene2DiseaseTools\Gene2DiseaseTools.exe"; DestDir: "{app}"; Flags: ignoreversion
Source: "dist\Gene2DiseaseTools\_internal\*"; DestDir: "{app}\_internal"; Flags: ignoreversion recursesubdirs createallsubdirs

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"

[Icons]
Name: "{autoprograms}\Gene2DiseaseTools"; Filename: "{app}\Gene2DiseaseTools.exe"
Name: "{autodesktop}\Gene2DiseaseTools"; Filename: "{app}\Gene2DiseaseTools.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\Gene2DiseaseTools.exe"; Description: "{cm:LaunchProgram,Gene2DiseaseTools}"; Flags: nowait postinstall skipifsilent
