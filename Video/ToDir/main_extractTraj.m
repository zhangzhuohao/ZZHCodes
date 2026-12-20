%% Copy this script to the session root and run it there.
clear; clc;
scriptFile = [mfilename('fullpath') '.m'];
settings.root = fileparts(scriptFile);
settings.scorer = ""; % Exact scorer, or newest matching CSV per clip when empty.
settings.ear_lh = 0.8;
settings.port_lh = 0.99;
settings.frame_gap_factor = 3; % Multiple of the median inter-frame interval
settings.pre_cent_in = 120;   % ms
settings.post_cent_out = 500; % ms for premature, probe and late trials
settings.extend_window = true;
settings.export_bad_labels = true; % Only within the original analysis window

%% Session input: prefer the aligned recording when present.
files = dir(fullfile(settings.root,'RTarray*.mat'));
if isempty(files)
    files = dir(fullfile(settings.root,'GPSBehSessionClass*.mat'));
    assert(isscalar(files),'Expected one GPSBehSessionClass MAT file when no RTarray exists.');
    data = load(fullfile(settings.root,files.name),'obj');
    behClass = data.obj;
    ephys = [];
else
    assert(isscalar(files),'Expected exactly one RTarray MAT file.');
    data = load(fullfile(settings.root,files.name),'r');
    behClass = data.r.BehaviorClass;
    ephys = data.r.Behavior;
    assert(~isempty(ephys),'Missing RTarray behavior alignment.');
end
clear data

%% Preserve the exact session script and analysis code with the output.
meta.FormatVersion = 1;
meta.CreatedOn = datetime('now','TimeZone','local');
meta.MATLABVersion = version;
meta.SessionFile = files.name;
meta.SessionFileModified = datetime(files.datenum,'ConvertFrom','datenum');
meta.BehaviorUpdated = behClass.UpdateTime;
meta.CodePaths = [string(scriptFile); string(which('ExtractTopTrajectory')); ...
    string(which('GetVideoEventInfo')); string(which(class(behClass)))];
meta.Code = arrayfun(@(path) string(fileread(path)),meta.CodePaths);

%% All behavior trials remain in the output, including those without a clip.
DLCTrackingOut = ExtractTopTrajectory(behClass,ephys,settings,meta);
outName = "DLCTrackingOutTop_" + DLCTrackingOut.Subject + "_" + DLCTrackingOut.Session + ".mat";
outFile = fullfile(settings.root,outName);
pendingFile = [tempname(settings.root) '.mat'];
save(pendingFile,'DLCTrackingOut','-v7.3');
movefile(pendingFile,outFile,'f');
fprintf('Saved %s\n',outFile);

