%% Recording settings - run from the session root
clear; clc; close all;
settings.root = pwd;
settings.output = pwd; % Use a separate folder to retain both clock versions.
settings.bit_code = true;
settings.field_led = true; % Michael 20240716a: set both switches to false.
settings.bit = struct('bit_len',60,'bit_num',9,'head_on_dur',120,'head_off_dur',60,'fs',50);
% Durations above are ms. fs is the LED camera rate in Hz.
settings.maskRange = [1000 3000]; % Inclusive frame numbers
settings.MarkingEvent = 'CentInTime';
settings.LagEvent = 'InitInTime';
settings.CheckingEvent = 'CentOutTime';

%% Views and clipping windows (ms)
views = {'Top','Field','Front','Init'};
exportViews = [true false false false]; % Same order as views
settings.Top = struct('VideoEvent','CentInTime','Pre',1000,'Post',3000,'XRev',false);
settings.Field = struct('VideoEvent','CentInTime','Pre',10000,'Post',500,'XRev',false);
settings.Front = settings.Top;
settings.Init = struct('VideoEvent','InitOutTime','Pre',2000,'Post',2000,'XRev',false);
settings.remake = true;
settings.frame_check = true;
settings.play_speed = 0.4;
settings.visible = 'on'; % Clip preview: 'on' or 'off'. The waitbar stays visible.
assert(any(exportViews),'Select at least one view');
if ~isfolder(settings.output), mkdir(settings.output); end

%% Load session
fprintf('\nGPS video clipping | Behavior + ephys\n');
fprintf('\n[1/4] Loading session data\n');
sessionFiles = dir('RTarray*.mat');
assert(isscalar(sessionFiles),'Expected one RTarray MAT file');
fprintf('  %s\n',sessionFiles.name);
load(sessionFiles.name,'r');
behClass = r.BehaviorClass;
ephys = r.Behavior;
clear r
eventInfo = GetVideoEventInfo(behClass,ephys);
fprintf('  %s | %s | %d behavior trials | %d ephys trials\n',...
    behClass.Subject,behClass.Session,height(eventInfo.Beh),height(eventInfo.Ephys));
fprintf('  Export views: %s\n  Output: %s\n',strjoin(views(exportViews),', '),settings.output);

%% Extract frame indices and LED intensities
% A reference Top recording is needed even when only Front or Init is exported.
hasLED = [true settings.field_led false false];
processViews = exportViews;
processViews(1) = exportViews(1) || any(exportViews & ~hasLED);
fprintf('\n[2/4] Select LED ROIs and extract frame intensities\n');
fprintf('  Manual ROI selection: %s\n',strjoin(views(processViews & hasLED),', '));
fprintf('  After extraction, select LED-on thresholds in step [3/4].\n');
data = struct();
for viewIdx = find(processViews)
    viewName = views{viewIdx};
    frameKey = ['FrameInfo' viewName];
    viewFolder = fullfile(settings.root,viewName);
    frameInfo = ExtractVideoFrameInfo(viewFolder,hasLED(viewIdx),settings.maskRange,settings.output);
    data.(frameKey) = frameInfo;
    % Keep the raw measurement separate until alignment succeeds.
    if isfield(frameInfo,'ROI')
        save(fullfile(settings.output,['Raw' frameKey '.mat']),'-struct','data',frameKey,'-v7.3');
    end
end

%% Match LED trials and map all frames
% To repeat threshold selection, reload RawFrameInfo*.mat into data.
fprintf('\n[3/4] Select LED-on thresholds, match trials and align frame times\n');
data = AlignVideoViews(data,eventInfo,settings,views(processViews));

%% Export clips - reload data = load(fullfile(settings.output,'UsedData.mat')) to reuse alignment
fprintf('\n[4/4] Exporting video clips\n');
for viewCell = views(exportViews)
    viewName = viewCell{1};
    interrupted = ExportVideoClips(behClass,ephys,eventInfo,data.(['FrameInfo' viewName]),settings,viewName);
    if interrupted
        return % Closing the waitbar also cancels the remaining views.
    end
end
fprintf('\nVideo clipping complete. Output: %s\n',settings.output);
