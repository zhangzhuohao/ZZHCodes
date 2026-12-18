%%  File information
% Use this func to find video files and associated timestamp files.
% go to folder that includes video files, use 'ShowAviFiles' to get vid
% file names and folder name

% revised by ZZH, 5/5/2023

% run ShowAviFiles.m, select any vid file

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%% Fill in the following information %%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear; clc;

fprintf("\nGPS video clipping with ephys recording ...\n");

scn_scl = getScreenScale(); % the scale ratio of the main display screen

bit_code = 1; % whether the led mark using bit coding

% Set views to clip
view_top   = 1; % Choice view
view_field = 0; % Shuttle view
view_front = 0; % Front-choice view
view_init  = 0; % Initial view

%% Loading data - Ephys (RTarray), Behavior (BehSessionClass), Video
% Get session information by pwd
path_info = split(pwd, filesep);
Subject = path_info{end-2};
Session = path_info{end};

% load Ephys data
disp('... loading RTarray ...');
r_file = sprintf('./RTarray_%s_%s.mat', Subject, Session);
if exist(r_file, 'file')
    load(r_file, 'r');
else
    error("No RTarray file!");
end

% load Behavior data
disp('... loading behavior class ...');
beh_file = dir(sprintf('GPSBehSessionClass*%s*%s.mat', upper(Subject), Session));
if ~isempty(beh_file)
    load(beh_file.name);
    BehClass = obj;
    clear obj;
else
    error("No Behavior class file!");
end

% load video files
disp('... find videos ...');
VideoFolder = fullfile(pwd, 'Video');
if ~isfolder(VideoFolder)
    error('No video folder!');
end

% Top view
if view_top
    VideoFolderTop = fullfile(VideoFolder, 'Top');
    if ~isfolder(VideoFolderTop)
        errordlg('No top-view video folder!');
    else
        fprintf("\nTop-view vedios folder: \n%s\n", VideoFolderTop);
        [vidFilesTop, tsFilesTop, ~] = ShowAviFiles(VideoFolderTop, 'Top');
        fprintf(" Videos\t\tTimestamps\n");
        cellfun(@(vid, ts) fprintf(" %s\t%s\n", vid, ts), vidFilesTop, tsFilesTop);
    end
end

% Field View
if view_field
    VideoFolderField = fullfile(VideoFolder, 'Field');
    if ~isfolder(VideoFolderField)
        errordlg('No field-view video folder!');
    else
        fprintf("\nField-view vedios folder: \n%s\n", VideoFolderField);
        [vidFilesField, tsFilesField, ~] = ShowAviFiles(VideoFolderField, 'Field');
        fprintf(" Videos\t\tTimestamps\n");
        cellfun(@(vid, ts) fprintf(" %s\t%s\n", vid, ts), vidFilesField, tsFilesField);
    end
end


%% Set clipping parameters
MarkingEvent  = 'CentInTime';  % use this time to match led-on time and align ephys, bpod and video timestamps
LagEvent      = 'InitInTime';  % the video timestamps shifted at trial ends (might result from bpod data saving). Align the video ts within blocks from current init-in to next init-in (-500ms)
CheckingEvent = 'CentOutTime'; % use this time to check ts mapping

VideoEvent  =   'CentInTime';   % make video clips based on this event

% Gather parameters to ClipInfo
ClipInfo               = struct();
ClipInfo.VideoFolder   = VideoFolder;
ClipInfo.MarkingEvent  = MarkingEvent;
ClipInfo.LagEvent      = LagEvent;
ClipInfo.CheckingEvent = CheckingEvent;
ClipInfo.VideoEvent    = VideoEvent;

% Top
if view_top
    ClipInfoTop = ClipInfo;
    ClipInfoTop.VideoFolderTop = VideoFolderTop;
    ClipInfoTop.Pre            = 1000;
    ClipInfoTop.Post           = 3000;
end

% Field
if view_field
    ClipInfoField = ClipInfo;
    ClipInfoField.VideoFolderField  = VideoFolderField;
    ClipInfoField.Pre               = 10000;
    ClipInfoField.Post              = 500;
end

% Init
if view_init
    ClipInfoInit = ClipInfo;
    ClipInfoInit.VideoFolderInit = VideoFolderInit;
    ClipInfoInit.Pre             = 2000;
    ClipInfoInit.Post            = 2000;
    ClipInfoInit.VideoEvent      = 'InitOutTime';
end

% Front
if view_front
    ClipInfoFront = ClipInfo;
    ClipInfoFront.VideoFolderFront = VideoFolderFront;
    ClipInfoFront.Pre              = 1000;
    ClipInfoFront.Post             = 3000;
end


% Behavior
BehTable = BehClass.BehavTable;
IntTable = BehClass.Interruption;

tMarkingEventBeh  = BehTable.(MarkingEvent)  + BehTable.TrialStartTime; % in seconds
tLaggingEventBeh  = BehTable.(MarkingEvent)  - BehTable.(LagEvent); % in second
tCheckingEventBeh = BehTable.(CheckingEvent) + BehTable.TrialStartTime; % in seconds
tTrialIndexBeh    = BehTable.Trials;

% Ephys
rb = r.Behavior;

id_mark = find(strcmpi(rb.Labels, ['Poke' MarkingEvent(1:end-4)]));
tMarkingEventEphys  = rb.EventTimings(rb.EventMarkers==id_mark); % in ms
id_lag = find(strcmpi(rb.Labels, ['Poke' LagEvent(1:end-4)]));
tLaggingEventEphys  = tMarkingEventEphys - rb.EventTimings(rb.EventMarkers==id_lag); % in ms
id_chk = find(strcmpi(rb.Labels, ['Poke' CheckingEvent(1:end-4)]));
tCheckingEventEphys = rb.EventTimings(rb.EventMarkers==id_chk); % in ms
tTrialIndexEphys    = rb.TrialID;


%% ROI masking
mask_range = [1000 3000];
if view_top
    % Define mask
    fprintf("\n----------------------------------------");
    fprintf("\n----------------------------------------");
    [Mask_Top, FigMask] = ExtractMask(fullfile(VideoFolderTop, vidFilesTop{1}), mask_range);
    % save this fig
    SaveNameFigMask = fullfile(VideoFolder, "ROI_Mask_Top");
    print(FigMask, '-dpng', SaveNameFigMask);
end

if view_field && bit_code
    % Define mask
    fprintf("\n----------------------------------------");
    fprintf("\n----------------------------------------");
    [Mask_Field, FigMask] = ExtractMask(fullfile(VideoFolderField, vidFilesField{1}), mask_range);
    % save this fig
    SaveNameFigMask = fullfile(VideoFolder, "ROI_Mask_Field");
    print(FigMask, '-dpng', SaveNameFigMask);
end


%% Extract top view ROI intensity
if view_top
    % gather timestamps
    FrameTs           = [];
    FrameIdx          = [];
    for i = 1:length(tsFilesTop)
        fileID     = fopen(fullfile(VideoFolderTop, tsFilesTop{i}), 'r');
        formatSpec = '%f' ;
        NumOuts    = fscanf(fileID, formatSpec); % this contains frame time (in ms) and frame index
        fclose(fileID);

        ind_brk  = find(NumOuts==0); % the break between timestamps and frame index
        FrameTs  = [FrameTs; NumOuts(1:ind_brk-1)];   % frame timestamps
        FrameIdx = [FrameIdx; NumOuts(ind_brk+1:end)]; % frame index
    end

    % gather video frames
    tic
    fprintf("\n----------------------------------------");
    fprintf("\n----------------------------------------");
    fprintf("\nExtracting Top marking events ...\n");

    tsROI        = [];
    SummedROI    = [];
    AviFrameIndx = [];
    AviFileIndx  = [];
    j = 0;
    for i = 1:length(vidFilesTop)
        filename = fullfile(VideoFolderTop, vidFilesTop{i});
        vidObj   = VideoReader(filename);

        for k = 1:vidObj.NumFrames
            % map video frames, timestamps and video file
            j = j + 1;
            tsROI = [tsROI; FrameTs(j)];
            AviFileIndx  = [AviFileIndx; i];
            AviFrameIndx = [AviFrameIndx; k];

            % Based on "mask", in top view, extract pixel intensity in ROI from all frames
            thisFrame = read(vidObj, k);
            thisFrame = thisFrame(:, :, 1);
            roi_k     = sum(thisFrame(Mask_Top));

            SummedROI = [SummedROI; roi_k];
        end
        toc
    end
    clear i k roi_k
    tsStartTop = tsROI(1);
    tsROI      = tsROI - tsStartTop; % onset normalized to 0

    MyVidFiles = cell(length(AviFileIndx), 1);
    for i = 1:length(MyVidFiles)
        MyVidFiles{i} = vidFilesTop{AviFileIndx(i)};
    end

    FrameInfoTop              = struct();
    FrameInfoTop.tframe       = tsROI;
    FrameInfoTop.mask         = Mask_Top;
    FrameInfoTop.ROI          = SummedROI;
    FrameInfoTop.AviFile      = vidFilesTop;
    FrameInfoTop.AviFileIndx  = AviFileIndx;
    FrameInfoTop.AviFrameIndx = AviFrameIndx;
    FrameInfoTop.MyVidFiles   = MyVidFiles;

    % Save for now because it takes a long time to get tsROI
    SaveNameFrameInfo = fullfile(VideoFolder, "FrameInfoTop.mat");
    save(SaveNameFrameInfo, "FrameInfoTop");
end


%% Alignment top view tsROI and MarkingEvent
if view_top
    % use threshold method to find LED onset
    fprintf("\n----------------------------------------");
    fprintf("\n----------------------------------------");
    [tLEDon, tLEDoff, FigLEDon] = FindLEDonoffGPS(tsROI, SummedROI);
    SaveNameFigLEDon = fullfile(VideoFolder, "LED_On_Top");
    print(FigLEDon, '-dpng', SaveNameFigLEDon);

    %%
    fprintf("\n----------------------------------------");
    fprintf("\n----------------------------------------\n");

    if bit_code
        % decode trial index from led marker, the IndOut is decoded trial
        % index, which may not be equal to the position in BehTable -
        % some trials might be deleted for bugs.
        [IndOut, IndHead, FigDecode] = decodeBitMarker(tLEDon, tLEDoff, 'bit_len', 60, 'bit_num', 9, 'head_on_dur', 120, 'head_off_dur', 60, 'fs', 50, 'sample_dur', tsROI(end), 'to_plot', false);
        print(FigDecode, '-dpng', fullfile(VideoFolder, 'BitDecoding_Top'));
        IndValid = ismember(IndOut, tTrialIndexBeh);
        IndOut   = IndOut(IndValid);
        IndHead  = IndHead(IndValid);
        tLEDon   = tLEDon(IndHead);

        tMarkingEventBehTop = nan(length(IndOut), 1);
        tLaggingEventBehTop = nan(length(IndOut), 1);
        tMarkingEventEphysTop = nan(length(IndOut), 1);
        tLaggingEventEphysTop = nan(length(IndOut), 1);        
        for i = 1:length(IndOut)
            tMarkingEventBehTop(i) = tMarkingEventBeh(tTrialIndexBeh==IndOut(i));
            tLaggingEventBehTop(i) = tLaggingEventBeh(tTrialIndexBeh==IndOut(i));
            tMarkingEventEphysTop(i) = tMarkingEventEphys(tTrialIndexEphys==IndOut(i));
            tLaggingEventEphysTop(i) = tLaggingEventEphys(tTrialIndexEphys==IndOut(i));
        end

        IndValid = ~isnan(tMarkingEventBehTop) & ~isnan(tMarkingEventEphysTop);
        IndOut   = IndOut(IndValid);
        tLEDon   = tLEDon(IndValid);
        Trials   = IndOut;
        tMarkingEventBehTop = tMarkingEventBehTop(IndValid);
        tLaggingEventBehTop = tLaggingEventBehTop(IndValid);
        tMarkingEventEphysTop = tMarkingEventEphysTop(IndValid);
        tLaggingEventEphysTop = tLaggingEventEphysTop(IndValid);
    else
        [IndOut, FigAlign] = findseqmatchrev(tMarkingEventBeh*1000, tLEDon, 1);
        % these LEDon times are the ones that cannot be matched to trigger. It must be a false positive signal that was picked up by mistake in "tLEDon = FindLEDon(tsROI, SummedROI);"
        tLEDon = tLEDon(~isnan(IndOut)); % remove them
        IndOut = IndOut(~isnan(IndOut)); % at this point, each LEDon time can be mapped to a trigger time in b (Indout)
        Trials = IndOut;
        SaveNameFigAlign = fullfile(VideoFolder, "AlignmentBpod");
        print(FigAlign, '-dpng', SaveNameFigAlign);
        tMarkingEventBehTop = tMarkingEventBeh(IndOut);
        tLaggingEventBehTop = tLaggingEventBeh(IndOut);

        [IndOut, FigAlign] = findseqmatchrev(tMarkingEventEphys, tLEDon, 1);
        % these LEDon times are the ones that cannot be matched to trigger. It must be a false positive signal that was picked up by mistake in "tLEDon = FindLEDon(tsROI, SummedROI);"
        tLEDon(isnan(IndOut)) = []; % remove them
        Trials(isnan(IndOut)) = []; % remove them
        tMarkingEventBehTop(isnan(IndOut)) = []; % remove them
        tLaggingEventBehTop(isnan(IndOut)) = []; % remove them
        IndOut(isnan(IndOut)) = []; % at this point, each LEDon time can be mapped to a trigger time in b (Indout)
        SaveNameFigAlign = fullfile(VideoFolder, "AlignmentEphys");
        print(FigAlign, '-dpng', SaveNameFigAlign);
        tMarkingEventEphysTop = tMarkingEventEphys(IndOut);
        tLaggingEventEphysTop = tLaggingEventEphys(IndOut);
    end
    FrameInfoTop.tLEDon = tLEDon;
    FrameInfoTop.Indout = IndOut;
    FrameInfoTop.Trials = Trials;
    FrameInfoTop.tLEDonBpod  = tMarkingEventBehTop; % LED timing in Bpod's world
    FrameInfoTop.tLEDonEphys = tMarkingEventEphysTop; % LED timing in Ephys' world
    FrameInfoTop.tEventBpod  = tMarkingEventBehTop; % LED timing in Bpod's world
    FrameInfoTop.tEventEphys = tMarkingEventEphysTop; % LED timing in Ephys' world

    %% Now, let's redefine the frame time. Each frame time should be re-mapped to the timespace in bpod.
    % all frame times are here: FrameInfo.tframe
    tFrames2Bpodms  = MapVidFrameTime2Bpod(tLEDon, tMarkingEventBehTop*1000, tLaggingEventBehTop*1000, tsROI);
    tFrames2Ephysms = MapVidFrameTime2Bpod(tLEDon, tMarkingEventEphysTop, tLaggingEventEphysTop, tsROI);
    FrameTableTop = table(tsROI, tFrames2Ephysms, tFrames2Bpodms, SummedROI, AviFileIndx, AviFrameIndx, MyVidFiles);

    SaveNameFrameTable = fullfile(VideoFolder, "FrameInfoTop.csv");
    writetable(FrameTableTop, SaveNameFrameTable);

    FrameInfoTop.tFramesInBpod  = tFrames2Bpodms;
    FrameInfoTop.tFramesInEphys = tFrames2Ephysms;

    save(SaveNameFrameInfo, "FrameInfoTop");
end


%% Extract field view ROI intensity
if view_field
    % gather timestamps
    FrameTs           = [];
    FrameIdx          = [];
    for i = 1:length(tsFilesField)
        fileID     = fopen(fullfile(VideoFolderField, tsFilesField{i}), 'r');
        formatSpec = '%f' ;
        NumOuts    = fscanf(fileID, formatSpec); % this contains frame time (in ms) and frame index
        fclose(fileID);

        ind_brk  = find(NumOuts==0); % the break between timestamps and frame index
        FrameTs  = [FrameTs; NumOuts(1:ind_brk-1)];   % frame timestamps
        FrameIdx = [FrameIdx; NumOuts(ind_brk+1:end)]; % frame index
    end

    % gather video frames
    tic
    fprintf("\n----------------------------------------");
    fprintf("\n----------------------------------------");
    fprintf("\nExtracting Field marking events ...\n");

    tsROI        = [];
    AviFrameIndx = [];
    AviFileIndx  = [];
    if bit_code
        SummedROI = [];
    end
    j = 0;
    for i = 1:length(vidFilesField)
        filename = fullfile(VideoFolderField, vidFilesField{i});
        vidObj   = VideoReader(filename);

        for k = 1:vidObj.NumFrames
            % map video frames, timestamps and video file
            j = j + 1;
            tsROI = [tsROI; FrameTs(j)];
            AviFileIndx  = [AviFileIndx; i];
            AviFrameIndx = [AviFrameIndx; k];

            if bit_code
                % Based on "mask", in Field view, extract pixel intensity in ROI from all frames
                thisFrame = read(vidObj, k);
                thisFrame = thisFrame(:, :, 1);
                roi_k     = sum(thisFrame(Mask_Field));

                SummedROI = [SummedROI; roi_k];
            end
        end
        toc
    end
    clear i k roi_k
    if bit_code
        tsStartField = tsROI(1);
        tsROI        = tsROI - tsStartField; % onset normalized to 0
    else
        tsROI        = tsROI - tsStartTop; % onset normalized to 0
    end

    MyVidFiles = cell(length(AviFileIndx), 1);
    for i = 1:length(MyVidFiles)
        MyVidFiles{i} = vidFilesField{AviFileIndx(i)};
    end

    FrameInfoField              = struct();
    FrameInfoField.tframe       = tsROI;
    FrameInfoField.mask         = Mask_Field;
    if bit_code
        FrameInfoField.ROI          = SummedROI;
    end
    FrameInfoField.AviFile      = vidFilesField;
    FrameInfoField.AviFileIndx  = AviFileIndx;
    FrameInfoField.AviFrameIndx = AviFrameIndx;
    FrameInfoField.MyVidFiles   = MyVidFiles;

    % Save for now because it takes a long time to get tsROI
    SaveNameFrameInfo = fullfile(VideoFolder, "FrameInfoField.mat");
    save(SaveNameFrameInfo, "FrameInfoField");

    clear i
end


%% Alignment field view tsROI and MarkingEvent
if view_field
    if bit_code
        % use threshold method to find LED onset
        fprintf("\n----------------------------------------");
        fprintf("\n----------------------------------------");
        [tLEDon, tLEDoff, FigLEDon] = FindLEDonoffGPS(tsROI, SummedROI);
        SaveNameFigLEDon = fullfile(VideoFolder, "LED_On_Field");
        print(FigLEDon, '-dpng', SaveNameFigLEDon);

        %%
        fprintf("\n----------------------------------------");
        fprintf("\n----------------------------------------\n");
        tMarkingEventBehField = nan(length(IndOut), 1);
        tLaggingEventBehField = nan(length(IndOut), 1);
        tMarkingEventEphysField = nan(length(IndOut), 1);
        tLaggingEventEphysField = nan(length(IndOut), 1);

        % decode trial index from led marker, the IndOut is decoded trial
        % index, which may not be equal to the position in BehTable -
        % some trials might be deleted for bugs.
        [IndOut, IndHead, FigDecode] = decodeBitMarker(tLEDon, tLEDoff, 'bit_len', 60, 'bit_num', 9, 'head_on_dur', 120, 'head_off_dur', 60, 'fs', 50, 'sample_dur', tsROI(end), 'to_plot', false);
        print(FigDecode, '-dpng', fullfile(VideoFolder, 'BitDecoding_Field'));
        IndValid = ismember(IndOut, tTrialIndexBeh);
        IndOut   = IndOut(IndValid);
        IndHead  = IndHead(IndValid);
        tLEDon   = tLEDon(IndHead);

        for i = 1:length(IndOut)
            tMarkingEventBehField(i) = tMarkingEventBeh(tTrialIndexBeh==IndOut(i));
            tLaggingEventBehField(i) = tLaggingEventBeh(tTrialIndexBeh==IndOut(i));
            tMarkingEventEphysField(i) = tMarkingEventEphys(tTrialIndexEphys==IndOut(i));
            tLaggingEventEphysField(i) = tLaggingEventEphys(tTrialIndexEphys==IndOut(i));
        end

        IndValid = ~isnan(tMarkingEventBehField) & ~isnan(tMarkingEventEphysField);
        IndOut   = IndOut(IndValid);
        tLEDon   = tLEDon(IndValid);
        Trials   = IndOut;
        tMarkingEventBehField = tMarkingEventBehField(IndValid);
        tLaggingEventBehField = tLaggingEventBehField(IndValid);
        tMarkingEventEphysField = tMarkingEventEphysField(IndValid);
        tLaggingEventEphysField = tLaggingEventEphysField(IndValid);
    else % Use top view to map timestamps

    end
    FrameInfoField.tLEDon = tLEDon;
    FrameInfoField.Indout = IndOut;
    FrameInfoField.Trials = Trials;
    FrameInfoField.tLEDonBpod  = tMarkingEventBehField; % LED timing in Bpod's world
    FrameInfoField.tLEDonEphys = tMarkingEventEphysField; % LED timing in Ephys' world
    FrameInfoField.tEventBpod  = tMarkingEventBehField; % LED timing in Bpod's world
    FrameInfoField.tEventEphys = tMarkingEventEphysField; % LED timing in Ephys' world

    %% Now, let's redefine the frame time. Each frame time should be re-mapped to the timespace in bpod.
    % all frame times are here: FrameInfo.tframe
    tFrames2Bpodms  = MapVidFrameTime2Bpod(tLEDon, tMarkingEventBehField*1000, tLaggingEventBehField*1000, tsROI);
    tFrames2Ephysms = MapVidFrameTime2Bpod(tLEDon, tMarkingEventEphysField, tLaggingEventEphysField, tsROI);
    FrameTableField = table(tsROI, tFrames2Ephysms, tFrames2Bpodms, SummedROI, AviFileIndx, AviFrameIndx, MyVidFiles);

    SaveNameFrameTable = fullfile(VideoFolder, "FrameInfoField.csv");
    writetable(FrameTableField, SaveNameFrameTable);

    FrameInfoField.tFramesInBpod  = tFrames2Bpodms;
    FrameInfoField.tFramesInEphys = tFrames2Ephysms;

    save(SaveNameFrameInfo, "FrameInfoField");
end

%% Check if another event is also aligned
% % Previously, we have defined checking event:
% % CheckingEvent = 'CenterLightTime'; % use this time to align bpod and video ts
% % tCheckingEvent = eval(['thisTable.' CheckingEvent]); % in seconds
% CheckAnotherEvent = 1;
% if CheckAnotherEvent % still working on this
% end
% 

%% Make video clips
% Extrct           =       "ExportVideoFiles(b, FrameInfo, 'Event', 'Press', 'TimeRange', [2000 3000], 'SessionName',strrep(fileinfo.MED(1:10), '-', ''), 'RatName', MEDfile(27:strfind(MEDfile, '.')-1), 'Remake', 0)";
% MakeSheet   =      "MakeSpreadSheet(b, FrameInfo, 'Event', 'Press', 'TimeRange', [2000 3000], 'SessionName', strrep(fileinfo.MED(1:10), '-', ''), 'RatName', MEDfile(27:strfind(MEDfile, '.')-1))";

% make video clip based on two tables: a behavioral data table and a frame
% info table
% 
SaveNameUsedData = fullfile(VideoFolder, "UsedData.mat");
save(SaveNameUsedData, 'FrameTableTop', 'FrameTableField', 'FrameInfoTop', 'FrameInfoField', 'ClipInfo', 'ClipInfoTop', 'ClipInfoField');

%%
clearvars -except SaveNameUsedData scn_scl r;
load(SaveNameUsedData);

%%
% fprintf("\n----------------------------------------");
% fprintf("\n----------------------------------------");
% 
ExportVideoClipFromAviEphys_Top(r, FrameInfoTop, ClipInfoTop, scn_scl, 1, 0);

% ExportVideoClipFromAviEphys_Field(r, FrameInfoField, ClipInfoField, scn_scl, 1, 0);

% 
% % ExportVideoClipFromAvi(BehTable, IntTable, FrameTableFront, SessionInfo, ClipInfo, ScnScale, 0, "Front", 1);
% 
% ExportVideoClipFromAvi_Init(BehTable, FrameTableInit, SessionInfo, ClipInfoInit, scn_scl, 0, 0);
% 
% fprintf("\n----------------------------------------");
% fprintf("\n----------------------------------------");
% fprintf("\nDone.\n\n");
% 
% 
