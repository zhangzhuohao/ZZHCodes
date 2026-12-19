function interrupted = ExportVideoClips(behClass,ephys,eventInfo,frameInfo,settings,viewName)
% Export one clip per matched trial on the native ephys or Bpod clock.
clip = settings.(viewName);
% Session scripts created before this option use the same default.
clip.visible = 'on';
if isfield(settings,'visible')
    clip.visible = validatestring(settings.visible,{'on','off'});
end
clipFolder = fullfile(settings.output,viewName,'Clips');
if ~isfolder(clipFolder), mkdir(clipFolder); end
[found,behRows] = ismember(frameInfo.Trials,eventInfo.Beh.TrialID);
assert(all(found),'Missing behavior IDs');
events = eventInfo.Beh;
eventRows = behRows;
frameTimesMs = frameInfo.tFramesInBpod;
if ~isempty(ephys)
    events = eventInfo.Ephys;
    [found,eventRows] = ismember(frameInfo.Trials,events.TrialID);
    assert(all(found),'Missing ephys IDs');
    frameTimesMs = frameInfo.tFramesInEphys;
end
behTable = behClass.BehavTable;
assert(isfinite(settings.play_speed) && settings.play_speed>0,'Expected positive playback speed');
assert(numel(frameTimesMs)==numel(frameInfo.tframe) && all(isfinite(frameTimesMs)),'Incomplete frame mapping');
numTrials = numel(eventRows);
fprintf('\n[%s] %s | -%g to +%g ms | matched trials: %d\n',...
    viewName,clip.VideoEvent,clip.Pre,clip.Post,numTrials);
exportTimer = tic;
numExisting = 0;
numChecks = 0;
numWritten = 0;
interrupted = false;
titleText = sprintf('Clipping %s %s | %s',behClass.Subject,behClass.Session,viewName);
progress = waitbar(0,'Preparing clips...','Name',titleText);
closeProgress = onCleanup(@()delete(progress(isgraphics(progress))));
for i = 1:numel(eventRows)
    if isgraphics(progress)
        waitbar((i-1)/numTrials,progress,sprintf('Trial %d (%d/%d) | Close to stop',...
            frameInfo.Trials(i),i,numTrials));
    end
    if ~isgraphics(progress), break; end
    if i==1 || mod(i,10)==0 || i==numTrials
        fprintf('  Processing %d/%d | trial ID %d | %d written | %.1f s elapsed\n',...
            i,numTrials,frameInfo.Trials(i),numWritten,toc(exportTimer));
    end
    eventRow = eventRows(i);
    eventTimeMs = events.(clip.VideoEvent)(eventRow);
    % Never bridge a file boundary. Allow the original 50 ms edge tolerance.
    windowStart = eventTimeMs-clip.Pre;
    windowEnd = eventTimeMs+clip.Post;
    clipFrames = find(frameTimesMs>=windowStart & frameTimesMs<=windowEnd);
    if numel(clipFrames)<2 ...
            || eventTimeMs-frameTimesMs(clipFrames(1))<clip.Pre-50 ...
            || frameTimesMs(clipFrames(end))-eventTimeMs<clip.Post-50 ...
            || frameInfo.AviFileIndx(clipFrames(1))~=frameInfo.AviFileIndx(clipFrames(end))
        fprintf('Skipping %s trial %d: incomplete or split window.\n',viewName,frameInfo.Trials(i));
        continue
    end
    clipStem = sprintf('%s_%s_%s%d_%sView',behClass.Subject,behClass.Session,...
        erase(clip.VideoEvent,'Time'),round(eventTimeMs),viewName);
    videoPath = fullfile(clipFolder,[clipStem '.mp4']);
    if ~settings.remake && isfile(videoPath)
        assert(isfile(fullfile(clipFolder,[clipStem '.mat'])),'Existing video lacks metadata: %s',videoPath);
        numExisting = numExisting+1;
        continue
    end
    [~,eventFrame] = min(abs(frameTimesMs(clipFrames)-eventTimeMs));
    zeroTimeMs = frameTimesMs(clipFrames(eventFrame));
    reader = VideoReader(fullfile(settings.root,viewName,frameInfo.MyVidFiles{clipFrames(1)}));
    % VidMeta retains seconds for events and ms for per-frame timestamps.
    meta = struct('Subject',behClass.Subject,'Session',behClass.Session,'Event',clip.VideoEvent,...
        'EventIndex',frameInfo.Trials(i),'EventTimeB',eventInfo.Beh.(clip.VideoEvent)(behRows(i))/1000,...
        'FrameTimesB',frameInfo.tFramesInBpod(clipFrames),'FrameIndx',clipFrames,'NumFrames',numel(clipFrames),...
        'EventFrame',eventFrame,'NumFramePre',eventFrame-1,'NumFramePost',numel(clipFrames)-eventFrame,...
        'VideoName',videoPath,'SizeVideo',[reader.Height reader.Width],...
        'Code',mfilename('fullpath'),'CreatedOn',char(datetime('today')));
    if ~isempty(ephys)
        meta.EventTimeE = eventTimeMs/1000;
        meta.FrameTimesE = frameTimesMs(clipFrames);
    end
    % Keep an existing clip intact until its replacement is fully encoded.
    pendingPath = [tempname(clipFolder) '.mp4'];
    removePending = onCleanup(@()discardPartialClip(pendingPath));
    writer = VideoWriter(pendingPath,'MPEG-4');
    writer.FrameRate = settings.play_speed*round(median(1000./diff(frameTimesMs(clipFrames))),-1);
    writer.Quality = 100;
    renderClip(reader,writer,frameInfo.AviFrameIndx(clipFrames),frameTimesMs(clipFrames)-zeroTimeMs,viewName,clip,...
        behTable(behRows(i),:),ephys,events,eventRow,zeroTimeMs,behClass.Task,progress,i,numTrials);
    if ~isgraphics(progress), break; end
    movefile(pendingPath,videoPath,'f');
    if settings.frame_check
        checkTimeMs = events.(settings.CheckingEvent)(eventRow);
        meta = ExportVideoCheckFrame(meta,frameInfo,frameTimesMs,checkTimeMs,settings,viewName,clipStem);
        numChecks = numChecks+isfinite(meta.FrameCheck.FrameIndx);
    end
    VidMeta = meta;
    save(fullfile(clipFolder,[clipStem '.mat']),'VidMeta');
    numWritten = numWritten+1;
end
if ~isgraphics(progress)
    interrupted = true;
    fprintf('\n[%s] Video clipping interrupted by user at trial ID %d (%d/%d).\n',...
        viewName,frameInfo.Trials(i),i,numTrials);
    fprintf('  %d clips written in this view. Remaining views cancelled.\n',numWritten);
    return
end
fprintf('[%s] %d written, %d already present, %d incomplete or split | %.1f s\n',...
    viewName,numWritten,numExisting,numTrials-numWritten-numExisting,toc(exportTimer));
if settings.frame_check && numWritten>0
    fprintf('  %s check frames saved: %d/%d\n',settings.CheckingEvent,numChecks,numWritten);
end
end

function discardPartialClip(path)
% Remove only the temporary MP4 left by cancellation or an encoding error.
if isfile(path), delete(path); end
end

function renderClip(reader,writer,aviFrames,elapsedMs,viewName,clip,trial,ephys,events,eventRow,zeroTimeMs,task,progress,trialIdx,numTrials)
% Stream frames in camera order. Top has the event strip, Init has labels.
W = reader.Width;
H = reader.Height;
annotate = ismember(string(viewName),["Top","Init"]);
showFigure = annotate || strcmp(clip.visible,'on');
if showFigure
    scale = 1/getScreenScale();
    stripHeight = 2*ceil(0.15*H*scale)*strcmp(viewName,'Top');
    fig = figure('Visible',clip.visible,'Units','pixels','Position',[5 50 round(W*scale) round(H*scale)+stripHeight],...
        'Name',viewName,'Color','w','Toolbar','none','MenuBar','none','Resize','off',...
        'CloseRequestFcn',@(src,~)set(src,'Visible','off'));
    closeFig = onCleanup(@()delete(fig));
    if strcmp(clip.visible,'on') && isgraphics(progress)
        figure(progress); % Keep the cancellation control above the preview.
    end
    ax = axes(fig,'Units','pixels','Position',[1 1+stripHeight round(W*scale) round(H*scale)]);
    imageHandle = imagesc(ax,zeros(H,W),[0 250]);
    colormap(ax,gray); axis(ax,'off');
    if strcmp(viewName,'Top')
        cursor = eventStrip(fig,trial,ephys,events,eventRow,zeroTimeMs,clip,task);
    elseif strcmp(viewName,'Init')
        text(ax,W-20,40,{char(trial.Subject),char(task),sprintf('Trial %03d',trial.Trials)},...
            'Color','w','FontSize',18,'HorizontalAlignment','right','VerticalAlignment','top');
        timeLabel = text(ax,20,40,'','Color','y','FontSize',20);
    end
end
% H.264 pads odd frame dimensions. Restore the caller's warning state on exit.
paddingWarning = warning('off','MATLAB:audiovideo:VideoWriter:mp4FramePadded');
restoreWarning = onCleanup(@()warning(paddingWarning));
open(writer);
closeWriter = onCleanup(@()close(writer));
for j = 1:numel(aviFrames)
    % Refresh progress in small batches, but accept a close request every frame.
    if mod(j,10)==0 && isgraphics(progress)
        waitbar((trialIdx-1+(j-1)/numel(aviFrames))/numTrials,progress);
    end
    drawnow limitrate
    if ~isgraphics(progress), return; end
    img = im2gray(read(reader,aviFrames(j)));
    if clip.XRev, img = fliplr(img); end
    if showFigure
        imageHandle.CData = img;
    end
    if annotate
        if strcmp(viewName,'Top')
            cursor.Value = round(elapsedMs(j));
        else
            timeLabel.String = sprintf('%d ms',round(elapsedMs(j)));
        end
        writeVideo(writer,getframe(fig));
    else
        writeVideo(writer,repmat(img,1,1,3));
    end
end
end

function cursor = eventStrip(fig,trial,ephys,events,eventRow,zeroTimeMs,clip,task)
% Plot center occupancy, choice entry and cue intervals relative to event frame.
color = GPSColor();
centInMs = events.CentInTime(eventRow)-zeroTimeMs;
centOutMs = events.CentOutTime(eventRow)-zeroTimeMs;
if isempty(ephys)
    choiceMs = (trial.TrialStartTime+trial.ChoicePokeTime)*1000-zeroTimeMs;
    triggerMs = (trial.TrialStartTime+trial.TriggerCueTime)*1000-zeroTimeMs;
    outcome = string(trial.Outcome);
    foreperiodSec = trial.FP;
else
    choiceMs = ephys.EventTimings(ephys.EventMarkers==find(strcmp(ephys.Labels,'PokeChoiceIn')))-zeroTimeMs;
    triggerMs = ephys.EventTimings(ephys.EventMarkers==find(strcmp(ephys.Labels,'Trigger')))-zeroTimeMs;
    if strcmp(task,'KornblumSRT') && ephys.CueIndex(eventRow)==0, triggerMs = []; end
    outcome = string(ephys.Outcome(eventRow));
    foreperiodSec = ephys.Foreperiods(eventRow);
end
if ismember('ChoiceCueTime',trial.Properties.VariableNames)
    choiceCueSec = trial.ChoiceCueTime;
else
    choiceCueSec = [trial.ChoiceCueTime_1 trial.ChoiceCueTime_2];
end
choiceCueMs = centInMs+1000*(choiceCueSec-trial.CentInTime);
switch outcome
    case "Pre", outcome = "Premature";
    case "Cor", outcome = "Correct";
    case "Wro", outcome = "Wrong";
    case {"LateCorrect","LateWrong","LateMiss"}, outcome = "Late";
end
ax = axes(fig,'Position',[.05 .085 .9 .138],'NextPlot','add','XTick',-clip.Pre:500:clip.Post,...
    'XLim',[-clip.Pre clip.Post],'YColor','none','YLim',[0 1.25],'TickDir','out','FontSize',16);
xlabel(ax,'Time (ms)','FontWeight','bold');
if outcome~="Probe", xline(ax,centInMs+1000*foreperiodSec,'k:','LineWidth',2); end
plot(ax,[-clip.Pre centInMs centInMs centOutMs centOutMs clip.Post],[.5 .5 .2 .2 .5 .5],'k','LineWidth',2.5);
text(ax,-clip.Pre+5,.35,'Center poke','FontSize',ax.FontSize,'FontWeight','bold');
for x = reshape(choiceMs(choiceMs>=-clip.Pre & choiceMs<=clip.Post),1,[])
    patch(ax,x+[0 40 40 0],[.2 .2 .45 .45],color.(outcome),'EdgeColor','none');
end
text(ax,-clip.Pre+5,.8,'Choice cue','FontSize',ax.FontSize,'Color',color.Cue,'FontWeight','bold');
patch(ax,[choiceCueMs fliplr(choiceCueMs)],[.7 .7 .85 .85],color.Cue,'EdgeColor','none','FaceAlpha',.8);
blue = [30 144 255]/255;
text(ax,-clip.Pre+5,1.1,'Trigger cue','FontSize',ax.FontSize,'Color',blue,'FontWeight','bold');
for x = reshape(triggerMs(triggerMs>=-clip.Pre & triggerMs<=clip.Post),1,[])
    patch(ax,x+[0 250 250 0],[1 1 1.15 1.15],blue,'EdgeColor','none','FaceAlpha',.8);
end
cursor = xline(ax,0,'k','LineWidth',2,'Alpha',.6);
end
