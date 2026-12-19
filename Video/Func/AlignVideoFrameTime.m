function frameInfo = AlignVideoFrameTime(frameInfo,reference,eventInfo,settings,viewName)
% Map independent markers, or transfer the nearest Top frame's clock offset.
% reference is empty for a camera with its own LED.
hasOwnLED = isempty(reference);
if hasOwnLED
    reference = frameInfo;
else
    timesFromTopMs = frameInfo.tframe + (frameInfo.tsStart-reference.tsStart); % ms from Top start
    assert(timesFromTopMs(end)>=0 && timesFromTopMs(1)<=reference.tframe(end),'No Top overlap for %s',viewName);
    % Midpoint ties belong to the earlier frame, as in min(abs(...)).
    midpoints = (reference.tframe(1:end-1)+reference.tframe(2:end))/2;
    topFrameIdx = discretize(timesFromTopMs,[-inf;midpoints;inf],'IncludedEdge','right');
    offsetMs = timesFromTopMs-reference.tframe(topFrameIdx);
    frameInfo.Trials = reference.Trials;
    frameInfo.Indout = reference.Indout;
    frameInfo.tLEDon = reference.tLEDon-(frameInfo.tsStart-reference.tsStart);
end
clipEvent = settings.(viewName).VideoEvent;
for timeBase = string(fieldnames(eventInfo))'
    events = eventInfo.(timeBase);
    [found,trialRows] = ismember(reference.Trials,events.TrialID);
    assert(all(found),'Missing %s trial ID',timeBase);
    markerTimesMs = events.(settings.MarkingEvent)(trialRows);
    lagMs = markerTimesMs-events.(settings.LagEvent)(trialRows);
    if strcmp(viewName,'Init')
        lagMs(:) = 0; % Legacy Init mapping switches 500 ms before CentIn.
    end
    assert(all(isfinite(markerTimesMs+lagMs)),'Missing anchor or lag in %s',timeBase);
    if hasOwnLED || strcmp(viewName,'Init')
        mappedTimesMs = MapVidFrameTime2Bpod(reference.tLEDon,markerTimesMs,lagMs,reference.tframe);
    elseif timeBase=="Beh"
        mappedTimesMs = reference.tFramesInBpod;
    else
        mappedTimesMs = reference.tFramesInEphys;
    end
    if ~hasOwnLED
        mappedTimesMs = mappedTimesMs(topFrameIdx)+offsetMs;
    end
    % Legacy Bpod event fields are seconds. Both frame vectors are ms.
    if timeBase=="Beh"
        frameInfo.tLEDonBpod = markerTimesMs/1000;
        frameInfo.tEventBpod = events.(clipEvent)(trialRows)/1000;
        frameInfo.tFramesInBpod = mappedTimesMs;
    else
        frameInfo.tLEDonEphys = markerTimesMs;
        frameInfo.tEventEphys = events.(clipEvent)(trialRows);
        frameInfo.tFramesInEphys = mappedTimesMs;
    end
end
end
