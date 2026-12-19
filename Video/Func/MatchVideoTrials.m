function frameInfo = MatchVideoTrials(frameInfo,eventInfo,settings,viewName)
% Decode independent LED markers or match single pulses to event sequences.
fprintf('\n[%s] Select LED-on periods. Right-click to finish each selection.\n',viewName);
fprintf('  1. Select the intensity threshold on the histogram.\n');
fprintf('  2. Mark points on the duration-amplitude plot to exclude noise below the line.\n');
[ledOnMs,ledOffMs,fig] = FindLEDonoffGPS(frameInfo.tframe,frameInfo.ROI);
print(fig,'-dpng',fullfile(settings.output,['LED_On_' viewName]));
close(fig);
markerEvent = settings.MarkingEvent;
fprintf('[%s] %d LED pulses detected\n',viewName,numel(ledOnMs));
behTrialIDs = eventInfo.Beh.TrialID;
if settings.bit_code
    fprintf('[%s] Decoding BitCode trial IDs...\n',viewName);
    bitParams = settings.bit;
    % Trim before decoding so returned header indices refer to the trimmed onset vector.
    headerMs = bitParams.head_on_dur + bitParams.head_off_dur;
    marginMs = headerMs + bitParams.bit_num*bitParams.bit_len + 5*round(1000/bitParams.fs);
    while ~isempty(ledOnMs) && ledOnMs(1)<marginMs
        ledOnMs(ledOnMs<ledOnMs(1)+marginMs) = [];
    end
    while ~isempty(ledOnMs) && frameInfo.tframe(end)-ledOnMs(end)<marginMs
        ledOnMs(ledOnMs>ledOnMs(end)-marginMs) = [];
    end
    assert(~isempty(ledOnMs),'No complete LED markers in %s',viewName);
    [trialIDs,headerIdx,fig] = decodeBitMarker(ledOnMs,ledOffMs,'bit_len',bitParams.bit_len,'bit_num',bitParams.bit_num,...
        'head_on_dur',bitParams.head_on_dur,'head_off_dur',bitParams.head_off_dur,'fs',bitParams.fs,'to_plot',false);
    print(fig,'-dpng',fullfile(settings.output,['BitDecoding_' viewName]));
    close(fig);
    ledOnMs = ledOnMs(headerIdx);
    matchIdx = trialIDs; % Legacy Indout stores IDs here and sequence rows for single pulses.
else
    fprintf('[%s] Matching LED onsets to Bpod %s...\n',viewName,markerEvent);
    [matchIdx,fig] = findseqmatchrev(eventInfo.Beh.(markerEvent),ledOnMs,1);
    print(fig,'-dpng',fullfile(settings.output,['AlignmentBpod_' viewName]));
    close(fig);
    matchIdx = matchIdx(:);
    keep = matchIdx>0;
    ledOnMs = ledOnMs(keep);
    matchIdx = matchIdx(keep);
    trialIDs = behTrialIDs(matchIdx);
    if isfield(eventInfo,'Ephys')
        fprintf('[%s] Matching retained onsets to ephys %s...\n',viewName,markerEvent);
        [matchIdx,fig] = findseqmatchrev(eventInfo.Ephys.(markerEvent),ledOnMs,1);
        print(fig,'-dpng',fullfile(settings.output,['AlignmentEphys_' viewName]));
        close(fig);
        matchIdx = matchIdx(:);
        keep = matchIdx>0;
        keep(keep) = eventInfo.Ephys.TrialID(matchIdx(keep))==trialIDs(keep);
        trialIDs = trialIDs(keep);
        matchIdx = matchIdx(keep);
        ledOnMs = ledOnMs(keep);
    end
end
% Intersect by ID in camera order, including sessions with deleted trials.
keep = ismember(trialIDs,behTrialIDs(isfinite(eventInfo.Beh.(markerEvent))));
if isfield(eventInfo,'Ephys')
    keep = keep & ismember(trialIDs,eventInfo.Ephys.TrialID(isfinite(eventInfo.Ephys.(markerEvent))));
end
frameInfo.Trials = trialIDs(keep);
frameInfo.Indout = matchIdx(keep);
frameInfo.tLEDon = ledOnMs(keep);
assert(numel(frameInfo.Trials)>=2 && all(diff(frameInfo.Trials)>0),...
    'Need at least two increasing trial IDs. Inspect %s alignment.',viewName);
fprintf('[%s] %d matched trials | first ID %d, last ID %d\n',...
    viewName,numel(frameInfo.Trials),frameInfo.Trials(1),frameInfo.Trials(end));
end
