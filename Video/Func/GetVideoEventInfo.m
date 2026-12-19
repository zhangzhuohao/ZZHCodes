function eventInfo = GetVideoEventInfo(behClass,ephys)
% One row per actual trial ID. All event times here are session ms.
% Choice and trigger events can be sparse and are handled separately.
behTable = behClass.BehavTable;
eventInfo.Beh = table(behTable.Trials(:),'VariableNames',{'TrialID'});
assert(all(isfinite(behTable.Trials)) && numel(unique(behTable.Trials))==height(behTable),'Invalid behavior IDs');
if ~isempty(ephys)
    eventInfo.Ephys = table(ephys.TrialID(:),'VariableNames',{'TrialID'});
    assert(all(isfinite(ephys.TrialID)) && numel(unique(ephys.TrialID))==height(eventInfo.Ephys),'Invalid ephys IDs');
end
for eventName = ["CentInTime","InitInTime","InitOutTime","CentOutTime"]
    eventInfo.Beh.(eventName) = 1000*(behTable.TrialStartTime+behTable.(eventName));
    if ~isempty(ephys)
        label = "Poke"+erase(eventName,"Time");
        labelIdx = find(strcmpi(ephys.Labels,label));
        assert(isscalar(labelIdx),'Missing or ambiguous %s',label);
        eventTimesMs = ephys.EventTimings(ephys.EventMarkers==labelIdx);
        assert(numel(eventTimesMs)==height(eventInfo.Ephys),'Expected one %s per ephys trial',label);
        eventInfo.Ephys.(eventName) = eventTimesMs(:);
    end
end
end
