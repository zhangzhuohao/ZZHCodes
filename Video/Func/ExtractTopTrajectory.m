function out = ExtractTopTrajectory(behClass,ephys,settings,meta)
% One row per behavior TrialID. Never filter the raw frame or trial arrays.
folder = fullfile(settings.root,'Top','Clips');
clips = dir(fullfile(folder,'*_TopView.mp4'));
assert(~isempty(clips),'No Top clips in %s',folder);
events = GetVideoEventInfo(behClass,ephys);
beh = behClass.BehavTable;
ids = events.Beh.TrialID;
n = numel(ids);
out.Subject = behClass.Subject;
out.Session = behClass.Session;
out.Task = behClass.Task;
out.View = 'Top';
out.Event = 'CentInTime';
out.Settings = settings;
% Keep the native time origins (session or trial) but report times in ms.
meta.BehaviorTimeFields = ["TrialStartTime","TrialCentInTime","InitInTime","InitOutTime", ...
    "CentInTime","CentOutTime","ChoicePokeTime","ChoiceCueTime","TriggerCueTime", ...
    "FP","RW","ST","HD","HDv","RT","MT","CT"];
out.TrialInfo = beh;
for key = meta.BehaviorTimeFields
    out.TrialInfo.(key) = 1000*beh.(key);
end
out.TrialInfo.LogST = log10(out.TrialInfo.ST);
out.EphysInfo = table();
hasEphys = false(n,1);
if ~isempty(ephys)
    out.EphysInfo = ephysEvents(events.Ephys,ephys,beh);
    [hasEphys,eRows] = ismember(ids,out.EphysInfo.TrialID);
end

% Preserve session properties needed by GPSTrajSessionClass without reloading RTarray.
for key = ["Protocol","TargetFP","Treatment","Dose","Label","Experimenter"]
    meta.(key) = behClass.(key);
end
meta.Units = "Times and durations: ms, LogST: log10(ms), Tracking: pixels";
meta.TrackingColumns = ["x","y","likelihood"];
meta.DLCSelection = "Latest CSV modification time, then lexicographically last filename";
if strlength(settings.scorer)>0, meta.DLCSelection = "Exact scorer: "+settings.scorer; end
models = table('Size',[numel(clips) 9],'VariableTypes', ...
    ["double","string","datetime","string","string","double","double","double","double"], ...
    'VariableNames',{'TrialID','CSV','Modified','Scorer','Network','Shuffle','Snapshot','Iteration','TrainPercent'});

flags = table(ids,false(n,1),false(n,1),hasEphys,'VariableNames', ...
    {'TrialID','HasClip','HasDLC','HasEphys'});
% NaN means unassessed, not a passed quality check. Use ==1 to select passes.
checks = ["ValidWindow","ValidPortLeft","ValidPortRight","ValidPortCenter", ...
    "HasFrameLoss","HasBadEarLeft","HasBadEarRight","NumBadFrames"];
for key = checks
    flags.(key) = nan(n,1);
end
trials = struct('TrialID',num2cell(ids),'BadEarLeft',[],'BadEarRight',[], ...
    'FrameGap',[],'FrameBeg0',NaN,'FrameEnd0',NaN,'FrameBeg',NaN,'FrameEnd',NaN);
allParts = strings(1,0);
fprintf('Top tracking | %s %s | %d trials | %d clips\n',out.Subject,out.Session,n,numel(clips));
for k = 1:numel(clips)
    [~,stem] = fileparts(clips(k).name);
    src = load(fullfile(folder,[stem '.mat']),'VidMeta');
    v = src.VidMeta;
    i = find(ids==v.EventIndex);
    assert(isscalar(i) && ~flags.HasClip(i),'Unknown or duplicate TrialID in %s',stem);
    assert(string(v.Subject)==string(out.Subject) && string(v.Session)==string(out.Session) ...
        && strcmp(v.Event,out.Event),'Session or event mismatch in %s',stem);
    flags.HasClip(i) = true;
    trials(i).ClipName = clips(k).name;
    if isfield(v,'Code'), trials(i).ClipCode = v.Code; end
    if isfield(v,'CreatedOn'), trials(i).ClipCreatedOn = v.CreatedOn; end
    trials(i).NumFrames = v.NumFrames;
    trials(i).FrameIndx = v.FrameIndx(:);
    trials(i).EventFrame = v.EventFrame;
    trials(i).FrameTimesB = v.FrameTimesB(:);
    trials(i).EventTimeB = v.EventTimeB*1000; % VidMeta events in s, frame timestamps in ms
    trials(i).FrameTimesE = [];
    trials(i).EventTimeE = [];
    assert(v.NumFrames>=2 && numel(v.FrameIndx)==v.NumFrames && all(diff(v.FrameIndx(:))>0) ...
        && ismember(v.EventFrame,1:v.NumFrames),'Invalid frame indices in %s',stem);
    checkClock(trials(i).FrameTimesB,trials(i).EventTimeB,events.Beh.CentInTime(i),v.NumFrames,stem);
    if hasEphys(i)
        assert(isfield(v,'FrameTimesE') && isfield(v,'EventTimeE'),'Missing ephys clock in %s',stem);
        trials(i).FrameTimesE = v.FrameTimesE(:);
        trials(i).EventTimeE = v.EventTimeE*1000;
        checkClock(trials(i).FrameTimesE,trials(i).EventTimeE, ...
            events.Ephys.CentInTime(eRows(i)),v.NumFrames,stem);
    else
        assert(~isfield(v,'FrameTimesE') && ~isfield(v,'EventTimeE'),'Unmatched ephys metadata in %s',stem);
    end

    [track,frame,model] = readTracking(folder,stem,settings.scorer,v.NumFrames);
    models(k,:) = [{ids(i)},model];
    trials(i).DLCFile = model{1};
    trials(i).Tracking = track;
    trials(i).Frame = frame;
    allParts = union(allParts,string(fieldnames(track))','stable');
    flags.HasDLC(i) = true;

    % Ports are stationary. Estimate each independently from the entire clip.
    [loc.L,flags.ValidPortLeft(i)] = portMean(track.port_left,settings.port_lh);
    [loc.R,flags.ValidPortRight(i)] = portMean(track.port_right,settings.port_lh);
    [loc.C,flags.ValidPortCenter(i)] = portMean(track.port_center,settings.port_lh);
    trials(i).PortLoc = loc;
    [trial,valid] = assessWindow(trials(i),beh(i,:),settings);
    trials(i) = trial;
    flags.ValidWindow(i) = valid;
    if valid
        idx = trial.FrameBeg0:trial.FrameEnd0;
        flags.HasFrameLoss(i) = any(trial.FrameGap(idx(2:end)));
        flags.HasBadEarLeft(i) = any(trial.BadEarLeft(idx));
        flags.HasBadEarRight(i) = any(trial.BadEarRight(idx));
        bad = idx(trial.BadEarLeft(idx) | trial.BadEarRight(idx));
        flags.NumBadFrames(i) = numel(bad);
        if settings.export_bad_labels && ~isempty(bad)
            exportBadLabels(folder,stem,frame(bad));
        end
    end
end
flags.ValidTrial = flags.HasClip & flags.HasDLC & flags.ValidWindow==1 & ...
    flags.ValidPortLeft==1 & flags.ValidPortRight==1 & flags.HasFrameLoss==0 & flags.NumBadFrames==0;
isPort = startsWith(allParts,"port_");
out.BodyParts = allParts(~isPort);
out.Ports = allParts(isPort);
out.TrialFlags = flags;
out.Trials = trials;
meta.DLC = sortrows(models,'TrialID');
out.meta = meta;
fprintf('Valid %d/%d | no clip %d | incomplete window %d | invalid side ports %d\n', ...
    nnz(flags.ValidTrial),n,nnz(~flags.HasClip),nnz(flags.ValidWindow==0), ...
    nnz(flags.ValidPortLeft==0 | flags.ValidPortRight==0));
fprintf('Frame loss %d | bad ears %d trials (%d frames) | ephys %d | DLC scorers %d\n', ...
    nnz(flags.HasFrameLoss==1),nnz(flags.NumBadFrames>0),sum(flags.NumBadFrames,'omitnan'), ...
    nnz(hasEphys),numel(unique(models.Scorer)));
end

function checkClock(times,event,expected,n,stem)
% Frame intervals may contain gaps, but time must increase on each clock.
assert(numel(times)==n && all(isfinite(times)) && all(diff(times)>0) && ...
    abs(event-expected)<1e-3,'Invalid clock or event mismatch in %s',stem);
end

function tbl = ephysEvents(tbl,ephys,beh)
% Ephys timestamps in session ms. Match sparse markers to the corresponding
% behavior latency from CentIn, never by position in a shorter marker list.
[found,rows] = ismember(tbl.TrialID,beh.Trials);
assert(all(found),'Ephys TrialID missing in behavior table.');
tbl.Outcome = string(ephys.Outcome(:));
tbl.Foreperiod = 1000*ephys.Foreperiods(:);
fields = ["ChoicePokeTime","TriggerCueTime"];
labels = ["PokeChoiceIn","Trigger"];
for j = 1:numel(fields)
    key = fields(j);
    tbl.(key) = nan(height(tbl),1);
    label = find(strcmpi(ephys.Labels,labels(j)));
    if isempty(label), continue; end
    assert(isscalar(label),'Ambiguous ephys label %s',labels(j));
    times = ephys.EventTimings(ephys.EventMarkers==label);
    expected = tbl.CentInTime + 1000*(beh.(key)(rows)-beh.CentInTime(rows));
    % A missing event or multiple candidates within 50 ms stays NaN.
    for i = find(isfinite(expected))'
        match = times(abs(times-expected(i))<=50);
        if isscalar(match), tbl.(key)(i) = match; end
    end
end
end

function [track,frame,model] = readTracking(folder,stem,scorer,n)
% Read a single-animal DLC CSV. Columns are identified by both header rows.
files = dir(fullfile(folder,[stem 'DLC*.csv']));
if strlength(scorer)>0
    files = files(strcmp({files.name},string(stem)+scorer+".csv"));
end
assert(~isempty(files),'Missing matching DLC CSV for %s',stem);
[~,order] = sort(string({files.name}));
files = files(order);
stamp = [files.datenum];
file = files(find(stamp==max(stamp),1,'last'));
path = fullfile(folder,file.name);
fid = fopen(path,'rt');
assert(fid>=0,'Cannot open %s',path);
cleanup = onCleanup(@()fclose(fid));
names = split(string(fgetl(fid)),',');
parts = split(string(fgetl(fid)),',');
coords = split(string(fgetl(fid)),',');
name = names(2);
assert(all(names(2:end)==name) && numel(parts)==numel(names) && numel(coords)==numel(parts) ...
    && (strlength(scorer)==0 || name==scorer),'Invalid DLC headers in %s',file.name);
raw = readmatrix(path,'NumHeaderLines',3,'Delimiter',',','FileType','text');
assert(isequal(size(raw),[n,numel(parts)]) && isequal(raw(:,1),(0:n-1)'), ...
    'DLC frame index or dimensions disagree with VidMeta in %s',file.name);
frame = raw(:,1)+1; % MATLAB and VideoReader are 1-based.
points = unique(parts(2:end),'stable');
required = ["ear_base_left","ear_base_right","port_left","port_right","port_center"];
assert(all(ismember(required,points)),'Missing ear base or port columns in %s',file.name);
track = struct();
for point = points'
    cols = find(parts==point);
    [ok,idx] = ismember(["x","y","likelihood"],coords(cols));
    assert(isvarname(point) && numel(cols)==3 && all(ok),'Invalid point %s in %s',point,file.name);
    track.(point) = raw(:,cols(idx)); % frames x [x, y, likelihood], in clip pixels
end

% Keep the full scorer even for models without a numeric snapshot suffix.
network = "";
shuffle = NaN;
snapshot = NaN;
tokens = regexp(char(name),'^DLC_([^_]+)_.+shuffle(\d+)_(\d+)$','tokens','once');
if ~isempty(tokens)
    network = string(tokens{1});
    shuffle = str2double(tokens{2});
    snapshot = str2double(tokens{3});
end
iteration = NaN;
trainPercent = NaN;
% Read only the model path text, without executing or unpickling the sidecar.
sidecar = [path(1:end-4) '_meta.pickle'];
if isfile(sidecar)
    fidMeta = fopen(sidecar,'rb');
    assert(fidMeta>=0,'Cannot read %s',sidecar);
    closeMeta = onCleanup(@()fclose(fidMeta));
    bytes = fread(fidMeta,Inf,'*uint8')';
    tokens = regexp(char(bytes),'iteration-(\d+)[\\/][^\\/]*-trainset(\d+)shuffle\d+','tokens','once');
    if ~isempty(tokens)
        iteration = str2double(tokens{1});
        trainPercent = str2double(tokens{2});
    end
end
model = {string(file.name),datetime(file.datenum,'ConvertFrom','datenum'), ...
    name,network,shuffle,snapshot,iteration,trainPercent};
end

function [xy,valid] = portMean(data,threshold)
% An invisible port has no estimated position. Raw predictions remain intact.
keep = data(:,3)>threshold & all(isfinite(data),2);
valid = any(keep);
xy = mean(data(keep,1:2),1);
end

function [tr,valid] = assessWindow(tr,beh,s)
% Retain all frames and both inclusive windows. NaN bounds indicate that
% the clip cannot cover the behavioral interval or the endpoint is absent.
left = tr.Tracking.ear_base_left;
right = tr.Tracking.ear_base_right;
tr.BadEarLeft = left(:,3)<s.ear_lh | ~all(isfinite(left),2);
tr.BadEarRight = right(:,3)<s.ear_lh | ~all(isfinite(right),2);
t = tr.FrameTimesB-tr.EventTimeB;
dt = diff(t);
tr.FrameGap = [false; dt>=s.frame_gap_factor*median(dt)]; % first frame after a gap
tr.FrameBeg0 = NaN;
tr.FrameEnd0 = NaN;
tr.FrameBeg = NaN;
tr.FrameEnd = NaN;
startMs = -s.pre_cent_in;
switch string(beh.Outcome)
    case {"Correct","Wrong"}
        endMs = 1000*(beh.ChoicePokeTime-beh.CentInTime);
    case {"Premature","Probe","Late","LateMiss","LateCorrect","LateWrong"}
        endMs = 1000*(beh.CentOutTime-beh.CentInTime)+s.post_cent_out;
    otherwise
        error('Unknown outcome %s in trial %d',string(beh.Outcome),tr.TrialID);
end
% Ignore round-off at exact sampling boundaries (all comparisons in ms).
tol = 1e-6;
idx = find(t>=startMs-tol & t<=endMs+tol);
valid = isfinite(endMs) && endMs>=0 && t(1)<=startMs+tol && t(end)>=endMs-tol ...
    && numel(idx)>=2 && ismember(tr.EventFrame,idx);
if ~valid, return; end
tr.FrameBeg0 = idx(1);
tr.FrameEnd0 = idx(end);
first = idx(1);
last = idx(end);
if s.extend_window
    good = ~(tr.BadEarLeft | tr.BadEarRight);
    % Never shrink the core or cross a bad boundary, even if tracking resumes.
    while first>1 && good(first) && good(first-1) && ~tr.FrameGap(first)
        first = first-1;
    end
    while last<tr.NumFrames && good(last) && good(last+1) && ~tr.FrameGap(last+1)
        last = last+1;
    end
end
tr.FrameBeg = first;
tr.FrameEnd = last;
end

function exportBadLabels(folder,stem,frames)
% Each clip frame is written once even if both ears fail.
dest = fullfile(folder,'BadLabels');
if ~isfolder(dest), mkdir(dest); end
video = VideoReader(fullfile(folder,[stem '.mp4']));
for k = 1:numel(frames)
    image = read(video,frames(k));
    imwrite(image,fullfile(dest,sprintf('%s_%03d.jpg',stem,frames(k))));
end
end
