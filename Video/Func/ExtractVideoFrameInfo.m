function frameInfo = ExtractVideoFrameInfo(viewFolder, hasLED, maskRange, outputFolder)
% Pair each camera TXT with its AVI and any size-limited continuations.
% Frame vectors are session-wide columns. File-local indices start at one.
[~,viewName] = fileparts(viewFolder);
txtFiles = dir(fullfile(viewFolder,'Cam*.txt'));
aviFiles = dir(fullfile(viewFolder,'Cam*.avi'));
assert(~isempty(txtFiles) && ~isempty(aviFiles),'Missing camera files in %s',viewFolder);
fprintf('\n[%s] %d AVI files, %d timestamp files\n',viewName,numel(aviFiles),numel(txtFiles));
blockTimes = cell(numel(txtFiles),1);
for i = 1:numel(txtFiles)
    txtPath = fullfile(viewFolder,txtFiles(i).name);
    fid = fopen(txtPath,'r');
    assert(fid>=0,'Cannot open %s',txtPath);
    txtValues = fscanf(fid,'%f');
    fclose(fid);
    firstIDRow = find(txtValues==0);
    assert(isscalar(firstIDRow) && firstIDRow>1,'Invalid first frame ID in %s',txtPath);
    blockTimes{i} = txtValues(1:firstIDRow-1);
    % Zero is the first camera ID. Exclude the N/n summary at the end
    % (fscanf stops at the slash). Keep zero-based IDs for gap checks only.
    cameraIDs = txtValues(firstIDRow:end-1);
    assert(numel(cameraIDs)==numel(blockTimes{i}),'Unexpected index count in %s',txtPath);
    if any(diff(cameraIDs)~=1)
        warning('Camera index jump in %s. Keeping recorded timestamps.',txtPath);
    end
end
[~,blockOrder] = sort(cellfun(@(t)t(1),blockTimes));
aviNames = {aviFiles.name}';
paired = false(size(aviNames));
frameInfo.AviFile = {};
frameInfo.AviFileIndx = [];
frameInfo.AviFrameIndx = [];
times_raw = []; % Camera timestamps in ms, one per stored AVI frame
for i = blockOrder(:)'
    [~,stem] = fileparts(txtFiles(i).name);
    baseFile = find(strcmpi(aviNames,[stem '.avi']));
    assert(isscalar(baseFile),'Missing AVI for %s',stem);
    splitFiles = find(startsWith(aviNames,[stem '_']));
    [~,partOrder] = sort(aviNames(splitFiles));
    previousCount = numel(times_raw);
    for k = [baseFile;splitFiles(partOrder(:))]'
        paired(k) = true;
        frameInfo.AviFile{end+1,1} = aviNames{k};
        reader = VideoReader(fullfile(viewFolder,aviNames{k}));
        fileFrames = reader.NumFrames;
        fprintf('  AVI %d/%d | %s | %d frames\n',numel(frameInfo.AviFile),numel(aviFiles),aviNames{k},fileFrames);
        frameInfo.AviFileIndx = [frameInfo.AviFileIndx; repmat(numel(frameInfo.AviFile),fileFrames,1)];
        frameInfo.AviFrameIndx = [frameInfo.AviFrameIndx; (1:fileFrames)'];
    end
    % Assume a single surplus timestamp is trailing. Never carry it into
    % the next TXT block, even when this block spans multiple AVI files.
    blockFrames = numel(frameInfo.AviFrameIndx)-previousCount;
    extraTimes = numel(blockTimes{i})-blockFrames;
    assert(blockFrames>0 && ismember(extraTimes,[0 1]),'AVI/TXT mismatch in %s (%d extra timestamps)',stem,extraTimes);
    if extraTimes
        warning('Ignoring one trailing timestamp in %s',stem);
    end
    times_raw = [times_raw; blockTimes{i}(1:blockFrames)]; %#ok<AGROW>
end
assert(all(paired),'Unpaired AVI in %s. Check recording boundaries.',viewFolder);
assert(all(isfinite(times_raw)) && all(diff(times_raw)>0),'Invalid frame times in %s',viewFolder);
frameInfo.tsStart = times_raw(1); % Shared camera clock, ms
frameInfo.tframe = times_raw-frameInfo.tsStart;
frameInfo.MyVidFiles = frameInfo.AviFile(frameInfo.AviFileIndx);
fprintf('[%s] %d frames indexed\n',viewName,numel(times_raw));
if ~hasLED
    return
end
fprintf('[%s] Select ROI: draw around the LED in the maximum projection (frames %d-%d).\n',viewName,maskRange(1),maskRange(2));
[frameInfo.mask,maskFig] = ExtractMask(fullfile(viewFolder,frameInfo.AviFile{1}),maskRange);
print(maskFig,'-dpng',fullfile(outputFolder,['ROI_Mask_' viewName]));
close(maskFig);
frameInfo.ROI = zeros(size(times_raw));
roiTimer = tic;
for i = 1:numel(frameInfo.AviFile)
    fprintf('[%s] Extracting ROI intensity | AVI %d/%d\n',viewName,i,numel(frameInfo.AviFile));
    reader = VideoReader(fullfile(viewFolder,frameInfo.AviFile{i}));
    for j = find(frameInfo.AviFileIndx==i)'
        frame = readFrame(reader);
        channel = frame(:,:,1);
        frameInfo.ROI(j) = sum(channel(frameInfo.mask));
        if mod(j,10000)==0 || j==numel(times_raw)
            fprintf('  %d/%d frames (%.1f%%) | %.1f s elapsed\n',...
                j,numel(times_raw),100*j/numel(times_raw),toc(roiTimer));
        end
    end
end
end
