function data = AlignVideoViews(data,eventInfo,settings,views)
% Process Top before dependent cameras and persist each completed frame map.
for viewCell = views
    viewName = viewCell{1};
    frameKey = ['FrameInfo' viewName];
    frameInfo = data.(frameKey);
    if isfield(frameInfo,'ROI')
        frameInfo = MatchVideoTrials(frameInfo,eventInfo,settings,viewName);
        reference = [];
    else
        reference = data.FrameInfoTop;
        fprintf('\n[%s] Using Top as the time reference (%d trials).\n',viewName,numel(reference.Trials));
    end
    fprintf('[%s] Mapping %d frame times...\n',viewName,numel(frameInfo.tframe));
    frameInfo = AlignVideoFrameTime(frameInfo,reference,eventInfo,settings,viewName);
    data.(frameKey) = frameInfo;
    save(fullfile(settings.output,[frameKey '.mat']),'-struct','data',frameKey,'-v7.3');
    frameTable = table(frameInfo.tframe,'VariableNames',{'tsROI'});
    if isfield(eventInfo,'Ephys'), frameTable.tFrames2Ephysms = frameInfo.tFramesInEphys; end
    frameTable.tFrames2Bpodms = frameInfo.tFramesInBpod;
    if isfield(frameInfo,'ROI'), frameTable.SummedROI = frameInfo.ROI; end
    frameTable.AviFileIndx = frameInfo.AviFileIndx;
    frameTable.AviFrameIndx = frameInfo.AviFrameIndx;
    frameTable.MyVidFiles = frameInfo.MyVidFiles;
    writetable(frameTable,fullfile(settings.output,[frameKey '.csv']));
    data.(['FrameTable' viewName]) = frameTable;
    fprintf('[%s] Saved %s.mat and %s.csv\n',viewName,frameKey,frameKey);
end
fprintf('Saving alignment results to UsedData.mat...\n');
data.ClipInfo = settings;
save(fullfile(settings.output,'UsedData.mat'),'-struct','data','-v7.3');
end
