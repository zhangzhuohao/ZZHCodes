function meta = ExportVideoCheckFrame(meta,frameInfo,frameTimesMs,checkTimeMs,settings,viewName,clipStem)
% Save the nearest original frame, including events outside the clip.
% An unavailable event or a recording gap has no valid check image.
meta.FrameCheck.Event = settings.CheckingEvent;
meta.FrameCheck.EventTime = checkTimeMs;
meta.FrameCheck.FrameIndx = NaN;
meta.FrameCheck.FrameTime = NaN;
[gapMs,frameIdx] = min(abs(frameTimesMs-checkTimeMs));
if ~isfinite(checkTimeMs) || gapMs>median(diff(frameInfo.tframe))
    warning('No %s frame near trial %d in %s',settings.CheckingEvent,meta.EventIndex,viewName);
    return
end
reader = VideoReader(fullfile(settings.root,viewName,frameInfo.MyVidFiles{frameIdx}));
img = read(reader,frameInfo.AviFrameIndx(frameIdx));
if settings.(viewName).XRev, img = fliplr(img); end
checkFolder = fullfile(fileparts(meta.VideoName),'FrameCheck');
if ~isfolder(checkFolder), mkdir(checkFolder); end
label = erase(settings.CheckingEvent,'Time');
imwrite(img,fullfile(checkFolder,[clipStem '_' label '.png']));
meta.FrameCheck.FrameIndx = frameIdx;
meta.FrameCheck.FrameTime = frameTimesMs(frameIdx);
end
