function scale = getScreenScale()
    fig = figure('Visible', 'off');
    scale = fig.ScreenPixelsPerInch / groot().ScreenPixelsPerInch;
    close(fig);
end