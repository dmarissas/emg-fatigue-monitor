% make_app_layout.m  (Step 4)
% Layout sheet for building EMGFatigueMonitorApp.mlapp in App Designer.
% Opens the code version of the app hidden (its layout is the App Designer
% layout), reads every component's name (Tag) and Position, and draws a
% numbered box on a screenshot of each component, with a key of names and
% positions.
% Output: results/figures/F31_app_layout.png and
%         app/layout_table.md (the same table as text)

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'app'));
P = fm_params();
app = EMG_Fatigue_Monitor('Visible', 'off');
figW = app.fig.Position(3); figH = app.fig.Position(4);

% components in reading order (top to bottom, left to right)
H = findall(app.fig, '-not', 'Tag', '', '-not', 'Tag', 'UIFigure');
H = H(arrayfun(@(h) startsWith(class(h), 'matlab.ui.control.'), H));   % components only (not plot lines)
pos = cell2mat(arrayfun(@(h) h.Position, H, 'UniformOutput', false));
[~, o] = sortrows([-round((pos(:, 2) + pos(:, 4))/20), pos(:, 1)]);   % rows from the top, then left to right
H = H(o); pos = pos(o, :);

typeOf = @(h) strrep(strrep(strrep(class(h), 'matlab.ui.control.', ''), 'UIAxes', 'Axes'), 'DropDown', 'Drop Down');
rows = cell(numel(H), 1);
for k = 1:numel(H)
    h = H(k); t = typeOf(h); extra = '';
    switch class(h)
        case 'matlab.ui.control.Label'
            if strcmp(h.Tag, 'StatusLamp'), extra = 'Text "no recording loaded", FontSize 15, bold, BackgroundColor [0.9 0.9 0.9]';
            elseif strcmp(h.Tag, 'InfoLabel'), extra = 'Text empty, FontAngle italic';
            else, extra = sprintf('Text "%s", HorizontalAlignment right', h.Text); end
        case 'matlab.ui.control.DropDown'
            it = h.Items; if numel(it) > 4, it = [it(1:2), {'...'}, it(end)]; end
            extra = sprintf('Items {%s}, Value "%s"', strjoin(it, ', '), h.Value);
        case 'matlab.ui.control.Button'
            extra = sprintf('Text "%s", ButtonPushedFcn callback', h.Text);
        case 'matlab.ui.control.UIAxes'
            extra = sprintf('Title "%s"', h.Title.String);
    end
    rows{k} = sprintf('| %d | %s | `%s` | [%d %d %d %d] | %s |', k, t, h.Tag, pos(k, :), extra);
end
tbl = [{sprintf('Window: `UIFigure`, Position [80 60 %d %d], Resize off, Name "EMG Fatigue Monitor"', figW, figH), '', ...
    '| # | Component | Name (Component Browser) | Position [left bottom width height] | Inspector settings |', ...
    '|---|---|---|---|---|'}, rows'];
fid = fopen(fullfile(P.proj, 'app', 'layout_table.md'), 'w'); fprintf(fid, '%s\n', tbl{:}); fclose(fid);
fprintf('%s\n', tbl{:});

% ---- annotated sheet (screenshot after a replay of S5 T5) ----
app.load(5, 5); st = app.state(); app.goTo(numel(st.R.tc)); drawnow;
exportapp(app.fig, fullfile(tempdir, 'fm_layout_shot.png'));
img = imread(fullfile(tempdir, 'fm_layout_shot.png'));
sx = size(img, 2)/figW; sy = size(img, 1)/figH;
fig = figure('Visible', 'off', 'Position', [0 0 1990 820], 'Color', 'w');
axI = axes(fig, 'Units', 'pixels', 'Position', [10 10 size(img, 2)/sx size(img, 1)/sy]);
image(axI, img); axis(axI, 'image', 'off'); hold(axI, 'on');
cols = lines(7);
for k = 1:numel(H)
    p = pos(k, :); c = cols(mod(k - 1, 7) + 1, :);
    x = p(1)*sx; y = (figH - p(2) - p(4))*sy; w = p(3)*sx; hh = p(4)*sy;
    rectangle(axI, 'Position', [x y w hh], 'EdgeColor', c, 'LineWidth', 2);
    text(axI, x + 2*sx, y + 2*sy, sprintf(' %d ', k), 'BackgroundColor', c, 'Color', 'w', 'FontWeight', 'bold', ...
        'FontSize', 9, 'VerticalAlignment', 'top', 'Margin', 1);
end
axT = axes(fig, 'Units', 'pixels', 'Position', [figW + 30 10 1990 - figW - 40 800]); axis(axT, 'off');
xlim(axT, [0 1]); ylim(axT, [0 1]);
text(axT, 0, 1, sprintf('EMG Fatigue Monitor: App Designer layout\nwindow %d x %d px, Resize off\nPosition = [left bottom width height]', figW, figH), ...
    'FontWeight', 'bold', 'FontSize', 11, 'VerticalAlignment', 'top');
for k = 1:numel(H)
    c = cols(mod(k - 1, 7) + 1, :);
    yk = 0.89 - (k - 1)*0.85/numel(H);
    text(axT, 0, yk, sprintf(' %d ', k), 'BackgroundColor', c, 'Color', 'w', 'FontWeight', 'bold', 'FontSize', 10);
    text(axT, 0.07, yk, sprintf('%s  (%s)\n[%d %d %d %d]', H(k).Tag, typeOf(H(k)), pos(k, :)), 'FontSize', 9.5, ...
        'Interpreter', 'none');
end
exportgraphics(fig, fullfile(P.figDir, 'F31_app_layout.png'), 'Resolution', 110);
delete(app.fig);
fprintf('saved results/figures/F31_app_layout.png and app/layout_table.md\n');
