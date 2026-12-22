% TEST_MLAPP  Checks app/EMGFatigueMonitorApp.mlapp (written by build_mlapp.m).
%   A. App Designer's own loader (the one used when you open the file in
%      App Designer) reads it without errors; component names, Positions and
%      callbacks are as in app/layout_table.md.
%   B. The app runs: load S1 T6 (the demo trial), play at x60 to the end, and the status line
%      reports the alarm 102 s before exhaustion (as in Fig04_app_end.png).
%   C. Closing the window removes the playback timer.
% Log: results/test_mlapp.txt

proj = fileparts(mfilename('fullpath'));
addpath(fullfile(proj, 'app'));
f = fullfile(proj, 'app', 'EMGFatigueMonitorApp.mlapp');
logf = fullfile(proj, 'results', 'test_mlapp.txt');
if isfile(logf), delete(logf); end
diary(logf);
fprintf('test_mlapp  %s\n%s\n\n', char(datetime('now')), f);

%% A. App Designer loader
[outcome, loaded] = appdesigner.internal.application.loadApp(f);
assert(strcmp(outcome.Status, 'success'), 'App Designer loadApp failed: %s', outcome.Status);
d = appdesigner.internal.serialization.SerializationFactory.createDeserializer(f);
ad = d.getAppData();
fig = ad.components.UIFigure;
assert(isequal(fig.Position, [80 60 1180 760]) && strcmp(fig.Resize, 'off'), 'window settings');
rows = regexp(fileread(fullfile(proj, 'app', 'layout_table.md')), ...
    '\| \d+ \| [^|]+\| `(\w+)` \| \[([\d ]+)\]', 'tokens');
assert(numel(rows) == 16, 'layout table has %d rows', numel(rows));
for k = 1:numel(rows)
    h = findall(fig, '-function', @(x) isprop(x, 'DesignTimeProperties') && strcmp(x.DesignTimeProperties.CodeName, rows{k}{1}));
    assert(numel(h) == 1, 'component %s missing', rows{k}{1});
    assert(isequal(h.Position, str2num(rows{k}{2})), 'Position of %s', rows{k}{1}); %#ok<ST2NM>
end
cbNames = sort({ad.code.Callbacks.Name});
assert(isequal(cbNames, sort({'LoadButtonPushed', 'PlayButtonPushed', 'PauseButtonPushed', 'UIFigureCloseRequest'})), 'callbacks');
assert(strcmp(ad.code.StartupCallback.Name, 'startupFcn'), 'startupFcn');
fprintf('A. App Designer loader: OK (16 components at the layout-table Positions, 4 callbacks + startupFcn)\n');

%% B. Run the app
app = EMGFatigueMonitorApp;
app.SubjectDropDown.Value = '1'; app.TrialDropDown.Value = '6'; app.SpeedDropDown.Value = 'x60';
app.LoadButton.ButtonPushedFcn(app.LoadButton, []);
assert(contains(app.StatusLamp.Text, 'baseline'), 'after Load: %s', app.StatusLamp.Text);
fprintf('B. after Load: "%s"\n', strtrim(app.StatusLamp.Text));
t0 = tic;
app.PlayButton.ButtonPushedFcn(app.PlayButton, []);
while ~contains(app.StatusLamp.Text, 'Recording ended') && toc(t0) < 60, pause(0.2); end
fprintf('   played the recording in %.1f s at x60\n', toc(t0));
Lm = load(fullfile(proj, 'app', 'exhaustion_model.mat')); Rx = fm_prepare(fm_load_trial(1, 6), Lm.model);
expected = ternary_txt(isnan(Rx.lead), 'no alarm', sprintf('alarm came %.0f s before the end', Rx.lead));
assert(contains(app.StatusLamp.Text, expected), 'end message: %s (expected "%s")', app.StatusLamp.Text, expected);
fprintf('   end: "%s"\n', strtrim(app.StatusLamp.Text));
exportapp(app.UIFigure, fullfile(proj, 'results', 'figures', 'Fig05_appdesigner_end.png'));

%% C. Close
app.UIFigure.CloseRequestFcn(app.UIFigure, []);
assert(isempty(timerfindall), 'timer left behind');
fprintf('C. closed, no timer left\n\nall checks passed\n');
diary off;

function s = ternary_txt(c, a, b)
    if c, s = a; else, s = b; end
end
