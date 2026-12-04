% make_app_screenshots.m  (Step 4)
% Opens the EMG Fatigue Monitor hidden, replays one recording with the
% held-out (honest) model and saves screenshots at three moments:
% baseline, before the alarm, and the end. For the report and slides.
% Output: results/figures/F30_app_<moment>.png

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'app'));
P = fm_params();
if ~exist('SHOT', 'var'), SHOT = [5 5]; end   % subject, trial (biceps curl, alarm 66 s before the end)
app = EMG_Fatigue_Monitor('Visible', 'off');
app.load(SHOT(1), SHOT(2));
st = app.state(); R = st.R; n = numel(R.tc);
iA = R.alarmIdx; if isempty(iA), iA = n; end
moments = {'1_baseline', 10; '2_before_alarm', max(find(R.ready, 1), iA - 20); '3_end', n};
for k = 1:size(moments, 1)
    app.goTo(moments{k, 2}); drawnow;
    f = fullfile(P.figDir, sprintf('F30_app_%s.png', moments{k, 1}));
    exportapp(app.fig, f);
    fprintf('saved %s (t = %.0f s)\n', f, R.tc(moments{k, 2}));
end
delete(app.fig);
