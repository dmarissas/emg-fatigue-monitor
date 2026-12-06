% make_app_screenshots.m  (Step 4)
% Opens the EMG Fatigue Monitor hidden, replays one recording with the
% held-out (honest) model and saves screenshots at three moments:
% baseline, before the alarm, and the end. For the report and slides.
% Output: results/figures/Fig02-Fig04_app_<moment>.png

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'app'));
P = fm_params();
if ~exist('SHOT', 'var'), SHOT = [1 6]; end   % subject, trial (biceps curl, 211 s, alarm 89 s before the end; S5 T5 until 2026-12-05)
app = EMG_Fatigue_Monitor('Visible', 'off');
app.load(SHOT(1), SHOT(2));
st = app.state(); R = st.R; n = numel(R.tc);
iA = R.alarmIdx; if isempty(iA), iA = n; end
moments = {'02_app_baseline', 10; '03_app_before_alarm', max(find(R.ready, 1), iA - 20); '04_app_end', n};
for k = 1:size(moments, 1)
    app.goTo(moments{k, 2}); drawnow;
    f = fullfile(P.figDir, sprintf('Fig%s.png', moments{k, 1}));
    exportapp(app.fig, f);
    fprintf('saved %s (t = %.0f s)\n', f, R.tc(moments{k, 2}));
end
close(app.fig);   % runs the close request, which also deletes the playback timer
