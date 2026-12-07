function app = EMG_Fatigue_Monitor(varargin)
%EMG_FATIGUE_MONITOR  Replays a Cerqueira recording and warns before exhaustion.
%   EMG_Fatigue_Monitor            opens the window
%   app = EMG_Fatigue_Monitor('Visible', 'off')   hidden (for tests/screenshots)
%
%   Panels: (1) filtered EMG of the target muscle with its envelope,
%   (2) MNF/MDF of the target muscle and MNF of the other muscles as % of the
%   first 20 s (personal fatigue trend), (3) the fatigue state score (k-means, no labels) with
%   the 0.5 alarm line, plus a status lamp.
%   All computing is in fm_load_trial, fm_prepare and fm_step (tested by
%   test_app_logic.m); this file only draws. The App Designer version
%   (EMGFatigueMonitorApp.mlapp) follows app/APP_build_guide.md and calls the
%   same three functions.
%
%   app.load(s, tr), app.goTo(i), app.play(), app.stop() and app.fig are
%   returned for scripting (e.g. screenshots with exportapp).

    p = inputParser; p.addParameter('Visible', 'on'); p.parse(varargin{:});
    P = fm_params();
    L = load(P.app.modelFile); model = L.model;
    st = struct('R', [], 'i', 1, 'D', [], 'acc', 0, 'last', tic);

    % Layout = the App Designer layout in APP_build_guide.md (absolute positions,
    % [left bottom width height] in pixels, origin at the bottom left of a
    % 1180 x 760 window). Each Tag is the component name to use in App Designer.
    fig = uifigure('Name', 'EMG Fatigue Monitor', 'Position', [80 60 1180 760], 'Resize', 'off', ...
        'Visible', p.Results.Visible, 'Tag', 'UIFigure');
    lbl = @(txt, pos, tag) uilabel(fig, 'Text', txt, 'Position', pos, 'HorizontalAlignment', 'right', 'Tag', tag);
    lbl('Subject', [15 714 50 22], 'SubjectDropDownLabel');
    ddS = uidropdown(fig, 'Items', string(1:13), 'Value', '1', 'Position', [70 712 60 26], 'Tag', 'SubjectDropDown');
    lbl('Trial', [145 714 35 22], 'TrialDropDownLabel');
    ddT = uidropdown(fig, 'Items', string(1:12), 'Value', '1', 'Position', [185 712 60 26], 'Tag', 'TrialDropDown');
    lbl('Model', [260 714 45 22], 'ModelDropDownLabel');
    ddM = uidropdown(fig, 'Items', {'held-out (honest)', 'full (all subjects)'}, 'Position', [310 712 150 26], ...
        'Tag', 'ModelDropDown');
    uibutton(fig, 'Text', 'Load', 'Position', [480 710 80 30], 'Tag', 'LoadButton', 'ButtonPushedFcn', @(~, ~) onLoad());
    uibutton(fig, 'Text', 'Play', 'Position', [570 710 80 30], 'Tag', 'PlayButton', 'ButtonPushedFcn', @(~, ~) play());
    uibutton(fig, 'Text', 'Pause', 'Position', [660 710 80 30], 'Tag', 'PauseButton', 'ButtonPushedFcn', @(~, ~) pausePlay());
    lbl('Speed', [760 714 45 22], 'SpeedDropDownLabel');
    ddSpeed = uidropdown(fig, 'Items', {'x1', 'x5', 'x20', 'x60'}, 'Value', 'x20', 'Position', [810 712 65 26], ...
        'Tag', 'SpeedDropDown');
    lamp = uilabel(fig, 'Text', '  no recording loaded', 'FontWeight', 'bold', 'FontSize', 15, ...
        'BackgroundColor', [0.9 0.9 0.9], 'Position', [15 668 1150 34], 'Tag', 'StatusLamp');
    info = uilabel(fig, 'Text', '', 'FontAngle', 'italic', 'Position', [15 642 1150 22], 'Tag', 'InfoLabel');

    ax1 = uiaxes(fig, 'Position', [15 455 1150 180], 'Tag', 'EMGAxes');
    ax2 = uiaxes(fig, 'Position', [15 235 1150 210], 'Tag', 'TrendAxes');
    ax3 = uiaxes(fig, 'Position', [15 15 1150 210], 'Tag', 'ProbAxes');
    title(ax1, 'Target muscle EMG (filtered) and envelope'); xlabel(ax1, 'time (s)'); ylabel(ax1, 'mV');
    title(ax2, 'Personal fatigue trend (% of the first 20 s, 15 s mean)'); xlabel(ax2, 'time (s)'); ylabel(ax2, '% of start');
    title(ax3, 'Fatigue state score, EMG only (0 = fresh, 1 = fatigued; found without labels; alarm at 0.5)'); xlabel(ax3, 'time (s)'); ylabel(ax3, 'fatigue score');

    tmr = timer('ExecutionMode', 'fixedRate', 'Period', 0.1, 'TimerFcn', @(~, ~) tick(), 'BusyMode', 'drop');
    fig.CloseRequestFcn = @(~, ~) closeApp();

    app.fig = fig; app.load = @loadTrial; app.goTo = @goTo; app.play = @play; app.stop = @pausePlay;
    app.state = @getState;

    function out = getState()
        out = st;   % nested function, so it sees the current state (an anonymous function would copy it)
    end

    function onLoad()
        loadTrial(str2double(ddS.Value), str2double(ddT.Value));
    end

    function loadTrial(s, tr)
        pausePlay(); ddS.Value = string(s); ddT.Value = string(tr);
        lamp.Text = '  loading...'; lamp.BackgroundColor = [0.9 0.9 0.9]; drawnow;
        st.D = fm_load_trial(s, tr, P);
        mode = ternary(startsWith(ddM.Value, 'held'), 'heldout', 'full');
        st.R = fm_prepare(st.D, model, mode, P);
        info.Text = st.R.info;
        R = st.R;
        xlim(ax2, [0 1.03*R.ET]); xlim(ax3, [0 1.03*R.ET]);
        yl = [min(R.trend(:, 1:3), [], 'all') max(R.trend(:, 1:3), [], 'all')];
        ylim(ax2, [min(80, yl(1) - 2) max(110, yl(2) + 2)]); ylim(ax3, [0 1]);
        goTo(1);
    end

    function goTo(i)
        if isempty(st.R), return; end
        st.i = i; S = fm_step(st.R, i, P);
        plot(ax1, S.emgT, 1e3*S.emg, 'Color', [0.6 0.6 0.6]); hold(ax1, 'on');
        plot(ax1, S.emgT, 1e3*S.env, 'Color', [0.85 0.33 0.1], 'LineWidth', 1.5); hold(ax1, 'off');
        xlim(ax1, [S.t - P.app.emgShowSec, S.t]);
        cla(ax2); hold(ax2, 'on');
        cols = [0 0.45 0.74; 0.30 0.75 0.93; 0.47 0.67 0.19];
        for j = 1:3, plot(ax2, S.tc, S.trend(:, j), 'Color', cols(j, :), 'LineWidth', 1.5); end
        yline(ax2, 100, 'k:'); hold(ax2, 'off');
        legend(ax2, st.R.trendNames(1:3), 'Location', 'southwest');
        cla(ax3); hold(ax3, 'on');
        plot(ax3, S.tc, S.ps, 'Color', [0.64 0.08 0.18], 'LineWidth', 2);
        yline(ax3, st.R.threshold, 'r--', 'alarm level', 'LabelHorizontalAlignment', 'left');
        if S.alarm, xline(ax3, st.R.alarmT, 'r-', sprintf('alarm %.0f s', st.R.alarmT)); end
        if S.done, xline(ax3, st.R.ET, 'k-', 'end (exhaustion)'); end
        hold(ax3, 'off');
        lamp.Text = ['  ' S.message];
        switch S.status
            case 'baseline', lamp.BackgroundColor = [0.85 0.85 0.85];
            case 'ok',       lamp.BackgroundColor = [0.70 0.90 0.70];
            case 'warning',  lamp.BackgroundColor = [1.00 0.55 0.45];
        end
        if S.done, pausePlay(); end
    end

    function tick()
        if isempty(st.R) || ~isvalid(fig), pausePlay(); return; end
        dt = toc(st.last); st.last = tic;   % real time since the last tick (ticks are dropped while drawing)
        st.acc = st.acc + str2double(extractAfter(ddSpeed.Value, 'x'))*dt;   % recording seconds = windows
        nStep = floor(st.acc); if nStep < 1, return; end
        st.acc = st.acc - nStep;
        st.i = min(numel(st.R.tc), st.i + nStep);
        goTo(st.i); drawnow limitrate;
    end

    function play()
        if isempty(st.R), onLoad(); end
        if strcmp(tmr.Running, 'off'), st.last = tic; start(tmr); end
    end

    function pausePlay()
        if isvalid(tmr) && strcmp(tmr.Running, 'on'), stop(tmr); end
    end

    function closeApp()
        pausePlay(); if isvalid(tmr), delete(tmr); end
        delete(fig);
    end
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end
