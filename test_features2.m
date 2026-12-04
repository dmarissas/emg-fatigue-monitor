% test_features2.m  (Step 3b)
% Checks lib/window_features2.m on made-up signals with known behaviour:
% a "slower" (lower-frequency) EMG-like signal must give lower MNF/MDF,
% higher FInsm5 and band ratio, and fewer zero crossings. Stops at the
% first failed check.

addpath(fullfile(fileparts(mfilename('fullpath')), 'lib'));
P = fatigue_params(); rng(3);
fs = 1259; n = 60*fs;
x = randn(n, 1);
fast = bandfilt(x, fs, [80 300], P.notch);          % "fresh" muscle: power at higher frequencies
slow = bandfilt(x, fs, [30 120], P.notch);          % "fatigued": power shifted down
Ff = window_features2(fast, fs, P); Fs = window_features2(slow, fs, P);
c = @(name) strcmp(P.feat2Names, name);

assert(size(Ff, 1) == 59 && size(Ff, 2) == 7, 'window count: 60 s at 1 s steps gives 59 windows');
assert(median(Fs(:, c('MNFw'))) < median(Ff(:, c('MNFw'))), 'MNFw lower for the slow signal');
assert(median(Fs(:, c('MDFw'))) < median(Ff(:, c('MDFw'))), 'MDFw lower for the slow signal');
assert(median(Fs(:, c('FI5'))) > 10*median(Ff(:, c('FI5'))), 'FInsm5 much higher for the slow signal');
assert(median(Fs(:, c('BR'))) > median(Ff(:, c('BR'))), 'band ratio higher for the slow signal');
assert(median(Fs(:, c('ZC'))) < median(Ff(:, c('ZC'))), 'fewer zero crossings for the slow signal');
assert(all(Ff(:, c('SpEnt')) > 0 & Ff(:, c('SpEnt')) <= 1), 'spectral entropy in (0, 1]');

% Welch MNF agrees with the periodogram MNF of window_features on average, and varies less
[~, mnfP] = window_features(fast, fs, P);
assert(abs(median(Ff(:, c('MNFw'))) - median(mnfP)) < 3, 'Welch and periodogram MNF agree within 3 Hz');
assert(std(Ff(:, c('MNFw'))) < std(mnfP), 'Welch MNF is less noisy than the single periodogram');

% amplitude: doubling the signal doubles WL and leaves the spectral features unchanged
F2 = window_features2(2*fast, fs, P);
assert(max(abs(F2(:, c('WL'))./Ff(:, c('WL')) - 2)) < 1e-9, 'WL scales with amplitude');
assert(max(abs(F2(:, c('MNFw')) - Ff(:, c('MNFw')))) < 1e-9, 'MNFw does not depend on amplitude');

fprintf('test_features2: all checks passed (MNFw fast %.0f Hz, slow %.0f Hz)\n', ...
    median(Ff(:, c('MNFw'))), median(Fs(:, c('MNFw'))));
