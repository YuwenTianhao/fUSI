% main.m - Ultrafast ultrasound demo pipeline
% Author    : Tianhao Yuwen
% Affiliation: Tsinghua University
% Contact   : ywth25@mails.tsinghua.edu.cn
% Created   : 2025-12-11
% License   : MIT
%
% This script:
%   1) sets probe & FOV,
%   2) loads raw RF frames,
%   3) applies cosine band-pass filtering,
%   4) runs DAS beamforming,
%   5) performs SVD-based clutter filtering and PDI visualization.

clear; close all; clc;

%% ================== QUICK TUNING PANEL ==================
data_root   = '';                                 % folder with raw frames
frames_used = 700;                                % number of frames to use

%% Probe Settings
p.c      = 1.51;                    % sound speed [mm/us]
p.dx     = 0.1;                     % element pitch [mm]
p.Sfreq  = 80;                      % sampling frequency [MHz]
p.Rret   = 0;                       % first sample delay after emission [us]
p.DF     = 0.2;                     % numerical aperture (dimensionless)
p.nsamples = 2048 - 80;             % number of RF samples
p.nch    = 128;                     % number of channels
p.angles = (-15:5:15) * pi/180;     % emission angles [rad]
p.BW     = 16;                      % transmit bandwidth [MHz]

p.Res  = p.c / (2 * p.BW);          % theoretical axial resolution [mm]
p.MaxD = (p.c * p.nsamples) / ...   % max imaging depth [mm]
         (2 * p.Sfreq);

disp('Probe settings:');
disp(p);

%% FOV Settings
% grid spacing in depth and lateral
fov.dz    = p.c / p.Sfreq;          % depth step [mm] (same as lambda_z)
fov.dx    = p.dx / 2;               % lateral step [mm]
fov.depth = 13;                     % max depth [mm]

x = 0:fov.dx:(p.nch-1)*p.dx;        % lateral axis [mm]
z = 2:fov.dz:fov.depth;             % depth axis [mm]

% pre-compute time-of-flight indices and aperture window
[idx_tof, win_apod] = calcTof(p, x, z);   % black box: delay table + aperture

%% Prepare frame list
dirs = dir(data_root);
dirs = dirs(~startsWith({dirs.name}, '.'));   % drop '.', '..', '.DS_Store', and all hidden dot-files

frame_idx = 1:frames_used;

%% Beamform all frames (DAS)
bf_seq = complex(zeros(numel(z), numel(x), numel(frame_idx), 'single'));  % [nz x nx x nt]

for k = 1:frames_used
    frame_path = fullfile(data_root, dirs(frame_idx(k)).name);

    % 1) load raw RF data (black box)
    rf = dataLoader(frame_path, p);              % [nsamp x nch x nang] real

    % 2) bandpass filtering in RF domain (empirical band 15–20 MHz)
    rf_struct = bandfilter(rf, p, [15, 20]);
    rf_filt   = rf_struct.RF_filt;

    % 3) analytic signal via Hilbert transform
    if ~isa(rf_filt, 'single'), rf_filt = single(rf_filt); end
    iq = hilbert(rf_filt);                       % [nsamp x nch x nang] complex

    % 4) DAS beamforming (black box)
    bf_frame = das_mex(iq, idx_tof, win_apod);   % [nz x nx] complex

    bf_seq(:,:,k) = bf_frame;

    fprintf('frame %d / %d\n', k, frames_used);

    clear rf rf_struct rf_filt iq bf_frame
end

%% Display: B-mode for 1st frame
bmode = squeeze(bf_seq(:,:,1));
bmode = abs(bmode);
bmode = bmode / max(bmode, [], "all");   % normalize
bmode_db = 20*log10(bmode + eps);        % avoid log(0)

figure;
imagesc(x, z, bmode_db, [-50, 0]);
axis image;
colormap(gray);
xlabel('Width [mm]');
ylabel('Depth [mm]');
title('B-mode (frame 1)');

clear bmode bmode_db

%% SVD-based clutter filtering + PDI
% reshape to Casorati matrix: each column = one frame
casorati = reshape(bf_seq, [], frames_used);   % [nz*nx x nt]

% this is the only place we treat as a small "engine" for now
filtered_casorati = svd_clutter_filter(casorati, frames_used);

% reshape back to [z x x x t]
bf_filtered = reshape(filtered_casorati, length(z), length(x), frames_used);

% power Doppler: time-average of squared magnitude
pdi = mean(abs(bf_filtered).^2, 3);
pdi = pdi / max(pdi, [], "all");      % normalize
pdi_db = 20*log10(pdi + eps);

figure;
imagesc(x, z, pdi_db, [-45, 0]);
axis image;
colormap hot;
xlabel('Width [mm]');
ylabel('Depth [mm]');
title('Power Doppler (SVD filtered)');

%% ===== local function: SVD clutter filter =====
function filtered_matrix = svd_clutter_filter(casorati_matrix, n_frames)
% SVD clutter filter.
% Idea: remove lowest and highest singular modes (tissue + noise),
% keep mid-rank components (blood flow). Cut indices are empirical.

    [U, S, V] = svd(casorati_matrix, "econ");

    switch n_frames
        case 1000
            % keep roughly [401 .. 799]
            S(1:400,1:400)       = 0;
            S(800:end,800:end)   = 0;
        case 700
            % keep roughly [211 .. 524]
            S(1:210,1:210)       = 0;
            S(525:end,525:end)   = 0;
        case 500
            % keep roughly [151 .. 399]
            S(1:150,1:150)       = 0;
            S(400:end,400:end)   = 0;
        case 200
            % keep roughly [ 61 .. 149]
            S(1:60,1:60)         = 0;
            S(150:end,150:end)   = 0;
        otherwise
            % fallback: no truncation (for debugging)
            warning('svd_clutter_filter: no empirical cut for n_frames=%d, no truncation applied.', n_frames);
    end

    filtered_matrix = U * S * V.';
end