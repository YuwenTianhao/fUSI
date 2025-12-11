

# fUSI: Simple ultrafast ultrasound demo

> Author: Tianhao Yuwen
>
> Affiliation: Tsinghua University 
>
> Contact: ywth25@mails.tsinghua.edu.cn
>
> License: MIT

This repository contains a **minimal** MATLAB pipeline for ultrafast ultrasound imaging:

- Load raw RF frames
- Apply a simple cosine band-pass filter
- Beamform with DAS (CPU or MEX)
- Do SVD clutter filtering
- Display B-mode and Power Doppler (PDI) images

---

## Step 0 — Add functions to MATLAB path

```matlab
addpath("functions/");
```

Make sure functions/ contains at least:

- dataLoader.m
- calcTof.m
- das.m / das_mex.c
- bandfilter.m

------

## **Step 1 — Quick tuning in** 'main.m'

At the top of main.m, set the main knobs:

```Matlab
%% ================== QUICK TUNING PANEL ==================
data_root   = '/Users/thyuwen/Desktop/unpacked';  % folder with raw frames
frames_used = 700;                                % number of frames to use
%% =======================================================
```

- data_root: folder that contains your unpacked raw data frames
- frames_used: how many frames to use for SVD / PDI

Each frame is assumed to be stored in one sub-folder under data_root.

------

## **Step 2 — Probe settings**

In main.m, p collects all probe / beamforming parameters:

```matlab
%% Probe Settings
p.c      = 1.51;                    % sound speed [mm/us]
p.dx     = 0.1;                     % element pitch [mm]
p.Sfreq  = 80;                      % sampling frequency [MHz]
p.Rret   = 0;                       % first sample delay after emission [us]
p.DF     = 0.2;                     % numerical aperture
p.nsamples = 2048 - 80;             % number of RF samples
p.nch    = 128;                     % number of channels
p.angles = (-15:5:15) * pi/180;     % emission angles [rad]
p.BW     = 16;                      % transmit bandwidth [MHz]

p.Res  = p.c / (2 * p.BW);          % theoretical axial resolution [mm]
p.MaxD = (p.c * p.nsamples) / ...   % max depth [mm]
         (2 * p.Sfreq);

disp('Probe settings:');
disp(p);
```

If you use a different probe or sampling scheme, update these fields accordingly.

------

## **Step 3 — Field of View (FOV) and delay table**

fov defines the imaging grid, and calcTof pre-computes delay indices for DAS:

```matlab
%% FOV Settings
fov.dz    = p.c / p.Sfreq;          % depth step [mm]
fov.dx    = p.dx / 2;               % lateral step [mm]
fov.depth = 13;                     % max depth [mm]

x = 0:fov.dx:(p.nch-1)*p.dx;        % lateral axis [mm]
z = 2:fov.dz:fov.depth;             % depth axis [mm]

[idx_tof, win_apod] = calcTof(p, x, z);   % delay table + aperture window
```

- If you want a different image size / resolution, tune fov.dx, fov.dz and fov.depth.
- calcTof is treated as a black box: it returns integer delay indices and an aperture mask.

------

## **Step 4 — Data folder and frame list**

The script collects a list of sub-folders under data_root and uses the first frames_used of them:

```matlab
dirs = dir(data_root);
dirs = dirs([dirs.isdir]);                    % keep only folders
dirs = dirs(~startsWith({dirs.name}, '.'));   % drop '.', '..', hidden folders

frame_idx = 1:frames_used;
```

Each dirs(k).name is passed to dataLoader as one frame.

------

## **Step 5 — Beamforming loop**

For each frame, the script:

1. Loads RF
2. Applies cosine band-pass filter
3. Computes analytic signal via Hilbert transform
4. Calls DAS (MEX or pure MATLAB)

Core codes：

```matlab
bf_seq = complex(zeros(numel(z), numel(x), frames_used, 'single'));

for k = 1:frames_used
    frame_path = fullfile(data_root, dirs(frame_idx(k)).name);

    % 1) load raw RF data
    rf = dataLoader(frame_path, p);      % [nsamp x nch x nang], real

    % 2) cosine band-pass filter (e.g. 15–20 MHz)
    filt    = bandfilter(rf, p, [15, 20]);   % last arg 'true' if you want a plot
    rf_filt = filt.RF_filt;

    % 3) analytic signal
    if ~isa(rf_filt, 'single'), rf_filt = single(rf_filt); end
    iq = hilbert(rf_filt);

    % 4) DAS beamforming
    bf_frame = das_mex(iq, idx_tof, win_apod);   % or das(iq, idx_tof, win_apod);

    bf_seq(:,:,k) = bf_frame;

    fprintf('Beamformed frame %d / %d\n', k, frames_used);
end
```

If you want to **visualize the filter** response, call:

```matlab
filt = bandfilter(rf, p, [15, 20], true);  % will plot H(f)
```

------

## **Step 6 — Compile DAS MEX (optional but recommended)**

If you can compile MEX on your system, do:

```matlab
mex -setup C++
mex -R2018a -O das_mex.c
```

Then MATLAB will generate das_mex.mex* (.mexmaca64 on macOS, .mexw64 on Windows).

If compilation succeeds, you should see something like:

```matlab
MEX 已成功完成
```

If you **cannot** compile MEX, simply switch:

```matlab
bf_frame = das_mex(iq, idx_tof, win_apod);
```

to

```matlab
bf_frame = das(iq, idx_tof, win_apod);  % pure MATLAB version, slower but same output
```

------

## **Step 7 — B-mode and PDI visualization**

### **B-mode (first frame)**

```matlab
bmode = squeeze(bf_seq(:,:,1));
bmode = abs(bmode);
bmode = bmode / max(bmode, [], "all");
bmode_db = 20*log10(bmode + eps);

figure;
imagesc(x, z, bmode_db, [-50, 0]);
axis image; colormap(gray);
xlabel('Width [mm]');
ylabel('Depth [mm]');
title('B-mode (frame 1)');
```

### **SVD clutter filtering + PDI**

The script reshapes bf_seq into a Casorati matrix, applies a mid-rank SVD filter, then computes Power Doppler:

```matlab
casorati = reshape(bf_seq, [], frames_used);    % [nz*nx x nt]
filtered_casorati = svd_clutter_filter(casorati, frames_used);
bf_filtered = reshape(filtered_casorati, length(z), length(x), frames_used);

pdi = mean(abs(bf_filtered).^2, 3);
pdi = pdi / max(pdi, [], "all");
pdi_db = 20*log10(pdi + eps);

figure;
imagesc(x, z, pdi_db, [-45, 0]);
axis image; colormap hot;
xlabel('Width [mm]');
ylabel('Depth [mm]');
title('Power Doppler (SVD filtered)');
```

svd_clutter_filter is intentionally simple and empirical: it zeroes out low-rank tissue components and very high-rank noise, and keeps the mid-rank part for blood flow. If you change frames_used, remember to update the truncation ranges inside that function.

------

## **Notes**

- This code is meant as a **principle-verification demo**, not a full engine.
- Everything important is in one main.m, and only a few functions are treated as “black boxes”:
  - dataLoader (I/O)
  - calcTof (delay table)
  - das / das_mex (beamforming core)
  - bandfilter (cosine band-pass)
  - svd_clutter_filter (mid-rank SVD mask)
