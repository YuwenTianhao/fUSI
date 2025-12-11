function [idx, win] = calcTof(p, x, z)
% calcTof
% Computes integer TOF (nearest-sample index) and final aperture mask.
%
% Output:
%   idx : [nz x nx x n_ch x n_angles]  uint32, sampling index (1-based)
%   win : [nz x nx x n_ch x n_angles]  logical, final valid mask (dynamic aperture & valid range)
%
% Parameters:
%   p.c [mm/us], p.Sfreq [MHz], p.dx [mm], p.Rret [us]
%   p.angles [rad], p.nch, p.nsamples, p.fnum (or p.DF → fnum = 1/(2*DF))
%
% Usage:
%   val(win) = sig( idx(win) );        % sig = data0(:,ch,ang)
%   bf = sum(val,3) ./ (sum(win,3) + eps);   % normalize per pixel

    % ----- Dimensions -----
    nx = numel(x);
    nz = numel(z);
    n_ch = p.nch;
    n_angles = numel(p.angles);

    % ----- F-number -----
    if ~isfield(p,'fnum') || isempty(p.fnum)
        if isfield(p,'DF') && ~isempty(p.DF)
            p.fnum = 1 / (2 * double(p.DF));
        else
            p.fnum = 1.5;
        end
    end
    F = double(p.fnum);

    % ----- Constants & Grid -----
    inv_c = 1.0 / p.c;           % [us/mm]
    fs    = p.Sfreq;             % [MHz]
    x_e   = (0:n_ch-1) * p.dx;   % [1 x n_ch] element positions
    [X, Z] = meshgrid(x, z);     % pixel grid
    Z2 = Z.^2;
    a_mm = max(Z ./ (2*F), p.dx); % dynamic aperture radius, avoid 0 at shallow depth

    % ----- Preallocate (lightweight types) -----
    idx = zeros(nz, nx, n_ch, n_angles, 'uint32');
    win = false(nz, nx, n_ch, n_angles);   % final valid mask

    % ----- Main loop: angle → channel -----
    for ia = 1:n_angles
        th   = p.angles(ia);
        ct   = cos(th);
        st_a = abs(sin(th));

        % Flip X when theta < 0
        if th >= 0
            Xf = X;
        else
            Xf = fliplr(X);
        end

        % TX delay [us]
        t_tx = (Z.*ct + Xf.*st_a) * inv_c;

        for ch = 1:n_ch
            Xc = X - x_e(ch);                 % relative lateral distance
            t_rx = sqrt(Xc.^2 + Z2) * inv_c;  % RX delay [us]

            % Convert to nearest-sample index
            t_samp = (t_tx + t_rx - p.Rret) * fs;
            idx_d  = round(t_samp);

            % Valid range (nearest)
            valid = (idx_d >= 1) & (idx_d <= p.nsamples);

            % Dynamic aperture mask
            in_ap = (abs(Xc) <= a_mm);

            % Final mask
            m = valid & in_ap;

            % Write outputs
            idx_d(~m) = 1;                   % dummy index for invalid points
            idx(:,:,ch,ia) = uint32(idx_d);
            win(:,:,ch,ia) = m;
        end
    end
end
