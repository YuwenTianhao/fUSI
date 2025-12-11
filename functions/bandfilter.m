function out = bandfilter(RF, p, band_MHz, make_plot)
% BANDFILTER  Simple cosine band-pass on RF.
%   RF       : [nsamp x nch x nang], real
%   p.Sfreq  : sampling frequency in MHz
%   band_MHz : [f_low f_high] in MHz
%   make_plot: optional, true/false (default = false)
%
%   out.RF_filt : filtered RF, same size as RF
%   out.freq    : single-sided frequency axis [Hz]
%   out.H       : single-sided gain H(f)

    if nargin < 4
        make_plot = false;
    end

    fs = p.Sfreq * 1e6;      % [Hz]
    f1 = band_MHz(1) * 1e6;  % [Hz]
    f2 = band_MHz(2) * 1e6;  % [Hz]

    [nsamp, nch, nang] = size(RF);

    % FFT size & freq axis
    nfft  = 2^nextpow2(nsamp);
    nfreq = nfft/2 + 1;
    freq  = linspace(0, fs/2, nfreq);   % single-sided [Hz]

    % single-sided cosine mask
    Hpos  = build_cosine_mask(freq, f1, f2);

    % two-sided mask (for real time signal)
    Hfull = [Hpos, Hpos(end-1:-1:2)];

    % allocate output
    RF_filt = zeros(size(RF), 'like', RF);

    % line-wise filtering
    for ia = 1:nang
        for ch = 1:nch
            x = double(RF(:, ch, ia));
            x = x - mean(x);                 % remove DC
            X = fft(x, nfft, 1);
            Y = ifft(X .* Hfull.', nfft, 1, 'symmetric');
            RF_filt(:, ch, ia) = cast(Y(1:nsamp), class(RF));
        end
    end

    % optional plot of H(f)
    if make_plot
        figure;
        plot(freq * 1e-6, Hpos, 'LineWidth', 1.5);
        grid on;
        xlabel('Frequency (MHz)');
        ylabel('Gain');
        title(sprintf('Cosine band-pass: [%.1f, %.1f] MHz', band_MHz(1), band_MHz(2)));
        ylim([-0.05 1.05]);
    end

    out.RF_filt  = RF_filt;
    out.freq     = freq;
    out.H        = Hpos;
    out.band_MHz = band_MHz;
end

% -------- helper: raised-cosine band-pass mask --------
function H = build_cosine_mask(freq, f1, f2)
% freq : 1 x nfreq, [Hz], single-sided
% f1,f2: passband edges [Hz], f2 > f1

    assert(f2 > f1, 'Upper edge must be larger than lower edge.');

    inside_gain  = 1.0;
    outside_gain = 0.0;

    % transition width (you can adjust this one number)
    tw_MHz = 1.0;
    tw = tw_MHz * 1e6;   % [Hz]

    H = outside_gain * ones(size(freq));

    lo1 = max(0,    f1 - tw);
    lo2 = f1;
    hi1 = f2;
    hi2 = min(freq(end), f2 + tw);

    % rising edge: lo1 -> lo2
    m_up = (freq >= lo1) & (freq < lo2);
    if any(m_up)
        t = (freq(m_up) - lo1) / (lo2 - lo1);
        H(m_up) = outside_gain + (inside_gain - outside_gain) * 0.5 * (1 - cos(pi * t));
    end

    % flat band: lo2 -> hi1
    m_flat = (freq >= lo2) & (freq <= hi1);
    H(m_flat) = inside_gain;

    % falling edge: hi1 -> hi2
    m_dn = (freq > hi1) & (freq <= hi2);
    if any(m_dn)
        t = (freq(m_dn) - hi1) / (hi2 - hi1);
        H(m_dn) = outside_gain + (inside_gain - outside_gain) * 0.5 * (1 + cos(pi * t));
    end
end