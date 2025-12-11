function bf = das(dataA, idx, win)
% DAS
% Input:
%   dataA: [nsamp x nch x nang] single complex (analytic signal)
%   idx  : [nz x nx x nch x nang] uint32 (sampling indices)
%   win  : [nz x nx x nch x nang] logical (final mask: aperture & valid)
% Output:
%   bf   : [nz x nx x nang] complex (coherent sum per angle)
%
% Notes:
% - Nearest-neighbor sampling (integer idx)
% - No apodization, no Hilbert inside
% - Brightness normalized by sum(win,3)

    [nz, nx, nch, nang] = size(idx);
    bf = complex(zeros(nz, nx, nang, 'single'));

    for ia = 1:nang
        acc = complex(zeros(nz, nx, 'single'));
        
        for jc = 1:nch
            sig = dataA(:, jc, ia);         % one channel RF (analytic)
            m   = win(:,:,jc,ia);           % valid mask
            if ~any(m, 'all'), continue; end

            il = double(idx(:,:,jc,ia));    % sampling index map

            % Sample RF using integer indices
            sampled = zeros(nz, nx, 'single');
            sampled(m) = sig(il(m));

            % Accumulate
            acc = acc + sampled;
        end

        % Brightness normalization (count = sum of masks)
        cnt = sum(win(:,:,:,ia), 3);
        bf(:,:,ia) = acc ./ (cnt + eps('single'));
    end
    bf = sum(bf,3);
end