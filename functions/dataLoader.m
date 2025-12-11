function D = dataLoader(Path, probe)
% dataLoader
% Load one frame of RF data from a folder containing multiple .dat files.
%
% Output:
%   D: [nsamples x nch x nang] int16 (raw RF)
%
% Notes:
% - Files are assumed ordered by angle (after natural sort).
% - If a file has more rows than probe.nsamples, we keep the tail.
% - Minimal safety checks; semantics kept identical to your original.

    File = dir(fullfile(Path,'*.dat'));
    FileNames = sort_nat({File.name});
    m = numel(FileNames);

    D = zeros(probe.nsamples, probe.nch, m, 'int16');

    for i = 1:m
        fpath = fullfile(Path, FileNames{i});
        fid = fopen(fpath,'rb');
        if fid < 0, error('Cannot open: %s', fpath); end
        c = onCleanup(@() fclose(fid));          % ensure close on error

        [data, data_size] = fread(fid, inf, 'int16=>int16');
        nrows = data_size / probe.nch;           % expected integer
        if mod(data_size, probe.nch) ~= 0
            warning('File %s size not divisible by nch; truncating.', FileNames{i});
            nrows = floor(nrows);
            data = data(1:nrows*probe.nch);
        end

        USdata = reshape(data, probe.nch, nrows).';  % [nrows x nch]

        if probe.nsamples == nrows
            D(:,:,i) = USdata;
        elseif probe.nsamples < nrows
            D(:,:,i) = USdata(nrows - probe.nsamples + 1 : nrows, 1:probe.nch);
        else
            warning('Wrong Data Size in %s (nsamples > file rows).', FileNames{i});
        end
    end
end