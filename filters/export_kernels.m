% Exports the St02 (line-noise band-stops) and St03 (1 Hz high-pass, 250 Hz low-pass) FIR kernels exactly as
% EEGLAB pop_eegfiltnew designs them with the arguments of the pipeline, for fs 2048 and 2000. 2026-12-12.
addpath('path/to/eeglab'); eeglab('nogui');      % EDIT: your EEGLAB folder
for Fs = [2048 2000]
    EEG = eeg_emptyset; EEG.data = single(randn(1, 40000)); EEG.srate = Fs; EEG.nbchan = 1; EEG.pnts = 40000; EEG.trials = 1;
    EEG.xmin = 0; EEG.xmax = (EEG.pnts-1)/Fs; EEG = eeg_checkset(EEG);
    hCtr = 0; n = 0;
    while ((hCtr*60 + hCtr*0.5) < Fs*0.48)          % St02:8, with this subject's Fs
        hCtr = hCtr + 1; Dev = hCtr^0.5;
        lo = floor(hCtr*60 - Dev*0.5); hi = ceil(hCtr*60 + Dev*0.5);
        [~, ~, b] = pop_eegfiltnew(EEG, 'locutoff', lo, 'hicutoff', hi, 'revfilt', 1, 'plotfreqz', 0);
        n = n + 1; fid = fopen(sprintf('kernels/st02_fs%d_h%02d.txt', Fs, hCtr), 'w'); fprintf(fid, '%.17g\n', b); fclose(fid);
    end
    [~, ~, bh] = pop_eegfiltnew(EEG, 'locutoff', 1, 'minphase', 0, 'usefftfilt', 0);
    [~, ~, bl] = pop_eegfiltnew(EEG, 'hicutoff', 250, 'minphase', 0, 'usefftfilt', 0);
    fid = fopen(sprintf('kernels/st03_hp_fs%d.txt', Fs), 'w'); fprintf(fid, '%.17g\n', bh); fclose(fid);
    fid = fopen(sprintf('kernels/st03_lp_fs%d.txt', Fs), 'w'); fprintf(fid, '%.17g\n', bl); fclose(fid);
    fprintf('RESULT Fs %d: %d St02 band-stops, HP %d taps, LP %d taps\n', Fs, n, numel(bh), numel(bl));
end
