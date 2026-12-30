% Exports the RippleScope envelope low-pass (St08_hpc_TODs_FindRipples_final.m lines 5-10)
% for the two sampling rates in the data, at full double precision, for ripplescope_detector.py.
% Run in MATLAB from this folder. Written 2026-12-12.
for Fs = [2048 2000]
    ripple_band = [70 180];                       % St08:5
    LPcutoff = round(mean(ripple_band)/pi);       % St08:6  -> 40 Hz
    LowPassFilt = designfilt('lowpassfir','PassbandFrequency',LPcutoff, ...
        'StopbandFrequency',LPcutoff+10,'PassbandRipple',0.001, ...
        'StopbandAttenuation',60,'DesignMethod','kaiserwin','SampleRate',Fs);   % St08:8-10
    b = LowPassFilt.Coefficients;
    fid = fopen(sprintf('lowpass_coefficients_fs%d.txt', Fs), 'w');
    fprintf(fid, '%.17g\n', b);
    fclose(fid);
    fprintf('Fs %d: %d taps, sum %.15f, MATLAB %s\n', Fs, numel(b), sum(b), version);
end
