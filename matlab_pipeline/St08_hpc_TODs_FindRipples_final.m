% Ripple detection
% LowPasscutoff = 40;
Fs = 2048;
ElConds = {St05_hpc_EEG.setname};
ripple_band=[70 180]; % in Hz
LPcutoff=round(mean(ripple_band)/pi);

LowPassFilt = designfilt('lowpassfir','PassbandFrequency',LPcutoff, ...
    'StopbandFrequency',LPcutoff+10,'PassbandRipple',0.001, ...
    'StopbandAttenuation',60,'DesignMethod','kaiserwin','SampleRate',Fs);% (FIR kaiserwin lowpass filter)

ripple_threshold = [2 4]; % ripple detection thresholds (in std from the mean)

St08_hpc_Ripples= struct;

for SET =1:length(St05_hpc_EEG)
    for ChCtr = 1:size(St07_hpc_RBP_EEG(SET).data,1)
        fprintf('\n working on electrode: %2d and contact number: %2d\n',SET,ChCtr)

        Temp_RawSignal = St05_hpc_EEG(SET).data(ChCtr,:);

        tempR_BP       = double(St07_hpc_RBP_EEG(SET).data(ChCtr,:)); % one Channel

        AbsSignal       = double(abs(hilbert(tempR_BP)));
        SqauredSignal   = AbsSignal.^2;

        ClippingSignal        = double(abs(hilbert(tempR_BP)));
        [RobustAvg,RobustSTD] = robustMean(ClippingSignal,2,ripple_threshold(2));
        TopLim = RobustAvg + ripple_threshold(2)*RobustSTD;

        ClippingSignal(ClippingSignal>TopLim)= TopLim;
        ClippedPower  = ClippingSignal.^2;
        ClippingStats = [RobustAvg,RobustSTD];

        LowPassed_Power        = filtfilt(LowPassFilt,double(SqauredSignal));
        LowPassed_ClippedPower = filtfilt(LowPassFilt,double(ClippedPower));

        Avg_LPpower = nanmean(LowPassed_ClippedPower);
        STD_LPpower = nanstd(LowPassed_ClippedPower,[],2);
        LP_ClippingStats = [Avg_LPpower,STD_LPpower];

        Normalized_Power = (LowPassed_Power - Avg_LPpower)./STD_LPpower;

        St08_hpc_Ripples(SET).Raw_Signal(ChCtr,:)= Temp_RawSignal;
        St08_hpc_Ripples(SET).Raw_BP(ChCtr,:)   = tempR_BP;
        St08_hpc_Ripples(SET).Hilbert(ChCtr,:)           = AbsSignal;
        St08_hpc_Ripples(SET).Power(ChCtr,:)             = SqauredSignal;
        St08_hpc_Ripples(SET).LP_Power(ChCtr,:)          = LowPassed_Power;
        St08_hpc_Ripples(SET).LP_ClippedPower(ChCtr,:)   = LowPassed_ClippedPower;
        St08_hpc_Ripples(SET).NormalizedPower(ChCtr,:)   = Normalized_Power;
        St08_hpc_Ripples(SET).Stats(ChCtr,:) = [LP_ClippingStats,ClippingStats];
        St08_hpc_Ripples(SET).StatsStr = ['LPClippingMean_','LPClippingSTD_','RobustClippingMean_','RobustClippingSTD_'];
        St08_hpc_Ripples(SET).ElNames = ElConds{SET};
        St08_hpc_Ripples(SET).condition = St05_hpc_EEG(SET).condition;

    end
end
% each electrode has 3 segments, so saving the St07_Ripples based on
% electrodes or fields will reduce the whole size of it

%%
Fs = 2048;
MinPeakDistance = 0.03; % 1 sec
St08_CandidRipples = struct;

ElConds = {St05_hpc_EEG.setname};


for SET = 1:numel(St08_hpc_Ripples)
    for ChCtr = 1:size(St08_hpc_Ripples(SET).Raw_Signal,1)
        fprintf('\n working on electrode: %2d and contact number: %2d\n', SET, ChCtr);

        % Retrieve the normalized power and create a time axis
        Norm_power = St08_hpc_Ripples(SET).NormalizedPower(ChCtr,:);

        TimeAxis_sec     = (1:length(Norm_power)) / Fs;
        % ripple_threshold = [mean(Norm_power)+2*std(Norm_power) mean(Norm_power)+4*std(Norm_power)];


        % Find peaks according to specified conditions
        % [ripple_Peaks, ripple_locs_sec, ripple_widthes, ripple_proms] = findpeaks(Norm_power, TimeAxis_sec, ...
        %     'MinPeakDistance', MinPeakDistance, 'MinPeakHeight', ripple_threshold(2));

        [ripple_Peaks, ripple_locs_sec, ripple_widthes, ripple_proms] = findpeaks(Norm_power, TimeAxis_sec, ...
            'MinPeakDistance', MinPeakDistance, 'MinPeakHeight', 4);

        St08_CandidRipples(SET).Peaks{ChCtr} = ripple_Peaks;
        St08_CandidRipples(SET).Pos_sec{ChCtr} = ripple_locs_sec;
        St08_CandidRipples(SET).Width_sec{ChCtr} = ripple_widthes;
        St08_CandidRipples(SET).ElNames = ElConds{SET};
        St08_CandidRipples(SET).condition = St05_hpc_EEG(SET).condition;
        

    end
end

%%
figure;
Test11=  St08_hpc_Ripples(1).NormalizedPower(1,:);
ripple_threshold = [2,4];
duration = length(Test11) / Fs; % Duration of the signal in seconds
peaks_locs_sec = St08_CandidRipples(1).Pos_sec{1};
peak_values    = St08_CandidRipples(1).Peaks{1};
% Calculate the number of 1-second windows
num_windows = floor(duration);
hold on;
% Loop through each window and plot
for i = 0:num_windows-1
    % Define the sample indices for the 1-second window
    start_sample = i * Fs + 1;
    end_sample = (i + 1) * Fs;

    % Extract the segment of the signal for this window

    segment = Test11(start_sample:end_sample);

    % Create a time vector for this segment
    t = linspace(i, i+1, Fs);

    % Plot the segment
    plot(t, segment,"LineWidth",2,'Color','b');
    yline(ripple_threshold(1), 'r--', 'LineWidth', 2);
    yline(ripple_threshold(2), 'k--', 'LineWidth', 2);
    plot(peaks_locs_sec, peak_values, 'ko', 'MarkerFaceColor', 'g'); % Mark the peaks

    xlabel('Time (s)');
    ylabel('Amplitude');
    title(sprintf('Window %d: Time %.0f to %.0f seconds', i+1, i, i+1));

    % Set figure properties
    xlim([i i+1]);
    % ylim([min(normalized_power) max(normalized_power)]); % Adjust this as needed for better visualization

    % Pause to allow viewing of the plot, proceed on key press or mouse click
    pause; % Use `pause(T)` to automatically proceed after T seconds
end





