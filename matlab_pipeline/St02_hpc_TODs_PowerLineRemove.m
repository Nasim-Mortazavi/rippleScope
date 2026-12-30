% St02
% Base powerline frequency
LineFreq = 60;
Fs = 2048;
PowLineDeviation = 0.5;
for elCtr =1:length(EEG)
    hCtr = 0;
    while ((hCtr*LineFreq+hCtr*PowLineDeviation) < Fs*0.48)
        hCtr = hCtr+1;
        Dev = hCtr^0.5;
        LowFreq  = floor((hCtr)*(LineFreq)-(Dev*PowLineDeviation));
        HighFreq = ceil((hCtr)*(LineFreq)+(Dev*PowLineDeviation));
        EEG(elCtr) = pop_eegfiltnew(EEG(elCtr), 'locutoff', LowFreq, 'hicutoff', HighFreq, 'revfilt', 1, 'plotfreqz', 0);
    end
end
Ctr = 1; 
[KOOFT] =eegplot(EEG(Ctr).data,'color','on','srate',EEG(Ctr).srate,'winlength',10,... 
       'limits',[EEG(Ctr).times(1) EEG(Ctr).times(end)]);

%
% 
% matlab% Before/after comparison
% [psd_pre, freqs] = pwelch(data_pre, [], [], [], Fs);
% [psd_post, freqs] = pwelch(data_post, [], [], [], Fs);
% 
% % Quantify reduction at line frequencies
% line_freqs = 60:60:floor(Fs/2.1);
% reduction_dB = 10*log10(psd_pre(line_freq_indices)) - 10*log10(psd_post(line_freq_indices));

%
% function OutWave = MLD_PowerLineFilter(InpWave,Fs,PowLineFreq,PowLineDeviation)
%
% LineFilter = struct;
% hCtr = 0;
% while ((hCtr*PowLineFreq+hCtr*PowLineDeviation) < Fs*0.48)
%     hCtr = hCtr+1;
%     Dev = hCtr^0.5;
%     LowFreq(hCtr)  = floor((hCtr)*(PowLineFreq)-(Dev*PowLineDeviation));
%     HighFreq(hCtr) = ceil((hCtr)*(PowLineFreq)+(Dev*PowLineDeviation));
%
%     LineFilter(hCtr).Filter = designfilt('bandstopiir','FilterOrder',4, ...
%         'HalfPowerFrequency1',LowFreq(hCtr),'HalfPowerFrequency2',HighFreq(hCtr), ...
%         'DesignMethod','butter','SampleRate',Fs);
% end
% FiltDegree = hCtr;
%
% TurnBackToSingle = false;
% if isa(InpWave,'single')
%     TurnBackToSingle = true;
%     InpWave = double(InpWave);
% end
%
% for hCtr = 1:FiltDegree
%     hCtr
%     InpWave = filtfilt(LineFilter(hCtr).Filter,InpWave);
% end
% OutWave = InpWave;
% if TurnBackToSingle == true
%     OutWave = single(OutWave);
% end
%
% end

