ripple_band=[70 180]; % in Hz
wtype = 'kaiser';%'hamming';
warg = 5.653; % beta value, in case you choose Kaiser window
forder_BP= 1000; % in samples

for SET = 1:numel(St05_hpc_EEG)
    [St07_hpc_RBP_EEG(SET), ~,b] = pop_firws(St05_hpc_EEG(SET), 'fcutoff', ripple_band, 'ftype', 'bandpass', 'warg', warg, 'wtype', wtype,  'minphase', 0,'srate',St05_hpc_EEG(SET).srate,'forder', forder_BP);
end
%%
Ctr = 1; 
[KOOFT2] =eegplot(St07_hpc_RBP_EEG(Ctr).data,'color','on','srate',St07_hpc_RBP_EEG(Ctr).srate,'winlength',10,... 
       'limits',[St07_hpc_RBP_EEG(Ctr).times(1) St07_hpc_RBP_EEG(Ctr).times(end)]);