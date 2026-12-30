hicutoff = 250;
locutoff = 1;
Fs = 2048;

for SET = 1:numel(St02_EEG)
    % First : High-pass filtering
    [St02_EEG_High, ~, b_HP] = pop_eegfiltnew(St02_EEG(SET), 'locutoff', locutoff, ...
                                              'minphase', 0, 'usefftfilt', 0);  
    % Second stage: Low-pass filtering on the result of the first stage
    [St03_EEG(SET), ~, b_LP] = pop_eegfiltnew(St02_EEG_High, 'hicutoff', hicutoff, ...
                                              'minphase', 0, 'usefftfilt', 0);  
end
%%
Ctr = 7; 
[output] =eegplot(St03_EEG(Ctr).data,'color','on','srate',St03_EEG(Ctr).srate,'winlength',10,... 
       'limits',[St03_EEG(Ctr).times(1) St03_EEG(Ctr).times(end)]);
