ElConds = {St05_hpc_EEG.setname};
Fs = St05_hpc_EEG(1).srate;
St10_hpc_Janca_IEDs = struct;

for SET = 1:numel(St05_hpc_EEG)
    for ChCtr = 1:size(St05_hpc_EEG(SET).data,1)
        fprintf('\n working on channel: %2d and contact number: %2d\n',SET,ChCtr)
        tempSignal  = St05_hpc_EEG(SET).data(ChCtr,:);
        [Out,Discharges,Decim,Env,Back,EnvPDF]= spike_detector_hilbert_v23(tempSignal',Fs,'-dec 0');
        St10_hpc_Janca_IEDs(SET).Output(ChCtr,:) =Out;
        St10_hpc_Janca_IEDs(SET).Discharges(ChCtr,:)=Discharges;
        St10_hpc_Janca_IEDs(SET).Decim(ChCtr,:) =Decim;
        St10_hpc_Janca_IEDs(SET).Envelope(ChCtr,:) =Env;
        St10_hpc_Janca_IEDs(SET).Background(ChCtr,:) =Back;
        St10_hpc_Janca_IEDs(SET).EnvPDF(ChCtr,:) =EnvPDF;
        St10_hpc_Janca_IEDs(SET).ElNames = ElConds{SET};
        St10_hpc_Janca_IEDs(SET).condition = St09d_denoisedRipplesOfCh(SET).condition;


    end
end
