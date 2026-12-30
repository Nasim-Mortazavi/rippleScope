function run_pipeline_subject(SUB)
%% ========================================================================
%  SWR cleaning -> QC -> segmentation, one subject, all steps, with logging.
%  Updated July-2026 pipeline (steps kept faithful to the source scripts).
%
%   Step 1  St06   noise-interval finding  (broadband, +/-5 robust sigma)
%   Step 2  St09b  reject ripple if peak inside a noise interval
%   Step 3  St09d  reject ripple coincident (<=10 ms) with reference contact
%   Step 4  St11   reject ripple within 50 ms of an IED
%   Step 5  St09c  keep only 20-200 ms ripples (NormalizedPower walk < 2) = FINAL cleaned set
%   (Step 6 cycle/oscillatory QC REMOVED 2026-07-12 - redundant with the fixed 20 ms floor,
%    fooled by filter ringing; oscillation-validity now done in the GUI curation.)
%   (Step 7 segmentation is a separate script: run_step7_split.m, run after this pipeline.
%    It reads the step5 file saved here.)
%
%  Outputs (subjectAnalysis\<OUTDIR_NAME>\):
%     steps\step{1..5}_*_<SUB>.mat        each step's output (step5 = final cleaned set)
%     rejection_ratio_<SUB>.csv           per step x electrode x channel funnel
%     rejection_summary_<SUB>.png/.csv    % rejected per step + surviving funnel
%     figures\step{1..5}_example.png      one illustrative figure per step
%     run_log_<SUB>.txt                   full console log (diary)
%  ========================================================================

%% ---- PER-SUBJECT CONFIG (Fs + electrodes to exclude) -------------------
if nargin<1 || isempty(SUB); SUB = 'Sub01'; end
switch SUB
    % EDIT: one line per participant, in the form below.
    %   Fs          sampling rate of the recording (Hz)
    %   EXCLUDE_EL  electrodes left out of the counts, e.g. {'LAHc'}; {} = none
    %   SESSION     session subfolder, '' = none
    case 'Sub01'; Fs = 2048; EXCLUDE_EL = {};       SESSION = '';
    case 'Sub02'; Fs = 2000; EXCLUDE_EL = {};       SESSION = 'Session_01';
    %
    %
    %
    %
    %
    %
    %
    otherwise;    error('run_pipeline_subject: no config for %s (add one).', SUB);
end
REF_CONTACT = [];         % []=auto (10->9->highest); set an integer to force
rawSigmaK    = 5;         % Step1 +/- k*robust sigma
DisThreshold = 0.01;      % Step3 +/-10 ms cross-channel
IEDthreshold = 0.05;      % Step4 +/-50 ms IED
powThr       = 2;         % Step5 NormalizedPower threshold
durMin       = 0.02;      % Step5 lower bound = 20 ms (Norman standard; fixed a-priori, NOT tuned)
durMax       = 0.200;     % Step5 upper bound = 200 ms (Norman standard; fixed a-priori, NOT tuned)
DROP_TOP     = 0;         % 2026-07-09: keep ALL contacts (no exclusion yet); non-hippocampal/reference excluded downstream via in_hippocampus. (was 2: dropped top-N e.g. 9&10)
% Step6 cycle QC REMOVED 2026-07-12 (minCycles/minCross deleted) - see Step 6 note below.
% Step7 segmentation windows (win_short/win_long) now live in run_step7_split.m

ROOT   = 'path/to/your/data';   % EDIT: folder that holds Analysis_old and Analysis_current
CODE   = fileparts(mfilename('fullpath'));            % this folder; put robustMean.m here (see README)
% 2026-07-12 folder reshuffle + QC re-run:
%   INPUTS  read from Analysis_old\subjectAnalysis\<SUB>   (St05/St08/St10/rippleinputs live here)
%   OUTPUTS written to Analysis_current\<SUB>\QC_outputs_2026_07_12
SUBDIR = fullfile(ROOT,'Analysis_old','subjectAnalysis',SUB,SESSION);
OUTDIR = fullfile(ROOT,'Analysis_current',SUB,'QC_outputs_2026_07_12');
STEPD  = fullfile(OUTDIR,'steps');
FIGD   = fullfile(OUTDIR,'figures');
addpath(CODE);                                        % robustMean.m
% 2026-07-09 reorg: this file lives in scripts/; the best-effort end-of-run
% helpers (plot_rejection_by_channel, run_IRI_subject) live in the sibling
% qc_inspection/ folder. Add it to the path so those calls still resolve.
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'qc_inspection'));
for d = {OUTDIR,STEPD,FIGD}; if ~exist(d{1},'dir'); mkdir(d{1}); end; end

diary(fullfile(OUTDIR,sprintf('run_log_%s.txt',SUB)));
fprintf('==================================================================\n');
fprintf(' PIPELINE RUN  |  %s  |  Fs=%d Hz\n', SUB, Fs);
fprintf(' Output: %s\n', OUTDIR);
fprintf('==================================================================\n');

status = strings(0,1);   % human log of step confirmations / problems
rej    = init_rej();     % rejection-ratio accumulator

%% ---- LOAD INPUTS (memory-conscious: extract then clear) ----------------
%  Sets are matched across files by (electrode|condition), NOT by raw index, so
%  an auxiliary file with a different order or extra sets (e.g. SegBL appended
%  only to rippleinputs) can never silently mislabel ripples. St05 gives the
%  authoritative electrode+condition per set; CandidRipples is co-generated from
%  St05 in the same order (cross-checked via ElNames below).
fprintf('\n[LOAD] inputs from %s\n', SUBDIR);
t=tic;
S = load(resolve_input(SUBDIR, {'St08_hpc_CandidRipples.mat','*andidRipples.mat'}, 'CandidRipples'));
CR = getfield_first(S,{'St08_CandidRipples'}); clear S
nSET = numel(CR);
fprintf('  CandidRipples: %d SETs\n', nSET);

S = load(resolve_input(SUBDIR, {'St05_hpc_EEG.mat','St05_EEG.mat','St05*EEG*.mat'}, 'St05 EEG'));
EEGs = getfield_first(S,{'St05_hpc_EEG'}); clear S
assert(numel(EEGs)>=nSET, 'St05 has %d SETs < %d CandidRipples SETs', numel(EEGs), nSET);
EEG = cell(1,nSET);
for s=1:nSET
    if isfield(CR,'ElNames') && ~isempty(CR(s).ElNames) && ...
       ~strcmpi(strtrim(CR(s).ElNames), strtrim(EEGs(s).setname))
        warning('%s SET %d: CandidRipples ElNames (%s) ~= St05 setname (%s) - check ordering', ...
                SUB, s, strtrim(CR(s).ElNames), strtrim(EEGs(s).setname));
    end
    EEG{s} = double(EEGs(s).data);                     % broadband ch x samples
    CR(s).condition = strtrim(EEGs(s).condition);      % authoritative labels from St05
    CR(s).ElNames   = strtrim(EEGs(s).setname);
end
clear EEGs
fprintf('  St05 broadband loaded; condition/ElNames sourced from St05\n');

% per-set match key + derived flags (now that CR carries authoritative labels)
setKey = cell(1,nSET);
for s=1:nSET; setKey{s} = lower([CR(s).ElNames '|' CR(s).condition]); end
nChSet = arrayfun(@(x)numel(x.Pos_sec), CR);           % channels per SET
elExcl = arrayfun(@(x)any(strcmpi(x.ElNames, EXCLUDE_EL)), CR);  % SET on an excluded electrode?
fprintf('  Excluding top-%d contact(s) per electrode from output (noise/reference)\n', DROP_TOP);
if ~isempty(EXCLUDE_EL); fprintf('  Excluding electrode(s) entirely: %s\n', strjoin(EXCLUDE_EL,', ')); end

S = load(resolve_input(SUBDIR, {'St08_hpc_rippleInputs.mat','St08_hpc_rippleinputs.mat','S08_hpc_rippleinputs.mat','*ripple*nput*.mat'}, 'rippleinputs'));
RI = getfield_first(S,{'St08_hpc_rippleInputs','St08_hpc_rippleinputs'}); clear S
riKey = build_keys(RI,'ElNames','condition');
NP = cell(1,nSET); BP = cell(1,nSET);
for s=1:nSET
    k = match_set(riKey, setKey{s}, s, numel(RI), 'rippleinputs', SUB);
    NP{s}=RI(k).NormalizedPower; BP{s}=RI(k).Raw_BP;
end
clear RI
fprintf('  rippleInputs -> NormalizedPower + Raw_BP (matched by electrode|condition)\n');

S = load(resolve_input(SUBDIR, {'St10_hpc_Janca_IEDs.mat','St10_hpc_Janca_ieds.mat','St10*Janca*.mat'}, 'St10 IEDs'));
IEDs = getfield_first(S,{'St10_hpc_Janca_IEDs'}); clear S
iedKey = build_keys(IEDs,'ElNames','condition');
IED = cell(1,nSET);                                     % IED peak times (sec) per SET, pooled over ch
for s=1:nSET
    k = match_set(iedKey, setKey{s}, s, numel(IEDs), 'St10', SUB);
    p=[];
    try
        for c=1:numel(IEDs(k).Output); p=[p; IEDs(k).Output(c).pos(:)]; end %#ok<AGROW>
    catch ME
        status(end+1)=sprintf('[Step4 input] SET %d IED parse issue: %s',s,ME.message); %#ok<AGROW>
    end
    IED{s}=p;
end
clear IEDs
fprintf('  St10 -> IED peak times pooled per SET  (loaded in %.0f s)\n', toc(t));
status(end+1) = "[LOAD] all four inputs loaded OK";

%% ======================================================================
%% STEP 1 - noise-interval finding (broadband, +/-5 robust sigma)
%% ======================================================================
fprintf('\n[STEP 1] noise-interval finding\n');
noiseIvl = cell(1,nSET);  lfpKeep=cell(1,nSET); thrKeep=cell(1,nSET);
try
    for s=1:nSET
        sig=EEG{s}; nCh=size(sig,1); noiseIvl{s}=cell(1,nCh); lfpKeep{s}=cell(1,nCh); thrKeep{s}=zeros(1,nCh);
        for c=1:nCh
            LFP = sig(c,:)-mean(sig(c,:));
            [~,rSig]=robustMean(LFP,2,4);
            over = abs(LFP) > rawSigmaK*rSig;
            noiseIvl{s}{c} = local_runs(over)/Fs;       % [start;stop] sec
            lfpKeep{s}{c}=LFP; thrKeep{s}(c)=rawSigmaK*rSig;
        end
    end
    save(fullfile(STEPD,sprintf('step1_noiseIntervals_%s.mat',SUB)),'noiseIvl','-v7.3');
    status(end+1)="[STEP 1] OK - noise intervals computed for all SETs";
    fprintf('  done, saved step1\n');
catch ME
    status(end+1)=sprintf('[STEP 1] FAIL: %s',ME.message); rethrow_log(ME,status,OUTDIR,SUB);
end

%% ======================================================================
%% STEP 2 - St09b : reject ripple whose peak is inside a noise interval
%% ======================================================================
fprintf('\n[STEP 2] noise-interval rejection\n');
S2 = blank_like(CR);
for s=1:nSET
    for c=1:numel(CR(s).Pos_sec)
        loc=CR(s).Pos_sec{c}(:); iv=noiseIvl{s}{c}; keep=true(size(loc));
        for k=1:size(iv,2); keep = keep & (loc<iv(1,k) | loc>iv(2,k)); end
        S2(s)=push(S2(s),c,CR(s),loc,keep);
        rej=add_rej(rej,'2_noise',s,CR(s).ElNames,c,numel(loc),sum(keep));
    end
end
save(fullfile(STEPD,sprintf('step2_St09b_noiseReject_%s.mat',SUB)),'S2','-v7.3');
status(end+1)="[STEP 2] OK - St09b noise rejection"; fprintf('  done, saved step2\n');

%% ======================================================================
%% STEP 3 - St09d : reject ripple coincident (<=10 ms) with reference contact
%% ======================================================================
fprintf('\n[STEP 3] cross-channel rejection\n');
S3 = blank_like(CR);
for s=1:nSET
    nCh=numel(S2(s).Pos_sec);
    if isempty(REF_CONTACT); refCh=pick_ref(nCh); else; refCh=min(REF_CONTACT,nCh); end
    for c=1:nCh
        loc=S2(s).Pos_sec{c}(:);
        if refCh~=c
            ref=S2(s).Pos_sec{refCh}(:);
            for i=1:numel(ref); loc(abs(loc-ref(i))<=DisThreshold)=NaN; end
        end
        keep=~isnan(loc);
        S3(s)=push(S3(s),c,S2(s),S2(s).Pos_sec{c}(:),keep);
        rej=add_rej(rej,'3_crosschan',s,CR(s).ElNames,c,numel(loc),sum(keep));
    end
    if s==1; fprintf('  reference contact = %d\n', refCh); end
end
status(end+1)=sprintf("[STEP 3] OK - St09d cross-channel (ref contact auto=%d)", pick_ref(numel(S2(1).Pos_sec)));
save(fullfile(STEPD,sprintf('step3_St09d_crossChannel_%s.mat',SUB)),'S3','-v7.3');
fprintf('  done, saved step3\n');

%% ======================================================================
%% STEP 4 - St11 : reject ripple within 50 ms of an IED
%% ======================================================================
fprintf('\n[STEP 4] IED exclusion\n');
S4 = blank_like(CR);
for s=1:nSET
    ied=IED{s};
    for c=1:numel(S3(s).Pos_sec)
        loc=S3(s).Pos_sec{c}(:); keep=true(size(loc));
        for i=1:numel(ied); keep = keep & (abs(loc-ied(i))>IEDthreshold); end
        S4(s)=push(S4(s),c,S3(s),loc,keep);
        rej=add_rej(rej,'4_IED',s,CR(s).ElNames,c,numel(loc),sum(keep));
    end
end
save(fullfile(STEPD,sprintf('step4_St11_IEDexclude_%s.mat',SUB)),'S4','-v7.3');
status(end+1)="[STEP 4] OK - St11 IED exclusion"; fprintf('  done, saved step4\n');

%% ======================================================================
%% STEP 5 - St09c : keep only 20-200 ms ripples (NormalizedPower walk < 2)
%%          also records per-ripple start/end samples for Step 6.
%% ======================================================================
fprintf('\n[STEP 5] duration filter (%.0f-%.0f ms)\n', durMin*1000, durMax*1000);
S5 = blank_like(CR);
for s=1:nSET
    for c=1:numel(S4(s).Pos_sec)
        loc=S4(s).Pos_sec{c}(:); P=NP{s}(c,:); above=P>powThr;
        beg=zeros(size(loc)); fin=zeros(size(loc));
        for r=1:numel(loc)
            li=min(max(round(loc(r)*Fs),1),numel(P));
            lb=find(~above(1:li),1,'last');    if isempty(lb); beg(r)=1;        else; beg(r)=lb+1;    end
            ee=find(~above(li:end),1,'first'); if isempty(ee); fin(r)=numel(P); else; fin(r)=li+ee-1; end
        end
        dur=(fin-beg)/Fs; keep = dur>durMin & dur<durMax;
        S5(s)=push(S5(s),c,S4(s),loc,keep);
        S5(s).Dur_sec{c}=dur(keep); S5(s).beg_smp{c}=beg(keep); S5(s).fin_smp{c}=fin(keep);
        rej=add_rej(rej,'5_duration',s,CR(s).ElNames,c,numel(loc),sum(keep));
    end
end
save(fullfile(STEPD,sprintf('step5_St09c_duration_%s.mat',SUB)),'S5','-v7.3');
status(end+1)="[STEP 5] OK - St09c duration filter"; fprintf('  done, saved step5\n');

%% ======================================================================
%% STEP 6 - REMOVED 2026-07-12 (cycle / oscillatory QC dropped by decision).
%%   Rationale: redundant with the fixed 20 ms duration floor (~2 cycles at
%%   ~90 Hz, so it would silently override the floor) and the zero-crossing
%%   count is fooled by filter ringing (an IED passes it). Oscillation-validity
%%   is now handled by the GUI curation (swr_gui_v11). Step 5 (S5,
%%   step5_St09c_duration_*.mat) is the FINAL cleaned ripple set that
%%   run_step7_split.m reads.
%% ======================================================================
status(end+1)="[STEP 6] REMOVED 2026-07-12 (cycle QC dropped); step5 is the final set";

%% ======================================================================
%% STEP 7 - segmentation : now handled by the standalone run_step7_split.m
%%   The old inline segmentation (flat cleanSWRs_seg -> step7_St13_cleanedSeg)
%%   was removed 2026-07-09. It is superseded by run_step7_split.m, which
%%   reads the step5 file saved above and emits the split props/waveSegs
%%   x main/AG outputs with NO channel exclusion (exclusion is applied
%%   downstream via channel_exclusion_decisions.xlsx). This pipeline now
%%   STOPS after Step 5; run run_step7_split(SUB) (or run_step7_split_all)
%%   afterwards to produce the Step-7 segments.
%% ======================================================================
status(end+1)="[STEP 7] skipped in pipeline - run run_step7_split(SUB) separately";

%% ======================================================================
%% REJECTION RATIO FILE + SUMMARY PLOT
%% ======================================================================
fprintf('\n[REJECTION] writing ratio file + summary plot\n');
T = rej2table(rej);
T.valid = false(height(T),1);
for i=1:height(T)
    T.valid(i) = (T.channel(i) <= nChSet(T.SET(i))-DROP_TOP) && ~elExcl(T.SET(i));
end
writetable(T, fullfile(OUTDIR,sprintf('rejection_ratio_%s.csv',SUB)));
Tsum = rejection_summary(T(T.valid,:), CR, OUTDIR, SUB, DROP_TOP, EXCLUDE_EL);
writetable(Tsum, fullfile(OUTDIR,sprintf('rejection_summary_%s.csv',SUB)));
status(end+1)="[REJECTION] ratio CSV (with valid flag) + summary plot (valid channels) written";

% ---- final counts per condition x electrode x channel (valid channels) --
crows={};
for s=1:nSET
    if elExcl(s); continue; end
    nCh=numel(S5(s).Pos_sec);
    for c=1:max(nCh-DROP_TOP,0)
        crows(end+1,:)={string(strtrim(CR(s).condition)),string(strtrim(CR(s).ElNames)),c,numel(S5(s).Pos_sec{c})}; %#ok<SAGROW>
    end
end
Tc=sortrows(cell2table(crows,'VariableNames',{'condition','ElNames','channel','n_ripples'}),{'condition','ElNames','channel'});
writetable(Tc, fullfile(OUTDIR,sprintf('ripple_counts_by_cond_elec_chan_%s.csv',SUB)));
fprintf('  counts per condition:\n'); disp(groupsummary(Tc,'condition','sum','n_ripples'));
status(end+1)="[COUNTS] per condition x electrode x channel (valid) written";

%% ======================================================================
%% EXAMPLE FIGURES (one per step) - best-effort, never fatal
%% ======================================================================
fprintf('\n[FIGURES] step examples\n');
try
    make_examples(EEG,CR,noiseIvl,lfpKeep,thrKeep,S2,S3,S4,S5,BP,Fs,DisThreshold,FIGD,SUB);
    status(end+1)="[FIGURES] example figures written";
catch ME
    status(end+1)=sprintf("[FIGURES] non-fatal: %s",ME.message);
    fprintf('  figures skipped: %s\n', ME.message);
end

%% ---- FINAL STATUS LOG ---------------------------------------------------
fprintf('\n==================== RUN SUMMARY (%s) ====================\n',SUB);
for i=1:numel(status); fprintf('  %s\n', status(i)); end
fprintf('=========================================================\n');
writelines(status, fullfile(OUTDIR,sprintf('status_%s.txt',SUB)));
fprintf('\nAll outputs in: %s\n', OUTDIR);

%% ---- per-electrode rejection figures (funnel + bars, SegEG/SegBL) ------
try
    plot_rejection_by_channel(SUB);
catch ME
    fprintf('[rejection figs] non-fatal (run plot_rejection_by_channel(''%s'')): %s\n', SUB, ME.message);
end

%% ---- IRI (always run; separate segment + own output folder) ------------
fprintf('\n[IRI] running IRI analysis segment...\n');
try
    run_IRI_subject(SUB);
catch ME
    fprintf('[IRI] failed (run run_IRI_subject(''%s'') manually): %s\n', SUB, ME.message);
end
diary off
end

%% ======================================================================
%%  LOCAL FUNCTIONS
%% ======================================================================
function v = getfield_first(S, names)
    fn=fieldnames(S);
    for i=1:numel(names); if any(strcmp(fn,names{i})); v=S.(names{i}); return; end; end
    v=S.(fn{1});   % fallback: first variable
end

function fp = resolve_input(SUBDIR, patterns, label)
% Locate an input .mat by trying candidate names/globs in order (tolerates
% St05_EEG vs St05_hpc_EEG, S08 vs St08, candid vs Candid, ieds vs IEDs).
% Non-recursive dir() so subfolders like arxiv/ are ignored.
    for i=1:numel(patterns)
        d = dir(fullfile(SUBDIR, patterns{i}));
        d = d(~[d.isdir]);
        if ~isempty(d); fp = fullfile(d(1).folder, d(1).name); return; end
    end
    error('Could not find %s in %s (tried: %s)', label, SUBDIR, strjoin(patterns, ', '));
end

function keys = build_keys(A, elF, condF)
% Per-set key "electrode|condition" (lower-case) if BOTH label fields exist and
% are populated for every set; otherwise {} to signal "unlabeled -> use index".
    keys = {};
    if isempty(A) || ~isfield(A,elF) || ~isfield(A,condF); return; end
    n=numel(A); k=cell(1,n);
    for i=1:n
        e=A(i).(elF); c=A(i).(condF);
        if isempty(e)||isempty(c); return; end          % incomplete labels -> index fallback
        k{i}=lower([strtrim(e) '|' strtrim(c)]);
    end
    keys=k;
end

function k = match_set(keys, want, s, n, name, SUB)
% Index of the set in an auxiliary file whose (electrode|condition)=want.
% Falls back to positional index s for unlabeled files (index alignment).
    if isempty(keys)
        assert(s<=n, '%s: %s has %d sets < set index %d', SUB, name, n, s);
        k=s; return
    end
    hit = find(strcmp(keys, want));
    if isempty(hit)
        warning('%s: no %s set matches "%s"; falling back to index %d', SUB, name, want, s);
        k=min(s,n);
    else
        if numel(hit)>1
            warning('%s: %d %s sets match "%s"; using the first', SUB, numel(hit), name, want);
        end
        k=hit(1);
    end
end

function iv = local_runs(mask)
    e=diff([false, mask(:).', false]); s=find(e==1); f=find(e==-1)-1; iv=[s;f];
end

function r=pick_ref(nCh)
    if nCh>=10; r=10; elseif nCh>=9; r=9; else; r=nCh; end
end

function S = blank_like(CR)
    n=numel(CR); S=struct('Peaks',{},'Pos_sec',{},'Width_sec',{},'Dur_sec',{},'beg_smp',{},'fin_smp',{});
    for i=1:n
        S(i).Peaks=cell(1,numel(CR(i).Pos_sec)); S(i).Pos_sec=cell(1,numel(CR(i).Pos_sec));
        S(i).Width_sec=cell(1,numel(CR(i).Pos_sec)); S(i).Dur_sec=cell(1,numel(CR(i).Pos_sec));
        S(i).beg_smp=cell(1,numel(CR(i).Pos_sec)); S(i).fin_smp=cell(1,numel(CR(i).Pos_sec));
    end
end

function d = push(d, c, src, loc, keep)
% copy Peaks/Pos_sec/Width_sec for channel c, keeping 'keep' entries of loc order
    d.Pos_sec{c}=loc(keep);
    if isfield(src,'Peaks') && numel(src.Peaks)>=c && ~isempty(src.Peaks{c})
        pk=src.Peaks{c}(:); d.Peaks{c}=pk(keep(1:numel(pk)));
    end
    if isfield(src,'Width_sec') && numel(src.Width_sec)>=c && ~isempty(src.Width_sec{c})
        w=src.Width_sec{c}(:); d.Width_sec{c}=w(keep(1:numel(w)));
    end
end

function rej = init_rej()
    rej=struct('step',{},'SET',{},'ElNames',{},'ch',{},'n_in',{},'n_rej',{},'n_out',{});
end
function rej = add_rej(rej,step,SET,El,ch,n_in,n_out)
    i=numel(rej)+1; rej(i).step=step; rej(i).SET=SET; rej(i).ElNames=El; rej(i).ch=ch;
    rej(i).n_in=n_in; rej(i).n_rej=n_in-n_out; rej(i).n_out=n_out;
end
function T = rej2table(rej)
    T=table(string({rej.step}'), [rej.SET]', string({rej.ElNames}'), [rej.ch]', ...
            [rej.n_in]', [rej.n_rej]', [rej.n_out]', ...
            'VariableNames',{'step','SET','ElNames','channel','n_in','n_rejected','n_out'});
    T.rejected_ratio = T.n_rejected ./ max(T.n_in,1);
end

function Tsum = rejection_summary(T, CR, OUTDIR, SUB, DROP_TOP, EXCLUDE_EL)
    steps=unique(T.step,'stable');
    n_in=zeros(numel(steps),1); n_rej=n_in; n_out=n_in;
    for i=1:numel(steps)
        m=T.step==steps(i); n_in(i)=sum(T.n_in(m)); n_rej(i)=sum(T.n_rejected(m)); n_out(i)=sum(T.n_out(m));
    end
    pct = 100*n_rej./max(n_in,1);
    Tsum=table(steps,n_in,n_rej,n_out,pct,'VariableNames',{'step','n_in','n_rejected','n_out','pct_rejected'});
    f=figure('Visible','off','Color','w','Position',[100 100 900 400]);
    subplot(1,2,1); bar(pct); set(gca,'XTick',1:numel(steps),'XTickLabel',steps,'XTickLabelRotation',30);
      ylabel('% rejected'); title(sprintf('%s - %% rejected per step (valid ch)',SUB)); grid on
    subplot(1,2,2);
      cand=0; for s=1:numel(CR); if any(strcmpi(strtrim(CR(s).ElNames),EXCLUDE_EL)); continue; end; nc=numel(CR(s).Pos_sec); for c=1:max(nc-DROP_TOP,0); cand=cand+numel(CR(s).Pos_sec{c}); end; end
      funnel=[cand; n_out];
      plot(0:numel(steps), funnel,'-o','LineWidth',1.5,'MarkerFaceColor','b');
      set(gca,'XTick',0:numel(steps),'XTickLabel',[{'candid'}; cellstr(steps)],'XTickLabelRotation',30);
      ylabel('surviving ripples'); title('surviving-ripple funnel'); grid on
    exportgraphics(f,fullfile(OUTDIR,sprintf('rejection_summary_%s.png',SUB)),'Resolution',150); close(f);
end

function rethrow_log(ME,status,OUTDIR,SUB)
    writelines([status(:); string(ME.getReport)], fullfile(OUTDIR,sprintf('status_%s.txt',SUB)));
    diary off; rethrow(ME);
end

function make_examples(EEG,CR,noiseIvl,lfp,thr,S2,S3,S4,S5,BP,Fs,Dcross,FIGD,SUB) %#ok<INUSL>
% Minimal, robust one-figure-per-step illustrations.
    % Step1: first noise interval
    [s,c]=first_nonempty(noiseIvl);
    if ~isempty(s)
        L=lfp{s}{c}; t=(0:numel(L)-1)/Fs; iv=noiseIvl{s}{c}(:,1); m=t>=iv(1)-0.5&t<=iv(2)+0.5;
        f=figure('Visible','off','Color','w'); hold on
        yb=max(abs(L(m)))+eps;
        patch([iv(1) iv(2) iv(2) iv(1)],[-1 -1 1 1]*yb,[1 .85 .85],'EdgeColor','none');
        plot(t(m),L(m),'b'); yline(thr{s}(c),'r--'); yline(-thr{s}(c),'r--');
        xlim([iv(1)-0.5 iv(2)+0.5]); xlabel('s'); ylabel('demeaned LFP');
        title(sprintf('%s Step1 St06 noise (SET %d ch %d)',SUB,s,c));
        exportgraphics(f,fullfile(FIGD,'step1_St06_noise.png'),'Resolution',150); close(f);
    end
    % Step5: a kept ripple's BP segment (final cleaned set)
    for s=1:numel(S5)
        done=false;
        for c=1:numel(S5(s).Pos_sec)
            if ~isempty(S5(s).Pos_sec{c})
                pk=S5(s).Pos_sec{c}(1); rb=BP{s}(c,:); ci=round(pk*Fs);
                a=max(1,ci-round(0.075*Fs)); b=min(numel(rb),ci+round(0.075*Fs));
                seg=rb(a:b); tt=((a:b)-ci)/Fs*1000;
                f=figure('Visible','off','Color','w'); plot(tt,seg,'b'); hold on; yline(0,'k:');
                title(sprintf('%s Step5 kept ripple (final) SET %d ch %d',SUB,s,c));
                xlabel('ms from peak'); ylabel('ripple-band');
                exportgraphics(f,fullfile(FIGD,'step5_kept.png'),'Resolution',150); close(f);
                done=true; break
            end
        end
        if done; break; end
    end
end

function [s,c]=first_nonempty(C)
    s=[]; c=[];
    for i=1:numel(C); for j=1:numel(C{i}); if ~isempty(C{i}{j}); s=i; c=j; return; end; end; end
end
