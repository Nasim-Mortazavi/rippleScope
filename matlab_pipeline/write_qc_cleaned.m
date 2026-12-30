function write_qc_cleaned(SUB)
% ========================================================================
%  Clean-QC branch (Ch4) - a SELF-CONTAINED lineage, NOT a pipeline step.
%  Named cleanQC_st0X (never step06) so it does not look like it feeds the
%  old step7, which was built on step5 (un-QC'd, all conditions).
%
%    cleanQC_st01  QC-1  remove ripples whose OWN peak NormalizedPower > PK7 (=7 SD).
%    cleanQC_st02  QC-2  burst QC on top of st01: per-channel burst fraction is recorded
%                        (burst_pct_EG / burst_pct_BL) as a DIAGNOSTIC ONLY.
%                        DECISION 2026-07-16: NO burst-based exclusion. After QC-1 no
%                        hippocampal channel is left-collapsed (the review found
%                        the burstiest survivors are surface 9/10 contacts, already excluded
%                        by identity; sub-30-ripple baselines make burst% unstable anyway).
%                        `qc_exclude` is RETAINED as a field but is always false - reserved
%                        for manual/other exclusions, never set by burstiness.
%                        st02 is the FINAL cleaned RIPPLE set.
%    (later)  cleanQC_st03  cleanRipples/props   (segmentation, analog of old step7a)
%    (later)  cleanQC_st04  waveSegs             (waveforms,     analog of old step7b)
%             -> both generated FROM cleanQC_st02.
%
%  Conditions: SegEG (game) + SegBL (baseline) only. SegAG is DROPPED.
%  Cumulative (st02 builds on st01). Non-destructive: pipeline step5 untouched.
%  Output dir: Analysis_current\<SUB>\QC_cleaning_outputs_<DATE>\
%     cleanQC_st01_highpower_<SUB>.mat  -> S5qc, prov
%     cleanQC_st02_burst_<SUB>.mat      -> S5qc, meta, prov   (FINAL ripple set)
%  Each S5qc is self-labeled (.electrode + .condition per set).
% ========================================================================
if nargin<1||isempty(SUB); SUB='Sub01'; end
PK7=7; BURST=0.10; KEEP=["SegEG","SegBL"]; DATE='2026_07_15';
FIELDS={'Peaks','Pos_sec','Width_sec','Dur_sec','beg_smp','fin_smp'};

% Optional note that travels with the outputs of this participant (saved in prov).
BLNOTE='';








ROOT= 'path/to/your/data';   % EDIT: folder that holds Analysis_old and Analysis_current
STEPS=fullfile(ROOT,'Analysis_current',SUB,'QC_outputs_2026_07_12','steps');
INDIR=fullfile(ROOT,'Analysis_old','subjectAnalysis',SUB,qc_session_of(SUB));
OUTD =fullfile(ROOT,'Analysis_current',SUB,sprintf('QC_cleaning_outputs_%s',DATE));
if ~exist(OUTD,'dir'); mkdir(OUTD); end
INV='path/to/your/channel_inventory/';                % EDIT: folder with the two channel tables
srcFile=fullfile(STEPS,sprintf('step5_St09c_duration_%s.mat',SUB));

L=load(srcFile); S5=L.S5; clear L
d5=dir(fullfile(INDIR,'**','St05*EEG*.mat')); d5=d5(~contains({d5.folder},'outputs') & ~contains(lower({d5.folder}),'arxiv'));
L=load(fullfile(d5(1).folder,d5(1).name)); fn=fieldnames(L); EEGs=L.(fn{1}); clear L
MAP=readtable([INV 'SOZ_channel_inventory_2026-07-13.csv'],'TextType','string');
NOISY=readtable([INV 'noisy_channels_QC.xlsx'],'Sheet','noisy_channels','TextType','string');
subMAP=MAP(MAP.subject==string(SUB),:); subNOISY=NOISY(NOISY.subject==string(SUB),:);

nSET=min(numel(S5),numel(EEGs));
setEl =arrayfun(@(x)string(strtrim(x.setname)),EEGs(1:nSET));
setCond=arrayfun(@(x)string(strtrim(x.condition)),EEGs(1:nSET));
keepSet=find(ismember(setCond,KEEP));

% ================= cleanQC_st01 : QC-1 high-power removal =================
S5qc=struct('electrode',{},'condition',{},'Peaks',{},'Pos_sec',{},'Width_sec',{},'Dur_sec',{},'beg_smp',{},'fin_smp',{});
condStat=containers.Map('KeyType','char','ValueType','double'); tot_before=0; tot_after=0;
for idx=1:numel(keepSet)
    s=keepSet(idx); cnd=char(setCond(s));
    S5qc(idx).electrode=setEl(s); S5qc(idx).condition=setCond(s);
    for f=1:numel(FIELDS); S5qc(idx).(FIELDS{f})=S5(s).(FIELDS{f}); end
    for c=1:numel(S5(s).Pos_sec)
        pk=S5(s).Peaks{c}(:); n0=numel(S5(s).Pos_sec{c});
        if isempty(pk); keep=true(0,1); else; keep=pk<=PK7; end
        for f=1:numel(FIELDS)
            v=S5(s).(FIELDS{f}){c};
            if numel(v)>=numel(keep) && numel(v)>0; S5qc(idx).(FIELDS{f}){c}=v(keep); end
        end
        tot_before=tot_before+n0; tot_after=tot_after+sum(keep);
        if ~isKey(condStat,[cnd '_b']); condStat([cnd '_b'])=0; condStat([cnd '_a'])=0; end
        condStat([cnd '_b'])=condStat([cnd '_b'])+n0; condStat([cnd '_a'])=condStat([cnd '_a'])+sum(keep);
    end
end
prov=sprintf('cleanQC_st01 QC-1 peak<=%g SD | from %s | conditions %s (SegAG dropped) | %s%s', ...
    PK7,srcFile,strjoin(cellstr(KEEP),'+'),datestr(now,'yyyy-mm-dd'),BLNOTE); %#ok<TNOW1>
save(fullfile(OUTD,sprintf('cleanQC_st01_highpower_%s.mat',SUB)),'S5qc','prov','-v7.3');

% ================= cleanQC_st02 : QC-2 burst diagnostic (cumulative) =================
els=unique(setEl,'stable'); rows={};
for e=1:numel(els)
    el=char(els{e});
    qEG=find([S5qc.electrode]==string(el) & [S5qc.condition]=="SegEG",1);
    qBL=find([S5qc.electrode]==string(el) & [S5qc.condition]=="SegBL",1);
    if isempty(qEG) && isempty(qBL); continue; end
    hippc=double(subMAP.channel(subMAP.electrode==string(el)&subMAP.in_hippocampus=="yes"));
    nCh=0;
    if ~isempty(qEG); nCh=max(nCh,numel(S5qc(qEG).Pos_sec)); end
    if ~isempty(qBL); nCh=max(nCh,numel(S5qc(qBL).Pos_sec)); end
    for ct=1:nCh
        bfEG=bfrac(S5qc,qEG,ct,BURST); bfBL=bfrac(S5qc,qBL,ct,BURST);
        if ismember(ct,hippc); zone="hipp"; sf=string(subMAP.majority_subfield(subMAP.electrode==string(el)&subMAP.channel==ct));
        elseif ct==9||ct==10; zone="surf"; sf="surf"; else; zone="mid"; sf="mid"; end
        soz=false; mr=subMAP(subMAP.electrode==string(el)&subMAP.channel==ct,:); if height(mr)>=1; soz=mr.in_SOZ(1)=="yes"; end
        noi=height(subNOISY(subNOISY.electrode==string(el)&subNOISY.contact==ct,:))>=1;
        rows(end+1,:)={string(el),ct,zone,sf,soz,noi,bfEG,bfBL,false}; %#ok<AGROW>
    end
end
meta=cell2table(rows,'VariableNames',{'electrode','contact','zone','subfield','soz','noisy','burst_pct_EG','burst_pct_BL','qc_exclude'}); %#ok<NASGU>
prov=sprintf(['cleanQC_st02 QC-2 burst DIAGNOSTIC ONLY (IRI<%gms, EG+BL) on st01 | ' ...
    'DECISION 2026-07-16: NO burst-based exclusion (QC-1 already removes left-collapse; ' ...
    'burstiest survivors are surface 9/10, excluded by identity). qc_exclude retained but ' ...
    'always false, reserved for manual exclusions. | %s%s'], BURST*1000,datestr(now,'yyyy-mm-dd'),BLNOTE); %#ok<TNOW1>
save(fullfile(OUTD,sprintf('cleanQC_st02_burst_%s.mat',SUB)),'S5qc','meta','prov','-v7.3');

% ---- remove earlier mis-named files (step5_qc in steps/, step6a/6b in OUTD) ----
for badf = {fullfile(STEPS,sprintf('step5_qc_%s.mat',SUB)), ...
            fullfile(OUTD,sprintf('step6a_QC1_highpower_%s.mat',SUB)), ...
            fullfile(OUTD,sprintf('step6b_QC2_burst_%s.mat',SUB))}
    if exist(badf{1},'file'); delete(badf{1}); fprintf(' removed stale %s\n',badf{1}); end
end

fprintf('==== write_qc_cleaned %s  ->  %s ====\n',SUB,OUTD);
fprintf(' conditions kept: %s   (SegAG dropped)\n',strjoin(cellstr(KEEP),', '));
fprintf(' cleanQC_st01 QC-1: events %d -> %d  (removed %d, %.1f%% peak>%g SD)\n', ...
    tot_before,tot_after,tot_before-tot_after,100*(tot_before-tot_after)/max(tot_before,1),PK7);
ks=keys(condStat);
for i=1:numel(ks); if endsWith(ks{i},'_b'); cn=erase(ks{i},'_b'); fprintf('     %-6s %d -> %d\n',cn,condStat([cn '_b']),condStat([cn '_a'])); end; end
fprintf(' cleanQC_st02 QC-2: burst DIAGNOSTIC only (EG+BL recorded); no burst exclusion by decision. qc_exclude=%d\n',sum(meta.qc_exclude));
fprintf(' saved:\n   cleanQC_st01_highpower_%s.mat\n   cleanQC_st02_burst_%s.mat  (FINAL ripple set)\n',SUB,SUB);
end

function bf=bfrac(S5qc,qi,ct,BURST)
% burst fraction (% IRI<BURST) for set qi, contact ct; NaN if that condition/contact absent
bf=NaN;
if isempty(qi) || numel(S5qc(qi).Pos_sec)<ct; return; end
tk=sort(S5qc(qi).Pos_sec{ct}(:));
if numel(tk)<2; bf=0; else; bf=100*mean(diff(tk)<BURST); end
end
