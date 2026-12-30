function run_cleanQC_seg(SUB)
% ========================================================================
%  cleanQC_st03 / st04 : segmentation on the CLEANED ripple set.
%  Reads cleanQC_st02_burst_<SUB>.mat (the FINAL cleaned ripples, SegEG+SegBL,
%  peak<=7 SD, self-labeled by .electrode/.condition) and the St05 broadband,
%  and produces the props + waveform segments - the clean-branch analog of the
%  old step7a/step7b, but numbered inside the cleanQC lineage:
%
%    cleanQC_st03_cleanRipples_main_<SUB>.mat  var cleanRipples  (lean props)
%    cleanQC_st04_waveSegs_main_<SUB>.mat       var waveSegs      (raw segments)
%
%  "main" = SegEG+SegBL (the only conditions in the cleaned set; SegAG was dropped
%  upstream, so there is NO _SegAG file here).
%
%  Sets are matched to St05 by (electrode|condition) LABEL, not index, because
%  cleanQC_st02 is a subset (AG removed). Every channel is kept; the per-channel
%  qc_exclude flag (from st02 meta) is carried onto each row for downstream use.
%  Segment windows match run_step7_split.m exactly (+/-100 ms, +/-500 ms).
% ========================================================================
if nargin<1||isempty(SUB); SUB='Sub01'; end
DATE='2026_07_15';
Fs=2048;   % EDIT: sampling rate of this recording (Hz), same as in run_pipeline_subject.m
win_short=0.10; win_long=0.50;
ws=round(win_short*Fs); wl=round(win_long*Fs); segL_s=2*ws+1; segL_l=2*wl+1;

ROOT= 'path/to/your/data';   % EDIT: folder that holds Analysis_old and Analysis_current
INDIR=fullfile(ROOT,'Analysis_old','subjectAnalysis',SUB,qc_session_of(SUB));
OUTD =fullfile(ROOT,'Analysis_current',SUB,sprintf('QC_cleaning_outputs_%s',DATE));
in02=fullfile(OUTD,sprintf('cleanQC_st02_burst_%s.mat',SUB));
assert(exist(in02,'file')==2,'cleanQC_st02 not found for %s (%s)',SUB,in02);

L=load(in02); S5qc=L.S5qc; meta=L.meta; clear L
d5=dir(fullfile(INDIR,'**','St05*EEG*.mat')); d5=d5(~contains({d5.folder},'outputs') & ~contains(lower({d5.folder}),'arxiv'));
assert(~isempty(d5),'St05 EEG not found for %s',SUB);
L=load(fullfile(d5(1).folder,d5(1).name)); fn=fieldnames(L); EEGs=L.(fn{1}); clear L
eegKey=arrayfun(@(x)lower([strtrim(x.setname) '|' strtrim(x.condition)]),EEGs,'uni',0);

fprintf('[%s] cleanQC seg  Fs=%d  sets=%d  win +/-%.0f/%.0f ms\n',SUB,Fs,numel(S5qc),win_short*1000,win_long*1000);

props=struct([]); segs=struct([]); pr=0; sr=0;
for i=1:numel(S5qc)
    el=char(S5qc(i).electrode); cond=char(S5qc(i).condition);
    k=find(strcmp(eegKey,lower([el '|' cond])),1);
    assert(~isempty(k),'%s: no St05 set for %s|%s',SUB,el,cond);
    raw_all=double(EEGs(k).data); N=size(raw_all,2);
    nCh=numel(S5qc(i).Pos_sec);
    for c=1:nCh
        pos=S5qc(i).Pos_sec{c}(:); nR=numel(pos); if nR==0; continue; end
        pk=getcol(S5qc(i),'Peaks',c,nR); wd=getcol(S5qc(i),'Width_sec',c,nR); du=getcol(S5qc(i),'Dur_sec',c,nR);
        mr=meta(meta.electrode==string(el)&meta.contact==c,:);
        qcx=false; if height(mr)>=1; qcx=mr.qc_exclude(1); end

        rs=cell(nR,1); rl=cell(nR,1); es=false(nR,1); elg=false(nR,1); peak_smp=zeros(nR,1);
        for r=1:nR
            ci=round(pos(r)*Fs); peak_smp(r)=ci;
            a=ci-ws; b=ci+ws; if a<1||b>N; es(r)=true; rs{r}=nan(1,segL_s,'single'); else; rs{r}=single(raw_all(c,a:b)); end
            a=ci-wl; b=ci+wl; if a<1||b>N; elg(r)=true; rl{r}=nan(1,segL_l,'single'); else; rl{r}=single(raw_all(c,a:b)); end
        end
        ip=nan(nR,1); in=nan(nR,1); ovs=false(nR,1); ovl=false(nR,1);
        if nR>1
            [ps,si]=sort(pos); d=diff(ps);
            ip(si)=[NaN;d]; in(si)=[d;NaN];
            ovs(si)=[d<2*win_short;false]|[false;d<2*win_short];
            ovl(si)=[d<2*win_long ;false]|[false;d<2*win_long];
        end

        pr=pr+1;
        props(pr).subject=SUB; props(pr).condition=cond; props(pr).ElNames=el; props(pr).Channel_no=c;
        props(pr).Pos_sec=pos; props(pr).Peaks=pk; props(pr).Width_sec=wd; props(pr).Dur_sec=du;
        props(pr).qc_exclude=qcx;

        sr=sr+1;
        segs(sr).subject=SUB; segs(sr).condition=cond; segs(sr).ElNames=el; segs(sr).Channel_no=c;
        segs(sr).Pos_sec=pos; segs(sr).peak_smp=peak_smp;
        segs(sr).raw_seg_short=rs; segs(sr).raw_seg_long=rl;
        segs(sr).overlap_flag_short=ovs; segs(sr).overlap_flag_long=ovl;
        segs(sr).edge_flag_short=es; segs(sr).edge_flag_long=elg;
        segs(sr).iri_prev=ip; segs(sr).iri_next=in; segs(sr).iri_nearest=min(ip,in);
        segs(sr).Fs=Fs; segs(sr).win_short_sec=win_short; segs(sr).win_long_sec=win_long;
        segs(sr).qc_exclude=qcx;
    end
end

cleanRipples=props; %#ok<NASGU>
save(fullfile(OUTD,sprintf('cleanQC_st03_cleanRipples_main_%s.mat',SUB)),'cleanRipples','-v7.3');
waveSegs=segs; %#ok<NASGU>
save(fullfile(OUTD,sprintf('cleanQC_st04_waveSegs_main_%s.mat',SUB)),'waveSegs','-v7.3');

nrip=sum(arrayfun(@(x)numel(x.Pos_sec),props));
fprintf('  rows=%d  ripples=%d  (EG+BL only) -> saved cleanQC_st03 + st04\n',numel(props),nrip);
end

function v=getcol(S,fld,c,nR)
if isfield(S,fld) && numel(S.(fld))>=c && ~isempty(S.(fld){c})
    v=S.(fld){c}(:);
    if numel(v)<nR; v=[v;nan(nR-numel(v),1)]; elseif numel(v)>nR; v=v(1:nR); end
else; v=nan(nR,1); end
end
