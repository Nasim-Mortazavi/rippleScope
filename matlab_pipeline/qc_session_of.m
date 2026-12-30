function ses = qc_session_of(SUB)
% Session subfolder of each participant; '' = none.
% EDIT: keep this the same as SESSION in run_pipeline_subject.m.
switch SUB
    case 'Sub02'; ses='Session_01';
    otherwise;    ses='';
end
end
