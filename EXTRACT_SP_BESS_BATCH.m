function EXTRACT_SP_BESS_BATCH(folderPath, exportTrace)
% Batch export of anonymized Single Pulse data for 6-rack BESS analysis.
% MATLAB R2019b+ (base MATLAB; no extra toolbox). Read-only source XLSX.
% EXTRACT_SP_BESS_BATCH                   % select folder, export relative traces
% EXTRACT_SP_BESS_BATCH([],false)         % summary-only, no traces
% EXTRACT_SP_BESS_BATCH('D:\BESS_SP\DATA',true)
% Output ZIP contains electrical test values, not original Excel or serials.
% Only share the ZIP if your data policy permits. LOCAL_CELL_MAP.csv is NOT zipped.
if nargin<1 || isempty(folderPath)
    folderPath=uigetdir(pwd,'Select folder containing all cell Single Pulse workbooks');
    if isequal(folderPath,0), return; end
end
if nargin<2 || isempty(exportTrace), exportTrace=true; end
assert(isscalar(exportTrace),'exportTrace must be scalar.');
folderPath=char(folderPath);
assert(isfolder(folderPath),'Input folder does not exist.');
% Editable screening parameters. These are NOT assumed cell specifications.
OCVtarget=3.332; OCVband=0.030; Iref=153; IrefBand=0.30*Iref;
Imin=50; Irest=5; Tmin=0.1; Tmax=180; preSec=60; postSec=60;
targetMs=[0.1 0.2 0.5 1 2 5 10 20 50 100 200 500 1000 2000 5000 10000 30000 60000];
% A bracket must be local to the requested time; no extrapolation.
maxGap=max(0.0002,0.20*targetMs/1000);
% Floor of 1 ms at >= 1 ms accommodates nominal 1 ms acquisition jitter.
maxGap(targetMs>=1)=max(0.0012,maxGap(targetMs>=1));
F=[dir(fullfile(folderPath,'*.xlsx'));dir(fullfile(folderPath,'*.xls'));dir(fullfile(folderPath,'*.xlsm'))];
F=F(~[F.isdir]); names={F.name}';
keep=~strncmp(names,'~$',2); F=F(keep); names=names(keep);
assert(~isempty(F),'No Excel workbooks in selected folder.');
% Prefer SP-named workbooks if present; do not ingest unrelated Excel files.
sp=~cellfun('isempty',regexpi(names,'(^|[_ -])SP([_. -]|$)|single.?pulse'));
if any(sp), F=F(sp); names=names(sp); end
[~,order]=sort(lower(string(names))); F=F(order); names=names(order);
base=fullfile(folderPath,['SP_BESS_BATCH_' datestr(now,'yyyymmdd_HHMMSS_FFF')]);
assert(~isfolder(base) && ~isfile([base '.zip']),'Output name collision. Retry.');
mkdir(base);
out=fullfile(base,'EXPORT'); mkdir(out);
localMap=table((1:numel(F))',string(names),'VariableNames',{'CellIndex','SourceWorkbook_LOCAL_ONLY'});
writetable(localMap,fullfile(base,'LOCAL_CELL_MAP.csv'));
Sall=zeros(0,24); Dall=zeros(0,12); Xparts=cell(numel(F),1);
Q=nan(numel(F),12); Q(:,1)=(1:numel(F))';
Q(:,2)=0; % 0 failed; 1 processed with pulses; 2 processed without eligible pulses
localErrors=strings(numel(F),1);
for k=1:numel(F)
    fprintf('Processing CELL_%03d (%d/%d) ...\n',k,k,numel(F));
    try
        [S,D,X,q]=extractOne(fullfile(folderPath,F(k).name),exportTrace, ...
            OCVtarget,OCVband,Iref,Imin,Irest,Tmin,Tmax,preSec,postSec,targetMs,maxGap);
        Sall=[Sall;repmat(k,size(S,1),1),S]; %#ok<AGROW>
        Dall=[Dall;repmat(k,size(D,1),1),D]; %#ok<AGROW>
        if exportTrace, Xparts{k}=[repmat(k,size(X,1),1),X]; end
        valid10=D(:,2)==10 & ismember(D(:,7),[1 2]);
        ids10=D(valid10,1);
        near=S(:,2)<0 & S(:,21)<=IrefBand;
        near10=sum(ismember(S(near,1),ids10));
        Q(k,:)=[k,1+(isempty(S)),q,size(S,1),sum(S(:,2)<0),sum(S(:,2)>0), ...
            sum(valid10),sum(near),near10];
        fprintf('  %d pulses; %d valid local 10 ms estimates.\n',size(S,1),sum(valid10));
    catch ME
        localErrors(k)=string(ME.identifier)+": "+string(ME.message);
        fprintf('  FAILED. See LOCAL_ERRORS.csv (do not share this file).\n');
    end
end
writetable(table((1:numel(F))',localErrors,'VariableNames',{'CellIndex','Error_LOCAL_ONLY'}),fullfile(base,'LOCAL_ERRORS.csv'));
S=array2table(Sall,'VariableNames',{'CellIndex','PulseID','Direction_ChargePos','PlateauCurrent_A','PrePulseVoltage_V', ...
 'PrePulseCurrent_A','TemperatureMean_C','MeasuredDuration_s','FirstStepTime_ms', ...
 'GapBeforeFirst_ms','SamplesFirst10ms','MedianDtFirst10ms_ms','MaxDtFirst10ms_ms', ...
 'FirstMeasured90pct_ms','DuplicateTimeRows','PreRestObserved_s','PostRestObserved_s', ...
 'LastStepTime_ms','PulseSamples','NominalOriginAfterLastRest_ms','PreRestVoltageDrift_V', ...
 'AbsDistanceTo153A_A','AbsDistanceToTargetOCV_V','AbsCurrentChangeApprox_A'});
% Priority is a selection aid, not a claim that pulses at other currents are invalid.
S.NearTargetDischarge= S.Direction_ChargePos<0 & S.AbsDistanceTo153A_A<=IrefBand;
S.CellID=compose('CELL_%03d',S.CellIndex);
D=array2table(Dall,'VariableNames',{'CellIndex','PulseID','Target_ms','ApparentDCIR_mOhm','Current_A','DeltaVoltage_V', ...
 'BracketGap_ms','Status','LeftSample_ms','RightSample_ms','FirstStepTime_ms','GapBeforeFirst_ms'});
D.CellID=compose('CELL_%03d',D.CellIndex);
% The edge is not measured if the pre/first sample gap is large. Separate flag.
D.LocalDCIRValid=ismember(D.Status,[1 2]);
D.EdgeBracketWithin1ms=D.GapBeforeFirst_ms<=1 & D.FirstStepTime_ms>=0;
D.EdgeBracketWithinTarget=D.GapBeforeFirst_ms<=D.Target_ms & D.FirstStepTime_ms>=0;
C=array2table(Q,'VariableNames',{'CellIndex','FileStatus','InputRows','NumericRows','DroppedRows','DuplicateTimeIntervals', ...
 'SelectedPulses','DischargePulses','ChargePulses','ValidLocal10ms','NearTargetDischargePulses','NearTargetDischargeValid10ms'});
C.CellID=compose('CELL_%03d',C.CellIndex);
writetable(S,fullfile(out,'PULSE_SUMMARY.csv'));
writetable(D,fullfile(out,'DCIR_TIME.csv'));
writetable(C,fullfile(out,'CELL_QUALITY.csv'));
% Convenience view: each valid local DCIR observation at 10ms and its test conditions.
D10=D(D.Target_ms==10,:);
K={'CellIndex','PulseID','PlateauCurrent_A','PrePulseVoltage_V','TemperatureMean_C','MeasuredDuration_s', ...
 'NearTargetDischarge','Direction_ChargePos','PreRestObserved_s','PreRestVoltageDrift_V'};
T10=innerjoin(D10,S(:,K),'Keys',{'CellIndex','PulseID'});
writetable(T10,fullfile(out,'DCIR_10MS_COMPARE.csv'));
files={'PULSE_SUMMARY.csv','DCIR_TIME.csv','CELL_QUALITY.csv','DCIR_10MS_COMPARE.csv','QUALITY.txt'};
if exportTrace
    Xparts=Xparts(~cellfun('isempty',Xparts));
    if isempty(Xparts), X=zeros(0,6); else, X=vertcat(Xparts{:}); end
    writetable(array2table(X,'VariableNames',{'CellIndex','PulseID','RelativeTime_s','Phase_0pre_1pulse_2post', ...
        'DeltaCurrent_A','DeltaVoltage_V'}),fullfile(out,'PULSE_TRACE.csv'));
    files{end+1}='PULSE_TRACE.csv';
end
fid=fopen(fullfile(out,'QUALITY.txt'),'w'); assert(fid>=0,'Cannot write quality report.');
fprintf(fid,'BESS Single Pulse batch export V2\nFiles attempted: %d\nProcessed with pulses: %d\nProcessed without eligible pulses: %d\nFailed: %d\n',size(Q,1),sum(Q(:,2)==1),sum(Q(:,2)==2),sum(Q(:,2)==0));
fprintf(fid,'Selected pulses: %d\nLocal valid 10ms: %d\nNear-target discharge valid local 10ms: %d\n',height(S),sum(D.LocalDCIRValid & D.Target_ms==10),sum(T10.LocalDCIRValid & T10.NearTargetDischarge));
fprintf(fid,'Target baseline voltage: %.6f +/- %.6f V; target current magnitude %.3f +/- %.3f A; min abs current %.3f A\n',OCVtarget,OCVband,Iref,IrefBand,Imin);
fprintf(fid,'CellIndex is an anonymous local workbook index, not a physical rack ID. One workbook per cell assumed.\n');
fprintf(fid,'Status: 0 no coverage; 1 exact; 2 local interpolation; 3 gap excessive; 4 current not steady; 5 duplicate timestamp; 6 nonpositive apparent R. NaN = unavailable.\n');
fprintf(fid,'LocalDCIRValid checks the local bracket and plateau only. Actual switching instant NOT verified. EdgeBracketWithin1ms / WithinTarget indicate observed rest-to-first-pulse gap only; neither guarantees timing accuracy.\n');
fprintf(fid,'Nominal pulse origin = first Test Time minus first Step Time. Current positive = charge assumed (Arbin); negative = discharge. Confirm source sign.\n');
fprintf(fid,'Baseline = last measured rest point, not guaranteed equilibrium OCV. Traces preserve original timing and duplicates; Phase labels are based on observed step/rest. No SOC or ECM fit performed.\n');
fprintf(fid,'Do not pool different pulse magnitudes, directions, temperatures or baseline voltages without checking comparability. Missing 10ms estimates must not be replaced by a slower DCIR.\n');
fprintf(fid,'Trace export: %d. No original filenames, serial numbers, absolute test timestamps or original workbooks in ZIP. Derived electrical values may still be confidential.\n',exportTrace);
fclose(fid);
zipPath=[base '.zip']; zip(zipPath,files,out);
fprintf('\nDONE: %d/%d files have eligible pulses. %d failed.\n',sum(Q(:,2)==1),size(Q,1),sum(Q(:,2)==0));
fprintf('ZIP (share only if authorized):\n%s\nLOCAL map and errors are outside ZIP.\n',zipPath);
end

function [S,D,X,q]=extractOne(filePath,exportTrace,OCVtarget,OCVband,Iref,Imin,Irest,Tmin,Tmax,preSec,postSec,targetMs,maxGap)
try, sh = cellstr(sheetnames(filePath)); catch, [~,sh] = xlsfinfo(filePath); end
raw = sh(~cellfun('isempty',regexpi(sh,'^Channel[-_ ]')));
assert(~isempty(raw),'No Channel-* raw data sheet found; check workbook format.');
A = zeros(0,10);
for k = 1:numel(raw)
    try
        T = readtable(filePath,'Sheet',raw{k},'VariableNamingRule','preserve');
    catch
        T = readtable(filePath,'Sheet',raw{k},'PreserveVariableNames',true);
    end
    n = cellfun(@lower,regexprep(T.Properties.VariableNames,'[^a-zA-Z0-9]',''),'UniformOutput',false);
    j = [findcol(n,'testtimes'),findcol(n,'steptimes'),findcol(n,'cycleindex'), ...
         findcol(n,'stepindex'),findcol(n,'currenta'),findcol(n,'voltagev')];
    B = nan(height(T),10);
    for c = 1:6, B(:,c) = numcol(T{:,j(c)}); end
    for c = 1:4
        jj = find(strcmp(n,sprintf('auxtemperature%dc',c)),1);
        if ~isempty(jj), B(:,6+c) = numcol(T{:,jj}); end
    end
    A = [A;B]; %#ok<AGROW>
end
nInput = size(A,1);
valid = all(isfinite(A(:,1:6)),2);
A = A(valid,:);
assert(size(A,1)>2,'Insufficient numeric samples.');
t=A(:,1); st=A(:,2); cy=A(:,3); step=A(:,4); I=A(:,5); V=A(:,6);
assert(all(diff(t)>=0),'Test Time decreases (multiple channels or reset). Process one continuous channel at a time.');
N=size(A,1);
% Repeated step numbers occur in Arbin schedules: segment by contiguous runs.
starts=find([true; diff(cy)~=0 | diff(step)~=0 | diff(st)<-1e-6]);
ends=[starts(2:end)-1;N];
S=zeros(0,23); D=zeros(0,11); traceParts=cell(0,1); id=0;
for k=1:numel(starts)
    a=starts(k); b=ends(k);
    if a==1 || b-a<3, continue; end
    dur=t(b)-t(a);
    if dur<Tmin || dur>Tmax, continue; end
    if abs(I(a-1))>Irest, continue; end
    ip=median(I(a:b));
    if abs(ip)<Imin || mean(abs(I(a:b)-ip)<=0.1*abs(ip))<0.6, continue; end
    v0=V(a-1); i0=I(a-1);
    if abs(v0-OCVtarget)>OCVband, continue; end
    % Step time gives nominal step origin, not a measured switching instant.
    t0=t(a)-st(a);
    if st(a)<0, continue; end
    rel=t(a:b)-t0;
    % Preserve duplicate timestamps in exported traces. Do not use them for interpolation.
    dup=[false;diff(rel)==0] | [diff(rel)==0;false];
    early=rel>=0 & rel<=0.010+1e-9;
    dt=diff(rel(early)); dt=dt(dt>0);
    medDt=NaN; maxDt=NaN;
    if ~isempty(dt), medDt=1000*median(dt); maxDt=1000*max(dt); end
    % Time until 90% plateau current (first measured point, not exact crossing).
    ix=find(abs(I(a:b)-i0)>=0.9*abs(ip-i0),1);
    t90=NaN; if ~isempty(ix), t90=1000*rel(ix); end
    id=id+1;
    temp=A(a,7:10); temp=temp(isfinite(temp)); tempAvg=NaN;
    if ~isempty(temp), tempAvg=mean(temp); end
    % Pre-step baseline: last measured rest sample, not necessarily equilibrium OCV.
    p=a-1;
    while p>1 && t(a)-t(p-1)<=preSec && abs(I(p-1))<=Irest, p=p-1; end
    q=b;
    % Retain relaxation after load; stop before next active sample.
    while q<N && t(q+1)-t(b)<=postSec && abs(I(q+1))<=Irest, q=q+1; end
    S(id,:)=[id,sign(ip),ip,v0,i0,tempAvg,dur,1000*st(a), ...
        1000*(t(a)-t(a-1)),sum(early),medDt,maxDt,t90, ...
        sum(dup),t(a-1)-t(p),t(q)-t(b),1000*rel(end),b-a+1, ...
        1000*(t0-t(a-1)), V(a-1)-V(p), abs(abs(ip)-Iref), ...
        abs(v0-OCVtarget), abs(ip)-abs(i0)];
    for m=1:numel(targetMs)
        x=targetMs(m)/1000;
        jj=find(rel<=x+1e-9,1,'last'); kk=find(rel>=x-1e-9,1,'first');
        r=NaN; im=NaN; vm=NaN; gap=NaN; status=0;
        % status: 0 outside recorded pulse; 1 valid exact; 2 valid interpolation;
        % 3 excessive gap; 4 current not at plateau; 5 duplicate timestamp.
        if ~isempty(jj) && ~isempty(kk)
            gap=1000*max(0,rel(kk)-rel(jj));
            if dup(jj)||dup(kk)||kk<jj
                status=5;
            elseif gap>1000*maxGap(m)
                status=3;
            else
                if jj==kk, w=0; status=1;
                else, w=(x-rel(jj))/(rel(kk)-rel(jj)); status=2; end
                im=I(a+jj-1)+w*(I(a+kk-1)-I(a+jj-1));
                vm=V(a+jj-1)+w*(V(a+kk-1)-V(a+jj-1));
                % Arbin source sign: positive charge, negative discharge.
                % R = dV/dI; valid only at approximately constant pulse current.
                if abs(im-ip)>0.05*abs(ip) || abs(im-i0)<Imin*0.5 || ...
                   abs(I(a+jj-1)-ip)>0.05*abs(ip) || abs(I(a+kk-1)-ip)>0.05*abs(ip)
                    status=4;
                else
                    r=1000*(vm-v0)/(im-i0); % mOhm, apparent pulse resistance
                    if r<=0, status=6; end
                end
            end
        end
        left=NaN; right=NaN;
        if ~isempty(jj), left=1000*rel(jj); end
        if ~isempty(kk), right=1000*rel(kk); end
        D(end+1,:)=[id,targetMs(m),r,im,vm-v0,gap,status,left,right, ...
            1000*st(a),1000*(t(a)-t(a-1))]; %#ok<AGROW>
    end
    if exportTrace
        ix=(p:q)'; phase=zeros(size(ix)); phase(ix>=a & ix<=b)=1; phase(ix>b)=2;
        % Keep measured time intervals and order; no absolute timestamp or cell ID.
        traceParts{id,1}=[repmat(id,numel(ix),1),t(ix)-t0,phase, ...
            I(ix)-i0,V(ix)-v0]; %#ok<AGROW>
    end
end
q=[nInput,N,nInput-N,sum(diff(t)==0)];
X=zeros(0,5);
if exportTrace && ~isempty(traceParts), X=vertcat(traceParts{:}); end
end

function j=findcol(names,key)
j=find(strcmp(names,key),1);
assert(~isempty(j),'Missing required column: %s',key);
end
function x=numcol(x)
if isnumeric(x) || islogical(x), x=double(x); else, x=str2double(string(x)); end
x=x(:);
end
