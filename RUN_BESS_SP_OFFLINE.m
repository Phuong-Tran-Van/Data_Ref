function out = RUN_BESS_SP_OFFLINE(folderPath)
% Offline BESS transient screening. MATLAB R2019b+, base MATLAB only.
% One Arbin workbook per physical cell. No network, upload, or source writes.
% Discharge positive in simulation; Arbin source assumed charge positive.
if nargin<1 || isempty(folderPath)
    folderPath=uigetdir(pwd,'Select folder containing Single Pulse Excel files');
    if isequal(folderPath,0), out=''; return; end
end
folderPath=char(folderPath); assert(isfolder(folderPath),'Folder not found');
%% EDITABLE CONFIGURATION -- all unmeasured values are assumptions
c.Ns=416; c.Nrack=6; c.OCV=3.332; c.P=1.25e6; c.DCIR=0.337; % mOhm/cell; reference time unknown
c.OCVband=0.030; c.Iref=153; c.Iband=0.30*c.Iref; c.Imin=50;
c.temp=25; c.tempBand=3; c.restMin=5; c.restDriftMax=0.002;
c.tRamp=0.010; c.tPulse=0.010; c.tEdge=0.0001; c.tStart=0.002;
c.tEnd=0.040; c.dt=1e-5; c.tol=0.10;
c.L=10e-6; c.Lratio=0.5; c.Cdc=0.010; % NOT measured; H, F
c.Rwire=0; % ohm per rack; unknown, set measured value if available
c.pulseFactors=[1 1.5]; % hypothetical, not observed PCS overshoot
c.runPowerDCLink=true; % assumed Cdc, initially fully precharged
c.fastRfraction=0.65; c.fastTau=0.002; c.slowTau=0.1; % illustrative only
assert(c.Nrack==6 && c.Ns>0 && c.tol>=0 && c.tol<1 && c.L>0 && c.Cdc>0);
F=[dir(fullfile(folderPath,'*.xlsx'));dir(fullfile(folderPath,'*.xls'));dir(fullfile(folderPath,'*.xlsm'))];
F=F(~[F.isdir]); names={F.name}'; keep=~strncmp(names,'~$',2); F=F(keep); names=names(keep);
sp=~cellfun('isempty',regexpi(names,'(^|[_ -])SP([_. -]|$)|single.?pulse'));
if any(sp), F=F(sp); names=names(sp); end
assert(~isempty(F),'No Excel files found.'); [~,ix]=sort(lower(string(names))); F=F(ix); names=names(ix);
out=fullfile(folderPath,['BESS_OFFLINE_V1_' datestr(now,'yyyymmdd_HHMMSS_FFF')]);
assert(~isfolder(out),'Output already exists'); mkdir(out); mkdir(fullfile(out,'FIGURES')); mkdir(fullfile(out,'SIM'));
writetable(table((1:numel(F))',string(names),'VariableNames',{'CellIndex','Workbook_LOCAL_ONLY'}),fullfile(out,'LOCAL_CELL_MAP.csv'));
fid=fopen(fullfile(out,'REPORT.txt'),'w'); assert(fid>=0); cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'BESS OFFLINE V1 -- ENGINEERING SCREENING, NOT PROTECTION VALIDATION\n');
fprintf(fid,'%dS1P x %d assumed, equal OCV, DC-side power %.0f W. Input sign Arbin charge positive.\n',c.Ns,c.Nrack,c.P);
fprintf(fid,'DCIR %.6f mOhm/cell reference measurement time unknown; used as Rsum proxy ONLY in assumed cases.\n',c.DCIR);
fprintf(fid,'L %.3g H, Cdc %.3g F, Rwire %.3g ohm, fully precharged DC bus: assumed, not measured.\n',c.L,c.Cdc,c.Rwire);
fprintf(fid,'No PCS waveform measured; ramp and 10ms pulse are alternative hypothetical inputs.\n');
fprintf(fid,'Current-driven mode imposes total BATTERY current (not necessarily PCS current). Power mode uses P/V and Cdc.\n');
fprintf(fid,'No SOC change, thermal variation, switching ripple, mutual inductance or cable topology model.\n');
fprintf(fid,'File count %d. Model fitting uses near-target discharge, pre-rest >= %.1fs, drift <= %.4f V.\n',numel(F),c.restMin,c.restDriftMax);
fprintf(fid,'Temperature missing -> allowed but flagged. Baseline voltage is measured pre-pulse, not assured equilibrium OCV.\n');
fprintf(fid,'Fit uses apparent DCIR vs time under approximately steady current, not full measured waveform.\n');
fprintf(fid,'Times shorter than 10x observed edge/rise uncertainty excluded from fit; no interpolation across large gaps.\n');
fprintf(fid,'Holdout by whole pulse; fast screening requires independent holdout with valid 10ms coverage, fit errors <=10%%, and valid early points.\n');
save(fullfile(out,'CONFIG.mat'),'c'); %#ok<NASGU>
ms=[0.1 0.2 0.5 1 2 5 10 20 50 100 200 500 1000 2000 5000 10000 30000 60000];
gap=max(0.0002,0.20*ms/1000); gap(ms>=1)=max(0.0012,gap(ms>=1));
Sall=zeros(0,24); Dall=zeros(0,12); Q=nan(numel(F),9); errors=strings(numel(F),1);
fitRows=zeros(0,15); fitPoints=zeros(0,4); models=nan(numel(F),5); fastOK=false(numel(F),1); selectedOrder=zeros(numel(F),1);
for k=1:numel(F)
    fprintf('CELL_%03d (%d/%d)\n',k,k,numel(F)); Q(k,1)=k; Q(k,2)=0;
    try
        [S,D,~,q]=extractOne(fullfile(folderPath,F(k).name),false,c.OCV,c.OCVband,c.Iref,c.Imin,5,0.1,180,60,60,ms,gap);
        Sall=[Sall; [repmat(k,size(S,1),1),S]]; %#ok<AGROW>
        Dall=[Dall; [repmat(k,size(D,1),1),D]]; %#ok<AGROW>
        [x,y,p,near,fastCount]=fitData(S,D,c);
        Q(k,:)=[k,1,q,size(S,1),near,fastCount];
        if isempty(x), continue; end
        fitPoints=[fitPoints;repmat(k,numel(x),1),p,x*1000,y]; %#ok<AGROW>
        [m,fr,ok,ord]=fitCell(x,y,p,k); fitRows=[fitRows;fr]; %#ok<AGROW>
        models(k,:)=m; fastOK(k)=ok; selectedOrder(k)=ord;
        fprintf('  near pulses=%d; fast eligible=%d; selected ECM=%dRC; fast gate=%d\n',near,fastCount,ord,ok);
    catch ME
        errors(k)=string(ME.identifier)+": "+string(ME.message); Q(k,2)=0;
        fprintf('  FAILED; see LOCAL_ERRORS.csv\n');
    end
end
S=array2table(Sall,'VariableNames',{'CellIndex','PulseID','Direction_ChargePos','PlateauCurrent_A','PrePulseVoltage_V','PrePulseCurrent_A','TemperatureMean_C','MeasuredDuration_s','FirstStepTime_ms','GapBeforeFirst_ms','SamplesFirst10ms','MedianDtFirst10ms_ms','MaxDtFirst10ms_ms','FirstMeasured90pct_ms','DuplicateTimeRows','PreRestObserved_s','PostRestObserved_s','LastStepTime_ms','PulseSamples','NominalOriginAfterLastRest_ms','PreRestVoltageDrift_V','AbsDistanceTo153A_A','AbsDistanceToTargetOCV_V','AbsCurrentChangeApprox_A'});
D=array2table(Dall,'VariableNames',{'CellIndex','PulseID','Target_ms','ApparentDCIR_mOhm','Current_A','DeltaVoltage_V','BracketGap_ms','Status','LeftSample_ms','RightSample_ms','FirstStepTime_ms','GapBeforeFirst_ms'});
D.LocalDCIRValid=ismember(D.Status,[1 2]);
D10=innerjoin(D(D.Target_ms==10,:),S(:,{'CellIndex','PulseID','PlateauCurrent_A','PrePulseVoltage_V','TemperatureMean_C','FirstMeasured90pct_ms','PreRestObserved_s','PreRestVoltageDrift_V'}),'Keys',{'CellIndex','PulseID'});
D10.NearTarget=D10.PlateauCurrent_A<0 & abs(abs(D10.PlateauCurrent_A)-c.Iref)<=c.Iband;
D10.FastTimingCandidate=D10.LocalDCIRValid & D10.GapBeforeFirst_ms<=1 & D10.FirstMeasured90pct_ms<=1 & D10.FirstMeasured90pct_ms>=0 & D10.FirstStepTime_ms>=0;
writetable(S,fullfile(out,'PULSE_SUMMARY.csv')); writetable(D,fullfile(out,'DCIR_TIME.csv')); writetable(D10,fullfile(out,'DCIR_10MS_COMPARE.csv'));
writetable(array2table(Q,'VariableNames',{'CellIndex','Processed','InputRows','NumericRows','DroppedRows','DuplicateTimeIntervals','SelectedPulses','NearEligiblePulses','FastTimingPulses'}),fullfile(out,'CELL_QUALITY.csv'));
writetable(table((1:numel(F))',errors,'VariableNames',{'CellIndex','Error_LOCAL_ONLY'}),fullfile(out,'LOCAL_ERRORS.csv'));
FT=array2table(fitRows,'VariableNames',{'CellIndex','OrderRC','R0_mOhm','R1_mOhm','Tau1_s','R2_mOhm','Tau2_s','TrainPulses','HoldoutPulses','TrainRMSE_mOhm','HoldoutRMSE_mOhm','HoldoutNRMSE','MinTrainTime_ms','Holdout10msNRMSE','FastGate'});
FT.C1_F=1000*FT.Tau1_s./FT.R1_mOhm; FT.C2_F=1000*FT.Tau2_s./FT.R2_mOhm; FT.C2_F(FT.R2_mOhm==0)=NaN;
writetable(FT,fullfile(out,'ECM_FITS.csv'));
FP=array2table(fitPoints,'VariableNames',{'CellIndex','PulseID','Target_ms','DCIR_mOhm'});
writetable(FP,fullfile(out,'ECM_INPUT_POINTS.csv'));
% Within-cell medians, then across-cell statistics; no pulse-count weighting across cells.
cs=nan(numel(F)*numel(ms),6); z=0;
for k=1:numel(F)
    for j=1:numel(ms)
        z=z+1; v=FP.DCIR_mOhm(FP.CellIndex==k & abs(FP.Target_ms-ms(j))<1e-8);
        cs(z,1:3)=[k,ms(j),numel(v)];
        if ~isempty(v), cs(z,4:6)=[median(v),min(v),max(v)];end
    end
end
CS=array2table(cs,'VariableNames',{'CellIndex','Target_ms','EligiblePulses','Median_mOhm','Min_mOhm','Max_mOhm'});
writetable(CS,fullfile(out,'CELL_DCIR_STATS.csv'));
ac=nan(numel(ms),8);
for j=1:numel(ms)
    v=CS.Median_mOhm(CS.Target_ms==ms(j) & CS.EligiblePulses>0); ac(j,1:2)=[ms(j),numel(v)];
    if ~isempty(v), ac(j,3:5)=[mean(v),min(v),max(v)];end
    if numel(v)>=2, ac(j,6:8)=[std(v),100*std(v)/mean(v),100*(max(v)-min(v))/mean(v)];end
end
writetable(array2table(ac,'VariableNames',{'Target_ms','Cells','Mean_mOhm','Min_mOhm','Max_mOhm','Std_mOhm','CV_pct','RangeOverMean_pct'}),fullfile(out,'ACROSS_CELL_DCIR.csv'));
fprintf(fid,'\nAcross-cell DCIR (strict eligible points only, broad matching bands, not identical SOC/current):\n');
for j=find(ismember(ms,[1 5 10 20 100 1000 10000]))
    fprintf(fid,'%g ms: cells=%d, mean=%.6g mOhm, range/mean=%.6g %%\n',ac(j,1:2),ac(j,3),ac(j,8));
end
MT=array2table([(1:numel(F))',selectedOrder,models,double(fastOK)],'VariableNames',{'CellIndex','OrderRC','R0_mOhm','R1_mOhm','Tau1_s','R2_mOhm','Tau2_s','FastGate'});
MT.C1_F=1000*MT.Tau1_s./MT.R1_mOhm; MT.C2_F=1000*MT.Tau2_s./MT.R2_mOhm; MT.C2_F(MT.R2_mOhm==0)=NaN;
writetable(MT,fullfile(out,'ECM_SELECTED.csv'));
fprintf(fid,'\nProcessed %d/%d; cells with fitted ECM %d; fast screening PASS %d.\n',sum(Q(:,2)==1),numel(F),sum(selectedOrder>0),sum(fastOK));
fprintf(fid,'Fast gate is a screening criterion, NOT a proof of sub-ms R0 identifiability or rack-level validation.\n');
try, plotDCIR(D,S,models,c,out); catch ME, fprintf(fid,'DCIR plot failed: %s\n',ME.message); end
%% Construct rack scenarios. Rows: R0 R1 tau1 R2 tau2 (cell mOhm, sec)
r=c.DCIR; f=c.fastRfraction; m=[f*r,0.7*(1-f)*r,c.fastTau,0.3*(1-f)*r,c.slowTau];
A=struct('name',{},'basis',{},'m',{},'L',{},'ids',{});
A(end+1)=scenario('R_EQUAL','ASSUMED_R_WITH_L_NO_RC',repmat([r 0 1 0 1],6,1),c.L*ones(6,1),zeros(6,1));
a=[1-c.tol;1;1;1;1;1+c.tol];
M=repmat([r 0 1 0 1],6,1); M(:,1)=M(:,1).*a;
A(end+1)=scenario('R_PM10','ASSUMED_R_WITH_L_NO_RC',M,c.L*ones(6,1),zeros(6,1));
M=repmat(m,6,1); M(:,[1 2 4])=M(:,[1 2 4]).*a;
A(end+1)=scenario('ECM_SCALED_PM10','ASSUMED_PROPORTIONAL_ECM',M,c.L*ones(6,1),zeros(6,1));
% Same approximate Rsum pattern but different fast fractions and tau.
M=repmat(m,6,1); frac=[0.45;0.55;0.60;0.65;0.70;0.85];
M(:,1)=r*a.*frac; M(:,2)=0.7*r*a.*(1-frac); M(:,4)=0.3*r*a.*(1-frac);
M(:,3)=c.fastTau*[0.5;0.75;1;1;1.5;2];
A(end+1)=scenario('ECM_DYNAMIC_PM10','ASSUMED_NONPROPORTIONAL_ECM',M,c.L*ones(6,1),zeros(6,1));
L=c.L*ones(6,1); L(1)=c.L*c.Lratio; L(6)=c.L/c.Lratio;
A(end+1)=scenario('ECM_DYNAMIC_L','ASSUMED_NONPROPORTIONAL_ECM_AND_L',M,L,zeros(6,1));
ids=find(fastOK); basis='CELL_FIT_FAST_SCREENING';
if numel(ids)<2, ids=find(selectedOrder>0); basis='CELL_FIT_FAST_EXTRAPOLATION_NOT_VALIDATED'; end
if numel(ids)>=2
    y=stepR(models(ids,:),0.010); [~,j]=sort(y); ids=ids(j);
    ids=ids(round(linspace(1,numel(ids),6))); % homogeneous archetypes, not actual rack composition
    A(end+1)=scenario('CELL_ARCHETYPES',basis,models(ids,:),c.L*ones(6,1),ids);
    A(end+1)=scenario('CELL_ARCHETYPES_L',basis,models(ids,:),L,ids);
else
    fprintf(fid,'CELL_ARCHETYPES skipped: fewer than 2 eligible cell fits. Assumed sensitivity still runs.\n');
end
fprintf(fid,'CELL_ARCHETYPES = six homogeneous 416-cell rack archetypes selected across measured/fitted R(10ms); not a random 416-cell population nor actual rack mapping.\n');
% Save exact rack model inputs; no implicit DCIR scaling applied to cell-fit cases.
for j=1:numel(A)
    R=A(j).m; tab=array2table([(1:6)',A(j).ids,R,A(j).L], 'VariableNames',{'Rack','CellIndex','R0cell_mOhm','R1cell_mOhm','Tau1_s','R2cell_mOhm','Tau2_s','Lrack_H'});
    writetable(tab,fullfile(out,'SIM',[A(j).name '_PARAMS.csv']));
end
save(fullfile(out,'MODELS.mat'),'A','models','fastOK','selectedOrder','c');
% Exact resistive reference (no inductance, Cdc, or polarization).
E=c.Ns*c.OCV; rR=c.Ns*c.DCIR/1000*a+c.Rwire; Req=1/sum(1./rR);
assert(E^2>4*Req*c.P,'Requested DC power exceeds static model maximum');
V=(E+sqrt(E^2-4*Req*c.P))/2; Iref=c.P/V;
fprintf(fid,'\nStatic R-only reference: Vdc %.6f V, total %.6f A, rack spread %.6f A.\n',V,Iref,max((E-V)./rR)-min((E-V)./rR));
rows=cell(0,17);
for j=1:numel(A)
    for mode=1:(1+double(c.runPowerDCLink))
        for w=0:numel(c.pulseFactors)
            if w==0, fac=1; wave='RAMP10MS'; else, fac=c.pulseFactors(w); wave=sprintf('PULSE10MS_X%g',fac); end
            if mode==1, driver='BATTERY_CURRENT'; else, driver='PCS_POWER_CDC'; end
            tag=sprintf('%s_%s_%s',A(j).name,driver,wave);
            fprintf('SIM %s\n',tag);
            try
                [T,met]=simulate(A(j),c,mode,w,fac,Iref);
                writetable(T,fullfile(out,'SIM',[tag '.csv']));
                rows(end+1,:)=[{A(j).name,A(j).basis,driver,wave,'COMPLETE'},num2cell(met)]; %#ok<AGROW>
                % Plot principal cases, not dozens of near-identical files.
                if w<=1
                    try, plotSim(T,tag,A(j).basis,out); catch ME, fprintf(fid,'Plot failed %s: %s\n',tag,ME.message); end
                end
            catch ME
                rows(end+1,:)=[{A(j).name,A(j).basis,driver,wave,'FAILED'},num2cell(nan(1,12))]; %#ok<AGROW>
                fprintf(fid,'Simulation FAILED %s: %s\n',tag,ME.message);
            end
        end
    end
end
ST=cell2table(rows,'VariableNames',{'Scenario','Basis','Driver','Waveform','Status','PeakRack_A','PeakRackID','PeakSpread_A','SpreadTime_ms','MinRack_A','SpreadAt10ms_A','SpreadAt20ms_A','PeakTotal_A','MinBus_V','MaxBus_V','CurrentConstraintError_A','EnergyResidual_pct'});
writetable(ST,fullfile(out,'SIMULATION_SUMMARY.csv'));
fprintf(fid,'\nSimulations complete %d/%d. Peak values are sampled at %.3f ms, not continuous-time extrema.\n',sum(strcmp(ST.Status,'COMPLETE')),height(ST),c.dt*1000);
fprintf(fid,'SpreadAt10ms/20ms relative to waveform START, not absolute simulation time. Negative current = reverse charging.\n');
fprintf(fid,'Energy residual is numerical check only; current constraint error applies only to imposed battery-current mode.\n');
fprintf(fid,'All outputs local. Do not transmit any files or derived values unless permitted. No ZIP automatically created.\n');
fprintf('\nDONE. Local results: %s\n',out);
disp(ST(:,{'Scenario','Driver','Waveform','Status','PeakRack_A','PeakSpread_A','MinRack_A'}));
end

function [x,y,p,near,fastCount]=fitData(S,D,c)
x=[];y=[];p=[];near=0;fastCount=0;
for j=1:size(S,1)
    s=S(j,:);
    if s(2)>=0 || abs(abs(s(3))-c.Iref)>c.Iband || s(15)<c.restMin || abs(s(20))>c.restDriftMax, continue; end
    if isfinite(s(6)) && abs(s(6)-c.temp)>c.tempBand, continue; end
    if ~isfinite(s(13)) || s(8)<0 || s(13)<0, continue; end
    near=near+1;
    d=D(D(:,1)==s(1) & ismember(D(:,7),[1 2]),:);
    % Conservative onset / plateau screen. Nominal Step Time is not a hardware trigger.
    uncertainty=max([s(9),s(8),s(13),abs(s(19)),0.02]);
    d=d(d(:,2)>=10*uncertainty & isfinite(d(:,3)) & d(:,3)>0,:);
    if any(d(:,2)==10), fastCount=fastCount+1; end
    x=[x;d(:,2)/1000]; y=[y;d(:,3)]; p=[p;repmat(s(1),size(d,1),1)]; %#ok<AGROW>
end
end
function [m,rows,fast,order]=fitCell(x,y,p,k)
m=nan(1,5); rows=zeros(0,15); fast=false; order=0;
ids=unique(p); if numel(unique(x))<5 || numel(y)<8, return; end
hold=ids(3:3:end); if isempty(hold)&&numel(ids)>=2, hold=ids(end); end
va=ismember(p,hold); tr=~va;
if numel(unique(x(tr)))<5, return; end
fit=zeros(2,5); errs=nan(2,1); quality=false(2,1);
for n=1:2
    if n==2 && numel(unique(x(tr)))<8, continue; end
    f=fitModel(x(tr),y(tr),n); if any(~isfinite(f)),continue;end
    fit(n,:)=f; e=stepR(f,x(tr))-y(tr); train=sqrt(mean(e.^2));
    test=NaN; nr=NaN; n10=NaN;
    if any(va), ev=stepR(f,x(va))-y(va); test=sqrt(mean(ev.^2)); nr=test/median(y(va)); end
    v10=va & abs(x-0.010)<1e-9;
    if any(v10), n10=sqrt(mean((stepR(f,x(v10))-y(v10)).^2))/median(y(v10)); end
    gate=any(tr & x<=0.010) && any(tr & x>=0.020) && any(v10) && train/median(y(tr))<=0.10 && nr<=0.10 && n10<=0.10;
    rows(end+1,:)=[k,n,f,numel(unique(p(tr))),numel(hold),train,test,nr,min(x(tr))*1000,n10,gate]; %#ok<AGROW>
    quality(n)=gate; errs(n)=nr;
end
if all(fit(1,:)==0),return;end
order=1;
if any(fit(2,:)>0) && isfinite(errs(2)) && isfinite(errs(1)) && ((quality(2)&&~quality(1)) || errs(2)<0.9*errs(1)),order=2;end
m=fit(order,:); fast=quality(order);
end
function m=fitModel(x,y,n)
% Fit positive R and tau in bounded log space. Weight each sampled time equally.
[~,~,g]=unique(x); counts=accumarray(g,1); wt=1./counts(g); wt=wt/sum(wt);
r=median(y); loR=max(1e-8,r*1e-4); hiR=max(r*10,loR*10);
loT=max(1e-6,min(x)/20); hiT=max(loT*100,max(x)*20);
if n==1, lo=log([loR loR loT]); hi=log([hiR hiR hiT]); else, lo=log([loR loR loT loR loT]); hi=log([hiR hiR hiT hiR hiT]);end
best=Inf;m=nan(1,5);
for j=1:4
    tt=10^(log10(min(x))+(j-1)/3*(log10(max(x))-log10(min(x))));
    if n==1, initial=[0.7*r 0.3*r tt]; else, initial=[0.6*r 0.2*r tt/4 0.2*r tt*4]; end
    z=log(initial); z=max(lo+1e-6,min(hi-1e-6,z));
    u=log((z-lo)./(hi-z));
    opt=optimset('Display','off','MaxIter',1000,'MaxFunEvals',2500,'TolX',1e-6,'TolFun',1e-10);
    [u,val]=fminsearch(@(v) loss(v,lo,hi,x,y,wt,n,r),u,opt);
    if isfinite(val)&&val<best, best=val;m=decode(u,lo,hi,n);end
end
end
function z=loss(u,lo,hi,x,y,wt,n,r)
f=decode(u,lo,hi,n); e=(stepR(f,x)-y)/r; z=sum(wt.*e.^2);
end
function f=decode(u,lo,hi,n)
v=exp(lo+(hi-lo)./(1+exp(-max(-50,min(50,u)))));
if n==1, f=[v 0 1]; else, f=v; if f(3)>f(5), f=f([1 4 5 2 3]); end,end
end
function y=stepR(m,x)
if size(m,1)>1, assert(isscalar(x)); y=m(:,1)+m(:,2).*(-expm1(-x./m(:,3)))+m(:,4).*(-expm1(-x./m(:,5)));
else, y=m(1)+m(2)*(-expm1(-x/m(3)))+m(4)*(-expm1(-x/m(5)));end
end
function A=scenario(name,basis,m,L,ids)
A=struct('name',name,'basis',basis,'m',m,'L',L,'ids',ids(:));
end
function [T,met]=simulate(A,c,mode,w,fac,Iref)
E=c.Ns*c.OCV; m=A.m; L=A.L(:); R0=c.Ns*m(:,1)/1000+c.Rwire; R1=c.Ns*m(:,2)/1000; R2=c.Ns*m(:,4)/1000; tau1=m(:,3); tau2=m(:,5);
assert(all(R0>0 & L>0 & tau1>0 & tau2>0));
if w==0, breaks=[0 c.tStart c.tStart+c.tRamp c.tEnd];
else, breaks=[0 c.tStart c.tStart+c.tEdge c.tStart+c.tPulse c.tStart+c.tPulse+c.tEdge c.tEnd];end
assert(all(diff(breaks)>0),'Invalid waveform times');
if mode==1, y0=zeros(18,1); amp=Iref*fac; else, y0=[zeros(18,1);E]; amp=c.P*fac; end
opts=odeset('RelTol',1e-7,'AbsTol',1e-8,'MaxStep',c.dt*5);
if mode==2, opts=odeset(opts,'Events',@(t,y) busEvent(t,y,E)); end
allT=[]; allY=[];
for k=1:numel(breaks)-1
    a=breaks(k); b=breaks(k+1); mid=(a+b)/2;
    tt=linspace(a,b,max(2,ceil((b-a)/c.dt)+1));
    % Evaluate derivative on the interior side of each segment boundary.
    rhs=@(t,y) dyn(t,y,mode,w,amp,c,E,R0,R1,tau1,R2,tau2,L,a,b,mid);
    [ts,ys]=ode15s(rhs,tt,y0,opts);
    assert(abs(ts(end)-b)<1e-9,'Bus voltage outside safe numerical domain / integration incomplete');
    y0=ys(end,:)'; if k>1,ts=ts(2:end);ys=ys(2:end,:);end
    allT=[allT;ts];allY=[allY;ys]; %#ok<AGROW>
end
I=allY(:,1:6); V1=allY(:,7:12); V2=allY(:,13:18); It=sum(I,2);
N=numel(allT); bus=zeros(N,1); loadI=bus; ref=bus;
for k=1:N
    [ref(k),slope]=waveform(allT(k),w,amp,c);
    if mode==1, bus(k)=(sum((E-R0.*I(k,:)'-V1(k,:)'-V2(k,:)')./L)-slope)/sum(1./L);loadI(k)=It(k);
    else,bus(k)=allY(k,19);loadI(k)=ref(k)/bus(k);end
end
assert(all(isfinite(allY(:))) && all(isfinite(bus)) && all(bus>0),'Nonphysical bus or nonfinite result');
spread=max(I,[],2)-min(I,[],2); [pk,lin]=max(I(:)); [~,rid]=ind2sub(size(I),lin); [sp,ix]=max(spread);
constraint=NaN; if mode==1,constraint=max(abs(It-ref));assert(constraint<0.1,'Imposed current constraint exceeds 0.1 A');end
% Energy identity for the modeled network (not validation against measurement).
source=E*It; load=bus.*loadI; lossP=sum(I.^2.*R0',2); stored=0.5*sum(I.^2.*L',2);
for j=1:6
    if R1(j)>0,lossP=lossP+V1(:,j).^2/R1(j);stored=stored+0.5*tau1(j)/R1(j)*V1(:,j).^2;end
    if R2(j)>0,lossP=lossP+V2(:,j).^2/R2(j);stored=stored+0.5*tau2(j)/R2(j)*V2(:,j).^2;end
end
if mode==2,stored=stored+0.5*c.Cdc*(bus-E).*(bus+E);end
energy=trapz(allT,source-load-lossP)-(stored(end)-stored(1));
res=100*abs(energy)/max(1,trapz(allT,abs(source))+abs(stored(end)-stored(1)));
assert(res<2,'Energy balance residual exceeds 2 percent; refine dt and rerun');
met=[pk,rid,sp,1000*(allT(ix)-c.tStart),min(I(:)),interp1(allT,spread,c.tStart+0.010),interp1(allT,spread,c.tStart+0.020),max(It),min(bus),max(bus),constraint,res];
T=array2table([1000*(allT-c.tStart),I,It,loadI,bus,bus.*loadI,spread,ref], 'VariableNames',{'TimeFromStart_ms','Rack1_A','Rack2_A','Rack3_A','Rack4_A','Rack5_A','Rack6_A','TotalBattery_A','Load_A','Bus_V','Load_W','Spread_A','Command_A_or_W'});
end
function dy=dyn(t,y,mode,w,amp,c,E,R0,R1,tau1,R2,tau2,L,a,b,mid)
I=y(1:6); v1=y(7:12);v2=y(13:18);
[ref,~]=waveform(t,w,amp,c); [~,slope]=waveform(mid,w,amp,c); %#ok<INUSD>
% For imposed current mode, slope is constant within each piecewise-linear segment.
if mode==1,V=(sum((E-R0.*I-v1-v2)./L)-slope)/sum(1./L);else,V=y(19);end
z=(E-R0.*I-v1-v2-V)./L;
dy=[z;(R1.*I-v1)./tau1;(R2.*I-v2)./tau2];
if mode==2,dy=[dy;(sum(I)-ref/max(V,0.1*E))/c.Cdc];end
end
function [v,d]=waveform(t,w,amp,c)
u=t-c.tStart;v=0;d=0;
if u<0,return;end
if w==0
    if u<c.tRamp,v=amp*u/c.tRamp;d=amp/c.tRamp;else,v=amp;end
else
    if u<c.tEdge,v=amp*u/c.tEdge;d=amp/c.tEdge;
    elseif u<c.tPulse,v=amp;
    elseif u<c.tPulse+c.tEdge,v=amp*(1-(u-c.tPulse)/c.tEdge);d=-amp/c.tEdge;end
end
end
function [value,isterminal,direction]=busEvent(~,y,E)
value=[y(19)-0.5*E;1.5*E-y(19)];isterminal=[1;1];direction=[-1;-1];
end
function plotSim(T,tag,basis,out)
f=figure('Visible','off','Color','w','Position',[100 100 1050 800]);cl=onCleanup(@()close(f)); %#ok<NASGU>
subplot(3,1,1);plot(T.TimeFromStart_ms,T{:,2:7},'LineWidth',1.1);grid on;ylabel('Rack current (A)');legend('R1','R2','R3','R4','R5','R6','Location','best');title(strrep(tag,'_',' '));
subplot(3,1,2);plot(T.TimeFromStart_ms,T.Spread_A,'LineWidth',1.4);grid on;ylabel('Max - min (A)');title(strrep(basis,'_',' '));
subplot(3,1,3);plot(T.TimeFromStart_ms,T.Bus_V,'LineWidth',1.2);grid on;ylabel('DC bus (V)');xlabel('Time from command start (ms)');
print(f,fullfile(out,'FIGURES',[tag '.png']),'-dpng','-r130');
end
function plotDCIR(D,S,M,c,out)
f=figure('Visible','off','Color','w','Position',[100 100 1050 650]);cl=onCleanup(@()close(f)); %#ok<NASGU>
hold on; col=lines(size(M,1));
for k=1:size(M,1)
    a=S.CellIndex==k & S.Direction_ChargePos<0 & abs(abs(S.PlateauCurrent_A)-c.Iref)<=c.Iband;
    b=D.CellIndex==k & ismember(D.PulseID,S.PulseID(a)) & D.LocalDCIRValid;
    semilogx(D.Target_ms(b),D.ApparentDCIR_mOhm(b),'.','Color',col(k,:),'HandleVisibility','off');
    if all(isfinite(M(k,:))),t=logspace(-4,log10(60),200)';semilogx(t*1000,stepR(M(k,:),t),'-','Color',col(k,:),'DisplayName',sprintf('CELL %03d fit',k));end
end
set(gca,'XScale','log');grid on; xlabel('Time (ms)');ylabel('Apparent DCIR (mOhm)');title('Near-target local DCIR points (may include uncertain edges); ECM extrapolation not validated');
if any(all(isfinite(M),2)),legend('show','Location','best');end
print(f,fullfile(out,'FIGURES','CELL_DCIR_AND_FITS.png'),'-dpng','-r150');
end
function [S,D,X,q]=extractOne(filePath,exportTrace,OCVtarget,OCVband,Iref,Imin,Irest,Tmin,Tmax,preSec,postSec,targetMs,maxGap)
try, sh = cellstr(sheetnames(filePath)); catch, [~,sh] = xlsfinfo(filePath); end
raw = sh(~cellfun('isempty',regexpi(sh,'^Channel[-_ ]')));
assert(~isempty(raw),'No Channel-* raw data sheet found; check workbook format.');
A = zeros(0,10);
channel=regexprep(raw,'_[0-9]+$','');
assert(numel(unique(channel))==1,'Multiple channels found; split workbook into one cell per file.');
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
