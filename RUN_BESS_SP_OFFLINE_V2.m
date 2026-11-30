function out=RUN_BESS_SP_OFFLINE_V2(folderPath, quick)
% V2, MATLAB R2019b+ base MATLAB. Offline engineering screening only.
% Source sign Arbin positive charge; simulation positive discharge.
if nargin<1 || isempty(folderPath)
    folderPath=uigetdir(pwd,'Select Single Pulse data folder');
    if isequal(folderPath,0),out='';return;end
end
if nargin<2,quick=false;end
if strcmp(char(folderPath),'__SELFTEST__'),selftestV2;out='SELFTEST_PASS';return;end
c.Ns=416;c.Nrack=6;c.OCV=3.332;c.P=1.25e6;c.DCIR=0.337;
c.OCVband=.030;c.Iref=153;c.Iband=.30*c.Iref;c.Imin=50;
c.temp=25;c.tempBand=3;c.restMin=5;c.restDriftMax=.002;
c.tRamp=.010;c.tPulse=.010;c.tEdge=.0001;c.tStart=.002;c.tEnd=.040;c.dt=1e-5;
c.L=10e-6;c.Cdc=.010;c.Rwire=0;c.tol=.10;
c.r0fraction=.65;c.tauFast=.002;c.tauSlow=.1; % assumed for sensitivity, NOT fitted
c.tauGrid=unique([logspace(-4,2,19),.002,.005,.02,.05]);
c.profileFractions=[.2 .35 .5 .65 .8 .95]; % conditional R0/R10 anchor grid, not physical bounds
c.edgeFractions=[0 .5 1]; % switch at left, middle, right of unobserved phase-transition interval
c.fitLimit=.10;c.Nmc=2000;c.thresholds=[30 50 75 100 150];
c.r0Tol=[.03 .05 .10 .20 .30];c.edgeMs=[.1 .5 1 5 10];
c.LuH=[1 5 10 20 50 100];c.CmF=[1 5 10 20 50];c.ocvSpread_mV=[0 1 2 5 10];
if quick,c.Nmc=100;c.tauGrid=[.001 .01 .1 1 10];c.profileFractions=[.35 .65 .95];end
assert(isfolder(folderPath));assert(c.L>0 && c.Cdc>0 && c.Rwire>=0);
F=[dir(fullfile(folderPath,'*.xlsx'));dir(fullfile(folderPath,'*.xls'));dir(fullfile(folderPath,'*.xlsm'))];
F=F(~[F.isdir]);names={F.name}';keep=~strncmp(names,'~$',2);F=F(keep);names=names(keep);
sp=~cellfun('isempty',regexpi(names,'(^|[_ -])SP([_. -]|$)|single.?pulse'));
if any(sp),F=F(sp);names=names(sp);end
assert(~isempty(F),'No Excel files found');[~,ix]=sort(lower(string(names)));F=F(ix);names=names(ix);
out=fullfile(folderPath,['BESS_OFFLINE_V2_' datestr(now,'yyyymmdd_HHMMSS_FFF')]);
assert(~isfolder(out));mkdir(out);mkdir(fullfile(out,'FIGURES'));mkdir(fullfile(out,'SIM'));
save(fullfile(out,'CONFIG.mat'),'c','quick');
fid=fopen(fullfile(out,'REPORT.txt'),'w');assert(fid>=0);cl=onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'BESS OFFLINE V2 | ENGINEERING SCREENING ONLY | quick=%d\n',quick);
fprintf(fid,'416S1P x 6; OCV %.3f V/cell; DC-side power %.0f W; source charge-positive.\n',c.OCV,c.P);
fprintf(fid,'No measured PCS waveform/L/Cdc/rack mapping. Sensitivity scenarios are conditional, not measured or guaranteed bounds.\n');
fprintf(fid,'Full waveform fit: linear measured current between samples, three unobserved transition timings; zero differential polarization at last pre-pulse rest sample (assumption); neglect OCV drift during pulse.\n');
fprintf(fid,'Whole-pulse deterministic holdout screening (no final test after selection); fit nonnegative R with fixed log-grid taus; profile R0; voltage error normalized per pulse; grid envelope is NOT confidence interval.\n');
fprintf(fid,'DCIR 0.337 mOhm timing unknown; assumed sweep anchor uses R(10s) by convention. Measured R10 used only in explicitly labeled cases.\n');
fprintf(fid,'L %.3g H Cdc %.3g F Rwire %.3g ohm assumed. OCV mismatch scenarios start at modeled circulating steady state.\n',c.L,c.Cdc,c.Rwire);
fprintf(fid,'Near band %.1f-%.1f A discharge; OCV +/- %.3f V; temp %.1f +/-%.1f C; pre-rest >=%.1f s; drift <=%.3f V. Missing temperature flagged.\n',c.Iref-c.Iband,c.Iref+c.Iband,c.OCVband,c.temp,c.tempBand,c.restMin,c.restDriftMax);
writetable(table((1:numel(F))',string(names),'VariableNames',{'CellIndex','Workbook_LOCAL_ONLY'}),fullfile(out,'LOCAL_CELL_MAP.csv'));
ms=[.1 .2 .5 1 2 5 10 20 50 100 200 500 1000 2000 5000 10000 30000 60000];gap=max(.0002,.2*ms/1000);gap(ms>=1)=max(.0012,gap(ms>=1));
Sall=zeros(0,24);Dall=zeros(0,12);Q=nan(numel(F),10);err=strings(numel(F),1);
fits=zeros(0,19);split=zeros(0,4);r10=nan(numel(F),1);chosen=nan(numel(F),5);ranges=nan(numel(F),7);candidateModels=cell(numel(F),1);selectedEdge=nan(numel(F),1);
for k=1:numel(F)
    fprintf('CELL_%03d (%d/%d)\n',k,k,numel(F));Q(k,1:2)=[k 0];
    try
        [S,D,X,q]=extractOne(fullfile(folderPath,F(k).name),true,c.OCV,c.OCVband,c.Iref,c.Imin,5,.1,180,60,60,ms,gap);
        Sall=[Sall;repmat(k,size(S,1),1),S];Dall=[Dall;repmat(k,size(D,1),1),D]; %#ok<AGROW>
        base=S(:,15)>=c.restMin & abs(S(:,20))<=c.restDriftMax & (~isfinite(S(:,6)) | abs(S(:,6)-c.temp)<=c.tempBand);
        near=base & S(:,2)<0 & abs(abs(S(:,3))-c.Iref)<=c.Iband;
        % Strictly eligible late-time points, same uncertainty rule as V1.
        v=[];fast=0;
        for j=find(near)'
            u=max([S(j,9),S(j,8),S(j,13),abs(S(j,19)),.02]);
            d=D(D(:,1)==S(j,1) & ismember(D(:,7),[1 2]) & D(:,3)>0,:);
            if isfinite(u),d=d(d(:,2)>=10*u,:);else,d=zeros(0,11);end
            v=[v;d(d(:,2)==10000,3)];fast=fast+any(d(:,2)==10); %#ok<AGROW>
        end
        if ~isempty(v),r10(k)=median(v);end
        Q(k,:)=[k 1 q size(S,1) sum(near) fast sum(base & ~isfinite(S(:,6)))];
        groups={S(near,1),S(base & S(:,2)<0,1),S(base & S(:,2)>0,1)};
        for g=1:3
            ids=groups{g};if numel(ids)<3,continue;end
            [rows,sp,mm]=fitGroup(X,ids,c,k,g,D,S);
            fits=[fits;rows];split=[split;sp]; %#ok<AGROW>
            if g==1 && ~isempty(mm)
                candidateModels{k}=mm;
                % Conditional representative among screened candidates; prefer free midpoint fit.
                % Holdout is a screening set, NOT a separate final test after selection.
                z=find(rows(:,18)==1 & rows(:,5)==0 & rows(:,3)==.5);
                if isempty(z),z=find(rows(:,18)==1);end
                if ~isempty(z)
                    [~,i]=min(rows(z,11)+.005*(rows(z,4)-1));chosen(k,:)=rows(z(i),6:10);selectedEdge(k)=rows(z(i),3);
                    try,exportFitTrace(X,sp,chosen(k,:),selectedEdge(k),k,out);catch ME,fprintf(fid,'Fit trace cell %d: %s\n',k,ME.message);end
                end
                good=rows(rows(:,18)==1,:);
                if ~isempty(good)
                    r0=good(:,6);r10ms=stepRmany(good(:,6:10),.010);
                    ranges(k,:)=[size(good,1),min(r0),max(r0),min(r10ms),max(r10ms),min(good(:,12)),max(good(:,12))];
                end
            end
        end
        fprintf('  near=%d; strict 10ms=%d; near fit candidates=%d\n',sum(near),fast,size(candidateModels{k},1));
    catch ME
        Q(k,2)=0;chosen(k,:)=NaN;selectedEdge(k)=NaN;r10(k)=NaN;ranges(k,:)=NaN;candidateModels{k}=[];err(k)=string(ME.identifier)+": "+string(ME.message);fprintf('  FAILED see LOCAL_ERRORS.csv\n');
    end
end
S=array2table(Sall,'VariableNames',{'CellIndex','PulseID','Direction_ChargePos','PlateauCurrent_A','PrePulseVoltage_V','PrePulseCurrent_A','TemperatureMean_C','MeasuredDuration_s','FirstStepTime_ms','GapBeforeFirst_ms','SamplesFirst10ms','MedianDtFirst10ms_ms','MaxDtFirst10ms_ms','FirstMeasured90pct_ms','DuplicateTimeRows','PreRestObserved_s','PostRestObserved_s','LastStepTime_ms','PulseSamples','NominalOriginAfterLastRest_ms','PreRestVoltageDrift_V','AbsDistanceTo153A_A','AbsDistanceToTargetOCV_V','AbsCurrentChangeApprox_A'});
D=array2table(Dall,'VariableNames',{'CellIndex','PulseID','Target_ms','ApparentDCIR_mOhm','Current_A','DeltaVoltage_V','BracketGap_ms','Status','LeftSample_ms','RightSample_ms','FirstStepTime_ms','GapBeforeFirst_ms'});
writetable(S,fullfile(out,'PULSE_SUMMARY.csv'));writetable(D,fullfile(out,'DCIR_TIME.csv'));
writetable(array2table(Q,'VariableNames',{'CellIndex','Processed','InputRows','NumericRows','DroppedRows','DuplicateTimeIntervals','SelectedPulses','NearEligiblePulses','FastTimingPulses','MissingTempEligiblePulses'}),fullfile(out,'CELL_QUALITY.csv'));
writetable(table((1:numel(F))',err,'VariableNames',{'CellIndex','Error_LOCAL_ONLY'}),fullfile(out,'LOCAL_ERRORS.csv'));
FT=array2table(fits,'VariableNames',{'CellIndex','Group','EdgeFraction','OrderRC','FixedR0_fraction','R0_mOhm','R1_mOhm','Tau1_s','R2_mOhm','Tau2_s','TrainNRMSE','HoldoutNRMSE','TrainPulses','HoldoutPulses','TrainRMSE_mV','HoldoutRMSE_mV','R10Anchor_mOhm','FitScreen','MeasuredR10Anchor'});
FT.R10ms_model_mOhm=stepRmany(fits(:,6:10),.010);FT.R10s_model_mOhm=stepRmany(fits(:,6:10),10);
FT.C1_F=1000*FT.Tau1_s./FT.R1_mOhm;FT.C2_F=1000*FT.Tau2_s./FT.R2_mOhm;FT.C1_F(FT.R1_mOhm==0)=NaN;FT.C2_F(FT.R2_mOhm==0)=NaN;
FT.Rsum_mOhm=FT.R0_mOhm+FT.R1_mOhm+FT.R2_mOhm;
writetable(FT,fullfile(out,'ECM_CANDIDATES.csv'));writetable(array2table(split,'VariableNames',{'CellIndex','Group','PulseID','IsHoldout'}),fullfile(out,'FIT_SPLIT.csv'));
RT=array2table([(1:numel(F))',r10,ranges,chosen,selectedEdge,Q(:,9)],'VariableNames',{'CellIndex','MeasuredR10s_mOhm','ScreenedCandidates','R0min_mOhm','R0max_mOhm','R10msMin_mOhm','R10msMax_mOhm','HoldoutNRMSEmin','HoldoutNRMSEmax','SelectedR0_mOhm','SelectedR1_mOhm','SelectedTau1_s','SelectedR2_mOhm','SelectedTau2_s','SelectedEdgeFraction','Strict10msPulses'});
writetable(RT,fullfile(out,'CELL_MODEL_RANGES.csv'));
fprintf(fid,'\nProcessed %d/%d; near-target screened fits %d cells; strict 10ms timing %d cells.\n',sum(Q(:,2)==1),numel(F),sum(all(isfinite(chosen),2)),sum(Q(:,9)>0));
fprintf(fid,'Group 1 near discharge (primary), 2 broad discharge, 3 broad charge (diagnostic only). Group overlap intentional; not independent datasets across groups.\n');
fprintf(fid,'No fast-identification PASS claimed by V2; even strict timing support does not prove R0 identification.\n');
v=r10(isfinite(r10));if ~isempty(v),fprintf(fid,'Measured R10s: cells=%d mean=%.6g mOhm, range/mean=%.4g %%\n',numel(v),mean(v),100*(max(v)-min(v))/mean(v));end
save(fullfile(out,'CELL_MODELS.mat'),'chosen','selectedEdge','candidateModels','r10','c');
try,plotFits(RT,out);catch ME,fprintf(fid,'Fit plot error: %s\n',ME.message);end
%% Sensitivity and conditional data-derived cases
[A,J]=buildCases(c,chosen,candidateModels,r10,quick);
% J case metadata: mode 1 imposed battery current / mode 2 PCS power, w 0 ramp-hold / 1 pulse
rows=cell(0,22);params=zeros(0,10);thresholdRows=zeros(0,5);
E=c.Ns*c.OCV;r=c.Ns*c.DCIR/1000*[.9;1;1;1;1;1.1]+c.Rwire;Req=1/sum(1./r);V=(E+sqrt(E^2-4*Req*c.P))/2;Iref=c.P/V;
fprintf(fid,'Static reference DCIR proxy +/-10%%: Vdc %.6f V, total %.6f A, spread %.6f A\n',V,Iref,(E-V)*(max(1./r)-min(1./r)));
for j=1:numel(A)
    a=A(j);cc=c;cc.tEdge=J(j,3)/1000;cc.tRamp=J(j,3)/1000;cc.Cdc=J(j,4)/1000;mode=J(j,1);w=J(j,2);fac=J(j,5);
    id=sprintf('CASE_%03d',j);fprintf('SIM %d/%d %s\n',j,numel(A),a.name);
    params=[params;repmat(j,6,1),(1:6)',a.m,a.L,a.E,a.ids]; %#ok<AGROW>
    try
        [T,m,thr]=simV2(a,cc,mode,w,fac,Iref);
        rows(end+1,:)=[{j,a.name,a.basis,mode,w,J(j,3),J(j,4),fac,'COMPLETE'},num2cell(m)]; %#ok<AGROW>
        thresholdRows=[thresholdRows;repmat(j,size(thr,1),1),thr]; %#ok<AGROW>
        if J(j,6)==1
            writetable(T,fullfile(out,'SIM',[id '.csv']));
            try,plotSimV2(T,id,a.name,out);catch ME,fprintf(fid,'Plot %s failed: %s\n',id,ME.message);end
        end
    catch ME
        rows(end+1,:)=[{j,a.name,a.basis,mode,w,J(j,3),J(j,4),fac,'FAILED'},num2cell(nan(1,13))]; %#ok<AGROW>
        fprintf(fid,'FAILED %s %s: %s\n',id,a.name,ME.message);
    end
end
ST=cell2table(rows,'VariableNames',{'CaseID','Scenario','Basis','DriverMode','WaveformMode','Edge_ms','Cdc_mF','Amplitude','Status','PeakRack_A','PeakSpread_A','SpreadTime_ms','MinRack_A','SpreadAt10ms_A','SpreadAt20ms_A','PeakTotal_A','MinBus_V','MaxBus_V','CurrentConstraintError_A','EnergyResidual_pct','PeakAfterFall_A','InitialSpread_A'});
writetable(ST,fullfile(out,'SIMULATION_SUMMARY.csv'));
writetable(array2table(params,'VariableNames',{'CaseID','Rack','R0cell_mOhm','R1cell_mOhm','Tau1_s','R2cell_mOhm','Tau2_s','Lrack_H','OCVrack_V','CellIndex'}),fullfile(out,'RACK_PARAMETERS.csv'));
writetable(array2table(thresholdRows,'VariableNames',{'CaseID','Threshold_A','TotalAbove_ms','LongestAbove_ms','FirstAbove_ms'}),fullfile(out,'THRESHOLD_SCREEN.csv'));
fprintf(fid,'Simulation complete %d/%d; all peaks sampled %.3f ms; pulse falling edge starts at 10ms; Mode1 imposed battery current, Mode2 PCS P/V+Cdc; mode 0 waveform ramp-hold, 1 pulse.\n',sum(strcmp(ST.Status,'COMPLETE')),height(ST),c.dt*1000);
fprintf(fid,'\nKEY CASES: PCS power driver, rated amplitude; spread peak/time/min rack/spread10ms.\n');
for j=find(ST.DriverMode==2 & ST.Amplitude==1 & ismember(ST.Scenario,{'R_EQUAL','R_PM10','ECM_SCALED_PM10','DYNAMIC_PM10','DYNAMIC_PM10_L','MEASURED_R10_STATIC_PROXY','FIT_REPRESENTATIVE','FIT_MIXED_PROFILE_EXTREMES'}))'
    fprintf(fid,'%s W%d %s | %.3f A at %.3f ms | min %.3f A | 10ms %.3f A\n',ST.Scenario{j},ST.WaveformMode(j),ST.Status{j},ST.PeakSpread_A(j),ST.SpreadTime_ms(j),ST.MinRack_A(j),ST.SpreadAt10ms_A(j));
end
try,makeMaps(ST,out,c);catch ME,fprintf(fid,'Sensitivity plot failed: %s\n',ME.message);end
try,mcStatic(r10,chosen,candidateModels,c,out,fid);catch ME,fprintf(fid,'Monte Carlo failed: %s\n',ME.message);end
% Numerical refinement, selected representative baseline pulse and ramp (not all cases).
qa=zeros(0,5);
for j=find(J(:,6)==1 & J(:,1)==2 & J(:,5)==1)'
    if ~any(strcmp(A(j).name,{'R_PM10','DYNAMIC_PM10_L'})),continue;end
    idx=find(ST.CaseID==j & strcmp(ST.Status,'COMPLETE'),1);if isempty(idx),continue;end
    cc=c;cc.dt=c.dt/2;cc.tEdge=J(j,3)/1000;cc.tRamp=cc.tEdge;cc.Cdc=J(j,4)/1000;
    try,[~,m]=simV2(A(j),cc,J(j,1),J(j,2),J(j,5),Iref);
        old=ST.PeakSpread_A(idx);rel=100*abs(m(2)-old)/max(1,abs(m(2)));qa(end+1,:)=[j old m(2) rel rel<=1]; %#ok<AGROW>
    catch ME,fprintf(fid,'Refinement case %d failed: %s\n',j,ME.message);qa(end+1,:)=[j ST.PeakSpread_A(idx) NaN NaN 0];end %#ok<AGROW>
end
writetable(array2table(qa,'VariableNames',{'CaseID','Peak_dt_A','Peak_halfdt_A','Difference_pct','NumericalScreen'}),fullfile(out,'NUMERICAL_QA.csv'));
fprintf(fid,'Numerical refinement pass %d/%d (1%% peak spread agreement), not physical validation.\n',sum(qa(:,5)==1),size(qa,1));
fprintf(fid,'All outputs LOCAL. No uploads or auto ZIP. Do not use as a protection calibration or actual PCS peak prediction.\n');
fprintf('\nDONE: %s\n',out);disp(RT);disp(ST(ST.CaseID<=12,{'CaseID','Scenario','PeakSpread_A','SpreadTime_ms','MinRack_A'}));
end

function [rows,sp,mm]=fitGroup(X,ids,c,k,g,D,S)
% train and holdout by entire pulse. Three edge assumptions are separate fits.
rows=zeros(0,19);mm=zeros(0,5);ids=ids(:);hold=false(size(ids));hold(3:3:end)=true;
sp=[repmat([k g],numel(ids),1),ids,double(hold)];
% Grid anchor uses training pulses only, no holdout-derived parameters.
v=[];
for id=ids(~hold)'
    s=S(S(:,1)==id,:);u=max([s(9),s(8),s(13),abs(s(19)),.02]);
    if isfinite(u)&&10000>=10*u
        z=D(D(:,1)==id & D(:,2)==10000 & ismember(D(:,7),[1 2]) & D(:,3)>0,3);v=[v;z]; %#ok<AGROW>
    end
end
measured=~isempty(v);anchor=c.DCIR;if measured,anchor=median(v);end
for edge=c.edgeFractions
    trG=zeros(1+numel(c.tauGrid));vaG=trG;trh=zeros(size(trG,1),1);vah=trh;tryy=0;vayy=0;trRawG=trG;vaRawG=trG;trRawh=trh;vaRawh=trh;trRawyy=0;vaRawyy=0;nt=0;nv=0;
    for p=1:numel(ids)
        x=X(X(:,1)==ids(p),:);[F,y,w,scale]=pulseFeatures(x,c.tauGrid,edge);
        if isempty(y),continue;end
        % Weighted least squares normalized by each pulse's voltage swing.
        F=F/scale;y=y/scale;G=F'*(F.*w);h=F'*(y.*w);yy=sum(w.*y.^2);
        if hold(p),vaG=vaG+G;vah=vah+h;vayy=vayy+yy;vaRawG=vaRawG+G*scale^2;vaRawh=vaRawh+h*scale^2;vaRawyy=vaRawyy+yy*scale^2;nv=nv+1;
        else,trG=trG+G;trh=trh+h;tryy=tryy+yy;trRawG=trRawG+G*scale^2;trRawh=trRawh+h*scale^2;trRawyy=trRawyy+yy*scale^2;nt=nt+1;end
    end
    if nt<2 || nv<1,continue;end
    % free R0 and fixed R0 profiles. Fit each order using train only.
    for order=1:2
        for frac=[0 c.profileFractions]
            [m,best,ix,beta]=gridFit(trG,trh,tryy,c.tauGrid,order,frac*anchor);
            if isempty(ix),continue;end
            a=sqrt(max(0,best)/nt);b=sqrt(max(0,vayy-2*beta'*vah(ix)+beta'*vaG(ix,ix)*beta)/nv);
            ar=sqrt(max(0,trRawyy-2*beta'*trRawh(ix)+beta'*trRawG(ix,ix)*beta)/nt);
            br=sqrt(max(0,vaRawyy-2*beta'*vaRawh(ix)+beta'*vaRawG(ix,ix)*beta)/nv);
            pass=a<=c.fitLimit && b<=c.fitLimit && m(1)>1e-5 && all(isfinite(m));
            rows(end+1,:)=[k g edge order frac m a b nt nv ar br anchor pass measured]; %#ok<AGROW>
            if pass,mm(end+1,:)=m;end %#ok<AGROW>
        end
    end
end
end
function [F,y,w,scale,tGood,phaseGood]=pulseFeatures(x,tau,edge)
F=[];y=[];w=[];scale=NaN;tGood=[];phaseGood=[];if isempty(x),return;end
p=find(x(:,3)==1,1);if isempty(p)||p<2,return;end
x=x(p-1:end,:);t=x(:,2);phase=x(:,3);u=-x(:,4);y=-1000*x(:,5); % A, mV
if any(diff(t)<0)||any(~isfinite([t;u;y])),F=[];y=[];return;end
z=zeros(numel(t),numel(tau));
for j=2:numel(t)
    dt=t(j)-t(j-1);if dt<=0,z(j,:)=z(j-1,:);continue;end
    a=exp(-dt./tau);b=-expm1(-dt./tau);
    if phase(j)~=phase(j-1)
        % step at chosen fraction of the interval, no fabricated measured samples
        zmid=exp(-edge*dt./tau).*z(j-1,:)+(-expm1(-edge*dt./tau))*u(j-1);
        z(j,:)=exp(-(1-edge)*dt./tau).*zmid+(-expm1(-(1-edge)*dt./tau))*u(j);
    else
        q=dt./tau;f=1-b./q;small=q<1e-4;f(small)=q(small)/2-q(small).^2/6+q(small).^3/24;
        z(j,:)=a.*z(j-1,:)+b*u(j-1)+f*(u(j)-u(j-1));
    end
end
F=[u,z];dups=[false;diff(t)==0] | [diff(t)==0;false];good=phase>0 & ~dups;
if sum(good)<6,F=[];y=[];return;end
% Equal pulse weight; equal weight across occupied log-time bins per phase.
% Limit oversampling of a particular interval. Active and relaxation both retained.
phaseTime=zeros(size(t));
for a=1:2,ix=find(phase==a);if ~isempty(ix),phaseTime(ix)=max(1e-5,t(ix)-t(ix(1)));end,end
bins=phase*100+floor(4*log10(max(1e-5,phaseTime)));[~,~,ig]=unique(bins(good));n=accumarray(ig,1);w=1./n(ig);w=w/sum(w);
tGood=t(good);phaseGood=phase(good);F=F(good,:);y=y(good);scale=max(5,max(abs(y))); % mV, normalization floor
end
function exportFitTrace(X,split,m,edge,k,out)
R=zeros(0,7);
for i=1:size(split,1)
    id=split(i,3);[F,y,~,~,t,phase]=pulseFeatures(X(X(:,1)==id,:),[m(3),m(5)],edge);
    if isempty(y),continue;end
    yh=F*[m(1);m(2);m(4)];R=[R;repmat([id,split(i,4)],numel(y),1),t,phase,F(:,1),y,yh]; %#ok<AGROW>
end
T=array2table(R,'VariableNames',{'PulseID','IsHoldout','NominalTime_s','Phase','DeltaDischargeCurrent_A','MeasuredDrop_mV','PredictedDrop_mV'});
writetable(T,fullfile(out,sprintf('CELL_%03d_FIT_TRACE_LOCAL.csv',k)));
if any(T.IsHoldout)
    id=T.PulseID(find(T.IsHoldout,1));z=T.PulseID==id;
    f=figure('Visible','off','Color','w');cl=onCleanup(@()close(f)); %#ok<NASGU>
    subplot(2,1,1);plot(T.NominalTime_s(z),T.DeltaDischargeCurrent_A(z),'.-');grid on;ylabel('Current change A');title(sprintf('Cell %03d screened holdout pulse %d',k,id));
    subplot(2,1,2);plot(T.NominalTime_s(z),T.MeasuredDrop_mV(z),'k.');hold on;plot(T.NominalTime_s(z),T.PredictedDrop_mV(z),'r-');grid on;legend('Measured','Model');xlabel('Nominal step time s');ylabel('Voltage drop mV');
    print(f,fullfile(out,'FIGURES',sprintf('CELL_%03d_FIT.png',k)),'-dpng','-r120');
end
end
function [m,best,ix,beta]=gridFit(G,h,yy,tau,ord,fixed)
m=nan(1,5);best=Inf;ix=[];beta=[];n=numel(tau);
for a=1:n
    if ord==1,bb=0;else,bb=a+1:n;end
    for b=bb
        if b==0,j=[1 a+1];else,j=[1 a+1 b+1];end
        [v,loss]=smallNNLS(G(j,j),h(j),yy,fixed);
        if loss<best
            best=loss;ix=j;beta=v;
            if b==0,m=[v(1) v(2) tau(a) 0 1];else,m=[v(1) v(2) tau(a) v(3) tau(b)];end
        end
    end
end
end
function [vbest,best]=smallNNLS(G,h,yy,fixed)
% Enumerate active subsets (<=3 variables); no optimization toolbox.
n=numel(h);best=Inf;vbest=zeros(n,1);
if fixed>0,free=2:n;else,free=1:n;end
for mask=0:2^numel(free)-1
    ix=free(logical(bitget(mask,1:numel(free))));v=zeros(n,1);
    if fixed>0,v(1)=fixed;end
    if ~isempty(ix)
        H=G(ix,ix);b=h(ix)-G(ix,:)*v;
        if rcond(H)>1e-10,v(ix)=H\b;else,v(ix)=pinv(H)*b;end
    end
    if any(v< -1e-9)||any(~isfinite(v)),continue;end
    v=max(0,v);loss=max(0,yy-2*v'*h+v'*G*v);
    if loss<best,best=loss;vbest=v;end
end
end
function r=stepRmany(m,t)
r=m(:,1)+m(:,2).*(-expm1(-t./m(:,3)))+m(:,4).*(-expm1(-t./m(:,5)));
end
function [A,J]=buildCases(c,chosen,candidates,r10,quick)
A=struct('name',{},'basis',{},'m',{},'L',{},'E',{},'ids',{});J=zeros(0,6);
E=c.Ns*c.OCV*ones(6,1);L=c.L*ones(6,1);ids=zeros(6,1);r=c.DCIR;
a=[.9;1;1;1;1;1.1];mR=repmat([r 0 1 0 1],6,1);
m0=makeECM(r*ones(6,1),r*c.r0fraction*ones(6,1),c.tauFast*ones(6,1),c.tauSlow*ones(6,1));
M=m0;M(:,[1 2 4])=M(:,[1 2 4]).*a;
frac=[.45;.55;.60;.65;.70;.85];mD=makeECM(r*a,r*a.*frac,linspace(.001,.004,6)',c.tauSlow*ones(6,1));Ld=c.L*[.5;.75;1;1;1.25;2];
base={mk('R_EQUAL','ASSUMED_R_PROXY',mR,L,E,ids),mk('R_PM10','ASSUMED_R_PROXY',mR.*[a ones(6,4)],L,E,ids), ...
      mk('ECM_SCALED_PM10','ASSUMED_PROPORTIONAL_ECM',M,L,E,ids),mk('DYNAMIC_PM10','ASSUMED_R10_AND_FAST_FRACTIONS',mD,L,E,ids), ...
      mk('DYNAMIC_PM10_L','ASSUMED_R10_FAST_FRACTIONS_AND_L',mD,Ld,E,ids)};
for j=1:numel(base)
    for mode=1:2
        A(end+1)=base{j};J(end+1,:)=[mode 0 10 c.Cdc*1000 1 1]; %#ok<AGROW>
        A(end+1)=base{j};J(end+1,:)=[mode 1 .1 c.Cdc*1000 1 1]; %#ok<AGROW>
        A(end+1)=base{j};J(end+1,:)=[mode 1 .1 c.Cdc*1000 1.5 1]; %#ok<AGROW>
    end
end
if quick,tols=[.03 .1 .3];edges=[.1 1 10];ls=[1 10 100];caps=[1 10 50];os=[0 2 10];else,tols=c.r0Tol;edges=c.edgeMs;ls=c.LuH;caps=c.CmF;os=c.ocvSpread_mV;end
% Isolate R0 spread at fixed R(10s); compensation through RC (hypothesis).
for tol=tols
    m=makeECM(r*ones(6,1),r*c.r0fraction*[1-tol;1;1;1;1;1+tol],c.tauFast*ones(6,1),c.tauSlow*ones(6,1));
    for ed=edges
        for w=0:1
            A(end+1)=mk(sprintf('R0_SWEEP_%02d',round(100*tol)),'ASSUMED_R0_TOL_AT_FIXED_R10',m,L,E,ids);J(end+1,:)=[2 w ed c.Cdc*1000 1 0]; %#ok<AGROW>
        end
    end
end
% L: rack pattern .5 to 2 times base. Change only L; keep dynamic cell baseline fixed.
for l=ls
    for w=0:1
        A(end+1)=mk(sprintf('L_SWEEP_%g',l),'ASSUMED_DYNAMIC_ECM_AND_L',mD,l*1e-6*[.5;.75;1;1;1.25;2],E,ids);J(end+1,:)=[2 w (10*(w==0)+.1*(w==1)) c.Cdc*1000 1 0]; %#ok<AGROW>
    end
end
for cap=caps
    for w=0:1
        A(end+1)=mk(sprintf('CDC_SWEEP_%g',cap),'ASSUMED_DYNAMIC_ECM_AND_L',mD,Ld,E,ids);J(end+1,:)=[2 w (10*(w==0)+.1*(w==1)) cap 1 0]; %#ok<AGROW>
    end
end
% OCV spread refers to MAX-MIN per cell-equivalent, not +/-.
for d=os
    ee=E+c.Ns*d/1000*[.5;0;0;0;0;-.5];
    for w=0:1
        A(end+1)=mk(sprintf('OCV_SWEEP_%g',d),'ASSUMED_OCV_SPREAD_FIXED_INITIAL_EQUILIBRIUM',m0,L,ee,ids);J(end+1,:)=[2 w (10*(w==0)+.1*(w==1)) c.Cdc*1000 1 0]; %#ok<AGROW>
    end
end
% Data-supported 10s resistance ONLY; homogeneous archetypes, not actual rack assignment.
good=find(isfinite(r10));
if numel(good)>=2
    [~,p]=sort(r10(good));good=good(p);sel=good(round(linspace(1,numel(good),6)));sel=sel(:);
    m=[r10(sel),zeros(6,1),ones(6,1),zeros(6,1),ones(6,1)];
    for w=0:1
        A(end+1)=mk('MEASURED_R10_STATIC_PROXY','MEASURED_LATE_R_ONLY_NOT_FAST',m,L,E,sel);J(end+1,:)=[2 w (10*(w==0)+.1*(w==1)) c.Cdc*1000 1 1]; %#ok<AGROW>
    end
end
% Conditional waveform fit archetypes; also use each cell's lowest/highest R(10ms) candidate.
good=find(all(isfinite(chosen),2));
if numel(good)>=2
    allM=chosen(good,:);lo=allM;hi=allM;
    for k=1:numel(good)
        mm=candidates{good(k)};rr=stepRmany(mm,.01);[~,p]=min(rr);lo(k,:)=mm(p,:);[~,p]=max(rr);hi(k,:)=mm(p,:);
    end
    sets={allM,lo,hi};labels={'FIT_REPRESENTATIVE','FIT_LOW_R10MS','FIT_HIGH_R10MS'};
    for h=1:3
        mm=sets{h};[~,p]=sort(stepRmany(mm,.01));s=p(round(linspace(1,numel(p),6)));s=s(:);
        for w=0:1
            A(end+1)=mk(labels{h},'CONDITIONAL_WAVEFORM_FIT_FAST_NOT_VALIDATED',mm(s,:),L,E,good(s));J(end+1,:)=[2 w (10*(w==0)+.1*(w==1)) c.Cdc*1000 1 1]; %#ok<AGROW>
        end
    end
    % Mix extreme admissible profiles to demonstrate epistemic spread, not worst-case bound.
    [~,p1]=min(stepRmany(lo,.01));[~,p2]=max(stepRmany(hi,.01));mid=median(stepRmany(allM,.01));[~,p0]=min(abs(stepRmany(allM,.01)-mid));
    mm=[lo(p1,:);repmat(allM(p0,:),4,1);hi(p2,:)];ss=good([p1 p0 p0 p0 p0 p2]);
    for w=0:1
        A(end+1)=mk('FIT_MIXED_PROFILE_EXTREMES','CONDITIONAL_PROFILE_GRID_EXTREMES_NOT_BOUND',mm,L,E,ss);J(end+1,:)=[2 w (10*(w==0)+.1*(w==1)) c.Cdc*1000 1 1]; %#ok<AGROW>
    end
end
end
function m=makeECM(r10,r0,t1,t2)
% Match resistance at 10s by distributing residual with 70/30 fractions.
d=.7*(-expm1(-10./t1))+.3*(-expm1(-10./t2));rest=(r10-r0)./d;
assert(all(rest>=0));m=[r0,.7*rest,t1,.3*rest,t2];
end
function a=mk(name,basis,m,L,E,ids)
a=struct('name',name,'basis',basis,'m',m,'L',L(:),'E',E(:),'ids',ids(:));
end
function [T,met,thr]=simV2(A,c,mode,w,fac,Iref)
E=A.E;m=A.m;L=A.L;R0=c.Ns*m(:,1)/1000+c.Rwire;R1=c.Ns*m(:,2)/1000;R2=c.Ns*m(:,4)/1000;t1=m(:,3);t2=m(:,5);
assert(all(R0>0 & R1>=0 & R2>=0 & L>0 & t1>0 & t2>0));
rt=R0+R1+R2;V0=sum(E./rt)/sum(1./rt);I0=(E-V0)./rt; % no net initial load, assumed equilibrium
Y0=[I0;R1.*I0;R2.*I0];
if w==0,breaks=[0 c.tStart c.tStart+c.tRamp c.tEnd];else,breaks=unique([0 c.tStart c.tStart+c.tEdge c.tStart+c.tPulse c.tStart+c.tPulse+c.tEdge c.tEnd]);end
assert(c.tEdge<=c.tPulse && all(diff(breaks)>0));
if mode==1,amp=Iref*fac;else,amp=c.P*fac;Y0=[Y0;V0];end
opts=odeset('RelTol',1e-7,'AbsTol',1e-8,'MaxStep',c.dt*5);
if mode==2,opts=odeset(opts,'Events',@(t,y) busEvent(t,y,V0));end
allT=[];allY=[];
for k=1:numel(breaks)-1
    a=breaks(k);b=breaks(k+1);mid=(a+b)/2;[~,slope]=waveV2(mid,w,amp,c);
    tt=linspace(a,b,max(2,ceil((b-a)/c.dt)+1));
    rhs=@(t,y) dynV2(t,y,mode,w,amp,c,E,R0,R1,t1,R2,t2,L,slope,V0);
    [ts,ys]=ode15s(rhs,tt,Y0,opts);assert(abs(ts(end)-b)<1e-9,'Bus voltage domain exceeded / incomplete');
    Y0=ys(end,:)';if k>1,ts=ts(2:end);ys=ys(2:end,:);end
    allT=[allT;ts];allY=[allY;ys]; %#ok<AGROW>
end
I=allY(:,1:6);V1=allY(:,7:12);V2=allY(:,13:18);It=sum(I,2);[ref,slope]=waveV2(allT,w,amp,c);
if mode==1,bus=((E'-I.*R0'-V1-V2)*(1./L)-slope)/sum(1./L);loadI=It;else,bus=allY(:,19);loadI=ref./bus;end
assert(all(isfinite(allY(:))) && all(isfinite(bus)) && all(bus>0),'Nonphysical simulation');
spread=max(I,[],2)-min(I,[],2);[sp,ix]=max(spread);rel=(allT-c.tStart)*1000;constraint=NaN;
if mode==1,constraint=max(abs(It-ref));assert(constraint<.1,'Current constraint >0.1 A');end
source=I*E;load=bus.*loadI;loss=sum(I.^2.*R0',2);stored=.5*sum(I.^2.*L',2);
for j=1:6
    if R1(j)>0,loss=loss+V1(:,j).^2/R1(j);stored=stored+.5*t1(j)/R1(j)*V1(:,j).^2;end
    if R2(j)>0,loss=loss+V2(:,j).^2/R2(j);stored=stored+.5*t2(j)/R2(j)*V2(:,j).^2;end
end
if mode==2,stored=stored+.5*c.Cdc*(bus-V0).*(bus+V0);end
energy=trapz(allT,source-load-loss)-(stored(end)-stored(1));res=100*abs(energy)/max(1,trapz(allT,abs(source))+abs(stored(end)-stored(1)));
assert(res<2,'Energy residual >2%%');
post=NaN;if w==1,post=max(spread(rel>=10-1e-8));end
met=[max(I(:)),sp,rel(ix),min(I(:)),interp1(rel,spread,10),interp1(rel,spread,20),max(It),min(bus),max(bus),constraint,res,post,spread(1)];
T=array2table([rel,I,It,loadI,bus,bus.*loadI,spread,ref],'VariableNames',{'TimeFromStart_ms','Rack1_A','Rack2_A','Rack3_A','Rack4_A','Rack5_A','Rack6_A','TotalBattery_A','Load_A','Bus_V','Load_W','Spread_A','Command_A_or_W'});
% Approximate threshold exceedance via linear crossings between sampled points, from t>=0 only.
sel=rel>=-1e-8;tx=rel(sel);sx=spread(sel);thr=zeros(numel(c.thresholds),4);
for i=1:numel(c.thresholds)
    h=c.thresholds(i);[total,longest,first]=aboveTime(tx,sx,h);thr(i,:)=[h total longest first];
end
end
function dy=dynV2(t,y,mode,w,amp,c,E,R0,R1,t1,R2,t2,L,slope,V0)
I=y(1:6);v1=y(7:12);v2=y(13:18);ref=waveV2(t,w,amp,c);
if mode==1,V=(sum((E-R0.*I-v1-v2)./L)-slope)/sum(1./L);else,V=y(19);end
dy=[(E-R0.*I-v1-v2-V)./L;(R1.*I-v1)./t1;(R2.*I-v2)./t2];
if mode==2,dy=[dy;(sum(I)-ref/max(V,.1*V0))/c.Cdc];end
end
function [v,d]=waveV2(t,w,amp,c)
u=t-c.tStart;v=zeros(size(u));d=v;
if w==0
    z=u>=0 & u<c.tRamp;v(z)=amp*u(z)/c.tRamp;d(z)=amp/c.tRamp;v(u>=c.tRamp)=amp;
else
    z=u>=0 & u<c.tEdge;v(z)=amp*u(z)/c.tEdge;d(z)=amp/c.tEdge;
    v(u>=c.tEdge & u<c.tPulse)=amp;z=u>=c.tPulse & u<c.tPulse+c.tEdge;v(z)=amp*(1-(u(z)-c.tPulse)/c.tEdge);d(z)=-amp/c.tEdge;
end
end
function [value,isterminal,direction]=busEvent(~,y,E)
value=[y(19)-.5*E;1.5*E-y(19)];isterminal=[1;1];direction=[-1;-1];
end
function [total,longest,first]=aboveTime(t,s,h)
total=0;longest=0;first=NaN;last=NaN;start=NaN;
for i=1:numel(t)-1
    a=s(i)-h;b=s(i+1)-h;if a<=0 && b<=0,continue;end
    l=t(i);r=t(i+1);
    if a<=0,l=l+(r-l)*(-a)/(b-a);elseif b<=0,r=l+(r-l)*a/(a-b);end
    total=total+r-l;if isnan(first),first=l;end
    if isnan(last)||abs(l-last)>1e-8,start=l;end
    last=r;longest=max(longest,r-start);
end
end
function plotSimV2(T,id,name,out)
f=figure('Visible','off','Color','w','Position',[100 100 1000 780]);cl=onCleanup(@()close(f)); %#ok<NASGU>
subplot(3,1,1);plot(T.TimeFromStart_ms,T{:,2:7},'LineWidth',1.1);grid on;ylabel('Rack current (A)');legend('R1','R2','R3','R4','R5','R6','Location','best');title(strrep([id ' ' name],'_',' '));
subplot(3,1,2);plot(T.TimeFromStart_ms,T.Spread_A,'LineWidth',1.4);grid on;ylabel('Spread (A)');
subplot(3,1,3);plot(T.TimeFromStart_ms,T.Bus_V,'LineWidth',1.1);grid on;ylabel('DC bus (V)');xlabel('Time from command (ms)');
print(f,fullfile(out,'FIGURES',[id '.png']),'-dpng','-r120');
end
function plotFits(RT,out)
f=figure('Visible','off','Color','w');cl=onCleanup(@()close(f)); %#ok<NASGU>
x=RT.CellIndex;hold on;plot(x,RT.MeasuredR10s_mOhm,'ko','DisplayName','Measured 10 s');
for k=1:height(RT)
    plot([x(k) x(k)],[RT.R0min_mOhm(k) RT.R0max_mOhm(k)],'b-','LineWidth',3,'HandleVisibility','off');
    plot([x(k) x(k)]+.12,[RT.R10msMin_mOhm(k) RT.R10msMax_mOhm(k)],'r-','LineWidth',3,'HandleVisibility','off');
end
plot(NaN,NaN,'b-','DisplayName','Conditional R0 profile');plot(NaN,NaN,'r-','DisplayName','Conditional R(10 ms) profile');grid on;legend('show','Location','best');xlabel('Cell index');ylabel('Resistance (mOhm)');title('Grid-screened candidate ranges, NOT confidence bounds');
print(f,fullfile(out,'FIGURES','MODEL_RANGES.png'),'-dpng','-r140');
end
function makeMaps(ST,out,c)
rows=zeros(0,4);
for w=0:1
    M=nan(numel(c.r0Tol),numel(c.edgeMs));
    for i=1:numel(c.r0Tol)
        for j=1:numel(c.edgeMs)
            z=strcmp(ST.Scenario,sprintf('R0_SWEEP_%02d',round(100*c.r0Tol(i)))) & ST.WaveformMode==w & abs(ST.Edge_ms-c.edgeMs(j))<1e-9 & strcmp(ST.Status,'COMPLETE');
            if any(z),M(i,j)=ST.PeakSpread_A(find(z,1));rows(end+1,:)=[w,c.r0Tol(i)*100,c.edgeMs(j),M(i,j)];end %#ok<AGROW>
        end
    end
    f=figure('Visible','off','Color','w');cl=onCleanup(@()close(f)); %#ok<NASGU>
    im=imagesc(M);set(im,'AlphaData',isfinite(M));set(gca,'YDir','normal','XTick',1:numel(c.edgeMs),'XTickLabel',string(c.edgeMs),'YTick',1:numel(c.r0Tol),'YTickLabel',string(c.r0Tol*100));colorbar;
    xlabel('Edge/ramp duration (ms)');ylabel('R0 tolerance +/- (%)');title(sprintf('Peak spread A, assumed fixed R10, waveform %d',w));
    for i=1:size(M,1),for j=1:size(M,2),if isfinite(M(i,j)),text(j,i,sprintf('%.1f',M(i,j)),'HorizontalAlignment','center','Color','k','BackgroundColor','w','Margin',1);end,end,end
    print(f,fullfile(out,'FIGURES',sprintf('R0_EDGE_MAP_W%d.png',w)),'-dpng','-r140');clear cl
end
writetable(array2table(rows,'VariableNames',{'WaveformMode','R0Tol_pct','Edge_ms','PeakSpread_A'}),fullfile(out,'R0_EDGE_MAP.csv'));
% Other one-factor sweeps
for names={'L_SWEEP_','CDC_SWEEP_','OCV_SWEEP_'}
    prefix=names{1};z=startsWith(string(ST.Scenario),prefix)&strcmp(ST.Status,'COMPLETE');if ~any(z),continue;end
    x=str2double(erase(string(ST.Scenario(z)),prefix));v=ST.PeakSpread_A(z);w=ST.WaveformMode(z);
    f=figure('Visible','off','Color','w');cl=onCleanup(@()close(f));hold on; %#ok<NASGU>
    for a=0:1,[xx,p]=sort(x(w==a));vv=v(w==a);plot(xx,vv(p),'-o','DisplayName',sprintf('Wave %d',a));end
    grid on;legend('show');xlabel(strrep(prefix,'_',' '));ylabel('Peak spread (A)');title('Assumed sensitivity');print(f,fullfile(out,'FIGURES',[prefix 'MAP.png']),'-dpng','-r140');clear cl
end
end
function mcStatic(r10,chosen,candidates,c,out,fid)
% Bootstrap empirical cell distribution. Independent vs perfectly systematic per rack.
% STATIC proxies only, not transient simulation or population confidence interval.
rng(416,'twister');rows=zeros(0,5);stats=zeros(0,7);
sets={r10(isfinite(r10)),chosen(all(isfinite(chosen),2),1)};
for kind=1:2
    r=sets{kind};r=r(:);if numel(r)<2,continue;end
    for mode=1:2
        z=zeros(c.Nmc,1);rr=z;peak=z;
        for j=1:c.Nmc
            if mode==1,R=sum(reshape(r(randi(numel(r),c.Ns*6,1)),c.Ns,6),1)'/1000;else,R=c.Ns*r(randi(numel(r),6,1))/1000;end
            R=R+c.Rwire;G=sum(1./R);E=c.Ns*c.OCV;V=(E+sqrt(E^2-4*c.P/G))/2;I=(E-V)./R;
            z(j)=max(I)-min(I);rr(j)=100*(max(R)-min(R))/mean(R);peak(j)=max(I);
        end
        rows=[rows;repmat([kind mode],c.Nmc,1),z,rr,peak]; %#ok<AGROW>
        stats(end+1,:)=[kind mode numel(r) mean(z) qtl(z,.5) qtl(z,.95) max(z)]; %#ok<AGROW>
    end
end
writetable(array2table(rows,'VariableNames',{'ProxyKind','CorrelationMode','Spread_A','RackRrange_pct','PeakRack_A'}),fullfile(out,'MONTE_CARLO_TRIALS.csv'));
writetable(array2table(stats,'VariableNames',{'ProxyKind','CorrelationMode','SourceCells','MeanSpread_A','MedianSpread_A','P95Spread_A','MaxSampleSpread_A'}),fullfile(out,'MONTE_CARLO_SUMMARY.csv'));
fprintf(fid,'Monte Carlo: static only, kind1 measured R10s, kind2 conditional fitted R0; mode1 independent 2496 cell draws, mode2 perfectly correlated within rack. Not population confidence or physical transient.\n');
for j=1:size(stats,1),fprintf(fid,'  Proxy %d Mode %d: Ncells=%d mean spread %.4f A, P95 %.4f A, max sampled %.4f A\n',stats(j,1),stats(j,2),stats(j,3),stats(j,4),stats(j,6),stats(j,7));end
if ~isempty(rows)
    f=figure('Visible','off','Color','w');cl=onCleanup(@()close(f));hold on; %#ok<NASGU>
    for k=1:size(stats,1),z=rows(rows(:,1)==stats(k,1)&rows(:,2)==stats(k,2),3);z=sort(z);plot(z,(1:numel(z))/numel(z),'DisplayName',sprintf('Proxy %d / mode %d',stats(k,1),stats(k,2)));end
    grid on;legend('show','Location','best');xlabel('Static spread (A)');ylabel('Empirical CDF');title('Illustrative bootstrap; limited source cells');print(f,fullfile(out,'FIGURES','MONTE_CARLO_CDF.png'),'-dpng','-r140');
end
end
function y=qtl(x,p)
x=sort(x);q=1+(numel(x)-1)*p;a=floor(q);b=ceil(q);y=x(a)+(q-a)*(x(b)-x(a));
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

function selftestV2
% Direct unit checks of the delivered MATLAB functions, no workbook required.
% Synthetic constant step at left of unobserved edge; analytic 1RC response.
t=[-.001;0;.001;.002;.004;.010;.020;.040;.080];phase=[0;ones(8,1)];I=[0;100*ones(8,1)];
r0=.2;r1=.1;tau=.01;yd=I*r0+100*r1*(1-exp(-max(0,t+.001)/tau));yd(1)=0;
x=[ones(size(t)),t,phase,-I,-yd/1000];
[F,y,w]=pulseFeatures(x,tau,0);assert(max(abs(F*[r0;r1]-y))<1e-10,'RC feature test failed');
G=F'*(F.*w);h=F'*(y.*w);[b,loss]=smallNNLS(G,h,sum(w.*y.^2),0);assert(max(abs(b-[r0;r1]))<1e-8 && loss<1e-8,'NNLS test failed');
[b,~]=smallNNLS(G,h,sum(w.*y.^2),r0);assert(max(abs(b-[r0;r1]))<1e-8,'Fixed R0 test failed');
[a,b,f]=aboveTime([0;1;2;3],[0;2;2;0],1);assert(max(abs([a b f]-[2 2 .5]))<1e-10,'Threshold test failed');
c.Ns=416;c.OCV=3.332;c.P=1.25e6;c.Rwire=0;c.tStart=.002;c.tRamp=.01;c.tEdge=.0001;c.tPulse=.01;c.tEnd=.04;c.dt=1e-5;c.Cdc=.01;c.thresholds=[30 50];
E=c.Ns*c.OCV*ones(6,1);R=.337;L=10e-6*ones(6,1);ids=zeros(6,1);m=repmat([R 0 1 0 1],6,1);m(:,1)=m(:,1).*[.9;1;1;1;1;1.1];
G=sum(1./(c.Ns*m(:,1)/1000));V=(E(1)+sqrt(E(1)^2-4*c.P/G))/2;Iref=c.P/V;
A=mk('test','test',m,L,E,ids);[T,met]=simV2(A,c,2,0,1,Iref);assert(abs(met(2)-30.734769)<.02 && abs(T.Bus_V(end)-V)<.01,'Static reference check failed');
[~,met]=simV2(A,c,1,1,1,Iref);assert(met(10)<.1 && abs(met(2)-30.734769)<.02,'Imposed-current check failed');
m(:,1)=R;A=mk('equal','test',m,L,E,ids);[~,met]=simV2(A,c,2,1,1,Iref);assert(met(2)<1e-6,'Equal-rack symmetry check failed');
fprintf('SELFTEST_PASS: RC features, NNLS, thresholds, R-only reference, current constraint, equal rack symmetry.\n');
end
