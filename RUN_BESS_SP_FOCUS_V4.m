function RUN_BESS_SP_FOCUS_V4(folderPath,showPlots)
% Independent offline V4. MATLAB R2019b+; base MATLAB only. No output files.
% 6x416S, 314Ah; 10ms linear POWER ramp, then ideal cutoff; no L/Cdc.
% ACIR datasheet SOC17%; DCIR datasheet SOC95%, 3C. Do not equate conditions.
if nargin<1 || isempty(folderPath)
    folderPath=uigetdir(pwd,'Select Single Pulse folder');
    if isequal(folderPath,0),return;end
end
if nargin<2,showPlots=false;end
c.Ns=416;c.OCV=3.332;c.P=1.25e6;c.DCIR=.337;c.Iref=153;
c.tRamp=.010;c.tEnd=.100;c.dt=1e-5;
c.acMin=.15;c.acNom=.20;c.acMax=.30;
c.tauGrid=unique([logspace(-4,2,19),.002,.005,.02,.05]);
c.profileFractions=[.2 .35 .5 .65 .8 .95];c.edgeFractions=[0 .5 1];c.fitLimit=.10;
a=[.9;1;1;1;1;1.1];lo=.27888e-3;hi=1.1592e-3;w=[lo;repmat((lo+hi)/2,4,1);hi];
fprintf('\n=== BEGIN BESS FOCUS V4 TEXT ===\n');
fprintf('6x416S1P; 314Ah; Ecell=3.332V; Pdc=1.25MW; linear power ramp 0-10ms then ideal cutoff.\n');
fprintf('Equal OCV; initially zero polarization; cable loop R min/max %.5f/%.5f mOhm; middle four assumed midpoint.\n',lo*1000,hi*1000);
fprintf('ACIR 1kHz datasheet 0.15/0.20/0.30 mOhm at SOC17%% 25C; individual ACIR unavailable.\n');
fprintf('DCIR30s datasheet 0.337 mOhm at SOC95%% 25C 942A; +/-10%% imposed at rack-equivalent cell level.\n');
fprintf('ACIR screen assumes Re(Z) (instrument convention unknown); magnitude also reported. SOC17%% of SP not verified.\n');
fprintf('No L/Cdc, no PCS switching; ideal cutoff reverse currents are conditional, not actual transients.\n');
staticCase('M0_DATASHEET_R_PROXY',c.DCIR,a,w,c);
if strcmp(char(folderPath),'__STATIC_ONLY__')
    fprintf('No SP analysis requested.\n=== END BESS FOCUS V4 TEXT ===\n');return;
end
assert(isfolder(folderPath),'Data folder not found.');
F=[dir(fullfile(folderPath,'*.xlsx'));dir(fullfile(folderPath,'*.xls'));dir(fullfile(folderPath,'*.xlsm'))];
F=F(~[F.isdir]);names={F.name}';keep=~strncmp(names,'~$',2);F=F(keep);names=names(keep);
sp=~cellfun('isempty',regexpi(names,'(^|[_ -])SP([_. -]|$)|single.?pulse'));if any(sp),F=F(sp);names=names(sp);end
assert(~isempty(F),'No Excel files found.');[~,ix]=sort(lower(string(names)));F=F(ix);
ms=[1 5 10 20 50 100 200 500 1000 2000 5000 10000 30000 60000];gap=max(.0012,.2*ms/1000);
allM=zeros(0,5);allIDs=zeros(0,1);allErr=zeros(0,1);r30=nan(numel(F),1);done=0;fastCells=0;
fprintf('\nSP SCREEN: fit near153A +/-30%%, pre-V 3.332 +/-30mV; rest>=5s, drift<=2mV, 25+/-3C.\n');
fprintf('Fit profile grid uses training R10s as in V3; this is not the R30 normalization anchor.\n');
fprintf('R30 anchor separately uses 145-165A, pre-V 3.332 +/-5mV, same quality gates.\n');
fprintf('Cell | fitPulses | matchedR30Pulses | R30median | strict10ms | fitCount | ACIR_RePass | ACIR_MagPass | R10msMin/Max_RePass | bestRePassHoldoutNRMSE\n');
for k=1:numel(F)
    try
        [S,D,X,~]=extractOne(fullfile(folderPath,F(k).name),true,c.OCV,.03,c.Iref,50,5,.1,180,60,60,ms,gap);
        near=S(:,15)>=5 & abs(S(:,20))<=.002 & isfinite(S(:,6)) & abs(S(:,6)-25)<=3 & S(:,2)<0 & abs(abs(S(:,3))-153)<=45.9;
        matched=near & abs(abs(S(:,3))-155)<=10 & abs(S(:,4)-c.OCV)<=.005;
        ids=S(near,1);v=[];fast=0;
        for j=find(near)'
            u=max([S(j,9),S(j,8),S(j,13),abs(S(j,19)),.02]);
            if ~isfinite(u),continue;end
            d=D(D(:,1)==S(j,1) & ismember(D(:,7),[1 2]) & D(:,3)>0 & D(:,2)>=10*u,:);
            if matched(j),v=[v;d(d(:,2)==30000,3)];end %#ok<AGROW>
            fast=fast+any(d(:,2)==10);
        end
        if ~isempty(v),r30(k)=median(v);end
        fastCells=fastCells+(fast>0);done=done+1;
        mm=zeros(0,5);err=zeros(0,1);
        if numel(ids)>=3
            [rows,~,~]=fitGroup(X,ids,c,k,1,D,S);good=rows(rows(:,18)==1,:);mm=good(:,6:10);err=good(:,12);
        end
        [re,mag]=acir(mm);ok=re>=c.acMin & re<=c.acMax;om=mag>=c.acMin & mag<=c.acMax;
        q=stepRmany(mm(ok,:),.01);eb=err(ok);
        fprintf('%03d | %d | %d | %.6f | %d | %d | %d | %d | ',k,numel(ids),numel(v),r30(k),fast,size(mm,1),sum(ok),sum(om));
        if isempty(q),fprintf('NA | NA\n');else,fprintf('%.6f/%.6f | %.5f\n',min(q),max(q),min(eb));end
        allM=[allM;mm(ok,:)];allIDs=[allIDs;repmat(k,sum(ok),1)];allErr=[allErr;eb]; %#ok<AGROW>
    catch ME
        fprintf('%03d | PROCESS_ERROR | %s\n',k,ME.identifier);
    end
end
fprintf('Processed %d/%d; strict10ms cells=%d; cells with ACIR-screened fits=%d.\n',done,numel(F),fastCells,numel(unique(allIDs)));
v=r30(isfinite(r30));
if isempty(v),fprintf('No matched measured R30s; operating-point normalized cases skipped.\n');else
    ref=median(v);fprintf('Measured R30s cell medians: N=%d median=%.6f mean=%.6f range/mean=%.4f%%.\n',numel(v),ref,mean(v),100*(max(v)-min(v))/mean(v));
    staticCase('M0_SP_R30_PROXY',ref,a,w,c);
    runGroup('SP30',ref,allM,allIDs,allErr,a,w,c,showPlots);
end
% Cross-SOC design transfer only. Do not treat as a fit at SOC95% or SOC17%.
runGroup('DATASHEET30_TRANSFER_ONLY',c.DCIR,allM,allIDs,allErr,a,w,c,showPlots);
fprintf('No physical fast validation or guaranteed maximum. SP ACIR screen uses datasheet, not cell-specific measured ACIR.\n');
fprintf('=== END BESS FOCUS V4 TEXT ===\n');
end

function [re,mag]=acir(m)
z=m(:,1)+m(:,2)./(1+1i*2*pi*1000*m(:,3))+m(:,4)./(1+1i*2*pi*1000*m(:,5));re=real(z);mag=abs(z);
end
function m=normalize30(m,r)
s=r./stepRmany(m,30);m(:,[1 2 4])=m(:,[1 2 4]).*s;
end
function r=rampR(m,T)
% Apparent cell resistance at end of an ideal linear current ramp, selection proxy only.
x=T./m(:,3);y=T./m(:,5);r=m(:,1)+m(:,2).*(1+expm1(-x)./x)+m(:,4).*(1+expm1(-y)./y);
end
function staticCase(name,r,a,w,c)
[I,V]=busSolve(c.Ns*c.OCV*ones(6,1),c.Ns*r*a/1000+w,c.P);
fprintf('%s | R30anchor=%.6f | Vdc=%.3f | Spread10minus=%.3f A | I=',name,r,V,max(I)-min(I));fprintf(' %.3f',I);fprintf('\n');
end
function runGroup(tag,ref,raw,ids,err,a,w,c,showPlots)
fprintf('\nGROUP %s | imposed R30=%.6f +/-10%%; scaled shapes NOT refitted to SP.\n',tag,ref);
if isempty(raw),fprintf('SKIP: no ACIR-screened raw candidates.\n');return;end
m=normalize30(raw,ref);[re,~]=acir(m);
commonOK=.9*re>=c.acMin & 1.1*re<=c.acMax;
if ~any(commonOK),fprintf('SKIP: no common shape meets ACIR range for all scaled branches.\n');return;end
ix=find(commonOK);[~,j]=min(abs(re(ix)-c.acNom)+.01*err(ix));j=ix(j);
common=repmat(m(j,:),6,1);common(:,[1 2 4])=common(:,[1 2 4]).*a;
fprintf('M1 common source cell=%03d unscaled holdout NRMSE=%.5f\n',ids(j),err(j));
printDynamic4([tag '_M1_COMMON'],common,w,c,showPlots);
lo=find(.9*re>=c.acMin & .9*re<=c.acMax);hi=find(1.1*re>=c.acMin & 1.1*re<=c.acMax);
q=rampR(m,c.tRamp);best=-Inf;il=0;ih=0;
for l=lo'
    for h=hi'
        if ids(l)==ids(h),continue;end
        score=(1.1*q(h)+w(6)*1000/c.Ns)/(.9*q(l)+w(1)*1000/c.Ns);
        if score>best,best=score;il=l;ih=h;end
    end
end
if il==0,fprintf('M2 SKIP: no distinct-cell candidate pair.\n');return;end
mixed=[m(il,:);repmat(m(j,:),4,1);m(ih,:)];mixed(:,[1 2 4])=mixed(:,[1 2 4]).*a;
fprintf('M2 conditional shape contrast: source cells %03d/%03d; raw holdout NRMSE %.5f/%.5f.\n',ids(il),ids(ih),err(il),err(ih));
fprintf('Pair selected by ramp impedance proxy; not exhaustive peak search, not measured cell/rack bounds.\n');
printDynamic4([tag '_M2_MIXED'],mixed,w,c,showPlots);
end
function printDynamic4(name,m,w,c,showPlots)
try
    R0=c.Ns*m(:,1)/1000+w;R1=c.Ns*m(:,2)/1000;R2=c.Ns*m(:,4)/1000;tau1=m(:,3);tau2=m(:,5);E=c.Ns*c.OCV;
    assert(all(R0>0 & R1>=0 & R2>=0 & tau1>0 & tau2>0));
    [re,mag]=acir(m);r30=stepRmany(m,30);r10=stepRmany(m,.01);
    fprintf('%s parameters: rack R0 R1 tau1 R2 tau2 ACIR_Re ACIR_Mag R10ms R30s (mOhm,s)\n',name);
    for k=1:6,fprintf('%d',k);fprintf(' %.7g',[m(k,:) re(k) mag(k) r10(k) r30(k)]);fprintf('\n');end
    opts=odeset('RelTol',1e-8,'AbsTol',1e-9,'MaxStep',5*c.dt);
    on=@(t,z) rc4(z,R0,R1,R2,tau1,tau2,E,c.P*min(max(t/c.tRamp,0),1));
    off=@(~,z) rc4(z,R0,R1,R2,tau1,tau2,E,0);
    [t1,z1]=ode15s(on,linspace(0,c.tRamp,round(c.tRamp/c.dt)+1),zeros(12,1),opts);
    [t2,z2]=ode15s(off,linspace(c.tRamp,c.tEnd,round((c.tEnd-c.tRamp)/c.dt)+1),z1(end,:)',opts);
    % Keep both 10ms- (full power) and 10ms+ (zero PCS power) with continuous RC states.
    t=[t1;t2];z=[z1;z2];p=[c.P*t1/c.tRamp;zeros(size(t2))];I=zeros(numel(t),6);V=zeros(numel(t),1);
    for k=1:numel(t),[i,V(k)]=busSolve(E-z(k,1:6)'-z(k,7:12)',R0,p(k));I(k,:)=i';end
    sp=max(I,[],2)-min(I,[],2);n=numel(t1);[pk,j]=max(sp);[pa,ja]=max(sp(1:n));[pb,jb]=max(sp(n+1:end));
    fprintf('PeakSpread=%.3f A at %.3fms; rampPeak=%.3f A at %.3fms; postPeak=%.3f A at %.3fms\n',pk,1000*t(j),pa,1000*t(ja),pb,1000*t(n+jb));
    fprintf('PeakRack=%.3f A; minPostRack=%.3f A; max power residual=%.5g W\n',max(I(:)),min(min(I(n+1:end,:))),max(abs(V.*sum(I,2)-p)));
    fprintf('Time(ms) | Vdc(V) | Spread(A) | I1 I2 I3 I4 I5 I6 (A)\n');
    for tm=[1 2 5 10 10 20 50 100]
        if tm==10
            if exist('printed10','var'),k=n+1;label='10+';else,k=n;label='10-';printed10=true;end
        else,[~,k]=min(abs(t-tm/1000));label=sprintf('%g',tm);end
        fprintf('%s | %.3f | %.3f |',label,V(k),sp(k));fprintf(' %.3f',I(k,:));fprintf('\n');
    end
    if showPlots
        figure('Name',name);subplot(2,1,1);plot(t*1000,I);grid on;xlabel('ms');ylabel('Rack current A');title(name,'Interpreter','none');
        subplot(2,1,2);plot(t*1000,sp);grid on;xlabel('ms');ylabel('Spread A');
    end
catch ME,fprintf('%s | SIM_FAILED | %s\n',name,ME.identifier);end
end
function dz=rc4(z,R0,R1,R2,tau1,tau2,E,P)
i=busSolve(E-z(1:6)-z(7:12),R0,P);dz=[(R1.*i-z(1:6))./tau1;(R2.*i-z(7:12))./tau2];
end

function [I,V]=busSolve(E,R,P)
G=sum(1./R);Eb=sum(E./R)/G;d=Eb^2-4*P/G;assert(d>=0,'BESS:BusDomain','No high-voltage constant-power solution.');
V=(Eb+sqrt(d))/2;assert(V>0);I=(E-V)./R;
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

