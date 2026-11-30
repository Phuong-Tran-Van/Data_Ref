function RUN_BESS_SP_FOCUS_V6(folderPath,showPlots)
% Offline, no files written. Base MATLAB R2019b+. Step-clock screening, NOT physical validation.
if nargin<1||isempty(folderPath),folderPath=uigetdir(pwd,'Select Single Pulse folder');if isequal(folderPath,0),return;end,end
if nargin<2,showPlots=false;end
c.Ns=416;c.OCV=3.332;c.P=1.25e6;c.tRamp=.01;c.dt=1e-5;c.tEnd=.1;
c.acMin=.15;c.acMax=.30;c.tau=unique([logspace(-4,2,25),.002,.005,.01,.02,.05]);
c.earlyTol=3; % mV engineering screening, not instrument uncertainty
c.globalTol=.10;c.maxGap=.025;c.clockTol=.0005;c.anchorTol=1.0; % mV, conditional median fast-anchor screen
a=[.9;1;1;1;1;1.1];w=[.27888;repmat((.27888+1.1592)/2,4,1);1.1592]/1000;
F=[dir(fullfile(folderPath,'*.xlsx'));dir(fullfile(folderPath,'*.xls'));dir(fullfile(folderPath,'*.xlsm'))];
F=F(~[F.isdir]);names={F.name}';keep=~strncmp(names,'~$',2);F=F(keep);names=names(keep);
sp=~cellfun('isempty',regexpi(names,'(^|[_ -])SP([_. -]|$)|single.?pulse'));if any(sp),F=F(sp);names=names(sp);end
assert(~isempty(F),'No Excel files.');[~,ix]=sort(lower(string(names)));F=F(ix);
fprintf('\n=== BEGIN BESS JOINT ANCHOR V6 TEXT ===\n');
fprintf('6x416S1P, 314Ah, 3.332V, 1.25MW DC, loop cable R 0.27888-1.1592 mOhm. No L/Cdc. Equal OCV.\n');
fprintf('Step Time is nominal controller clock, NOT proven physical current trigger. Fit uses measured current; first interval three hypothetical current shapes. No fabricated voltage samples.\n');
fprintf('Primary 145-165A, pre-V 3.332 +/-5mV; broad fallback 107.1-198.9A +/-30mV only if no primary pulses. pre-rest>=5s, drift<=2mV, 25+/-3C.\n');
fprintf('Rapp10ms from plateau bracketing, gap <=25ms is COARSE INTERPOLATION, not measured step DCIR or exact 10ms. Clock consistency <=0.5ms.\n');
fprintf('Fit uses plateau voltage points only, from onset through 30s, and measured current history. Partial-current voltage is diagnostic only. RC states initially zero differential. OCV constant assumption.\n');
fprintf('NEW: after scaling to each cell measured median R30, require median signed fast-anchor error <=1mV in absolute value, every valid fast-anchor error <=3mV, and recheck plateau global/early RMSE. This is screening, not independent validation.\n');
fprintf('Whole pulse holdout (last selected pulse); screening selects on holdout, no independent final test. Early <=25ms voltage RMSE <=3mV and global normalized RMSE <=10%%, train and holdout. ACIR datasheet Re(Z) screen.\n');
allM=zeros(0,5);ids=zeros(0,1);err=zeros(0,1);r10=nan(numel(F),1);r30=r10;done=0;primary=false(numel(F),1);nclock=0;
for k=1:numel(F)
 try
  A=readRaw(fullfile(folderPath,F(k).name));[P,Q]=getPulses(A,c);done=done+1;
  fprintf('\nCELL_%03d | broad=%d | primary=%d | exact duplicate rows=%d | conflicting duplicate pulses=%d\n',k,Q(1),Q(2),Q(3),Q(4));
  if isempty(P),fprintf('NO ELIGIBLE PULSE\n');continue;end
  primary(k)=any([P.primary]);if primary(k),P=P([P.primary]);end
  fprintf('Pulse Step Iplateau_A Vpre clockSpread_ms firstPlateau_ms bracket10_ms R10app_mOhm R30app_mOhm partialIncrement_mOhm partialFlag\n');
  for j=1:numel(P)
   q=P(j);fprintf('%d %g %.3f %.6f %.5g %.3f %.3f %.6f %.6f %.6f %d\n',j,q.step,q.ip,q.v0,q.clock*1000,q.tp*1000,q.gap*1000,q.r10,q.r30,q.inc,q.badPartial);
   z=find(q.t<=.025);fprintf('  early [ms A mVdrop]');for h=z(:)',fprintf(' (%.3f %.2f %.3f)',1000*q.t(h),q.u(h),q.y(h));end;fprintf('\n');
  end
  rr=[P.r10];rr=rr(isfinite(rr));if ~isempty(rr),r10(k)=median(rr);end
  rr=[P.r30];rr=rr(isfinite(rr));if ~isempty(rr),r30(k)=median(rr);end
  nclock=nclock+any(isfinite([P.r10]));
  [M,E,info]=fitCell(P,c);
  fprintf('FIT plateau: candidates=%d screened=%d; early holdout available=%d; best global/early holdout RMSE (fraction,mV)=%.5g/%.5g\n',info(1),size(M,1),info(2),info(3),info(4));
  fprintf('  raw screened=%d; joint anchor screened=%d; no new measurement created.\n',info(5),size(M,1));
  if ~isempty(M)
   nm=normalize30(M,r30(k));nr=stepRmany(nm,.01);fprintf('  normalized-to-own-R30 ideal step R10 range %.6f/%.6f mOhm (not measured apparent R10).\n',min(nr),max(nr));
   r=stepRmany(M,.01);fprintf('  screened R0 min/max %.6f/%.6f; R10step min/max %.6f/%.6f; R30step min/max %.6f/%.6f\n',min(M(:,1)),max(M(:,1)),min(r),max(r),min(stepRmany(M,30)),max(stepRmany(M,30)));
   if primary(k),allM=[allM;M];ids=[ids;repmat(k,size(M,1),1)];err=[err;E];end %#ok<AGROW>
  end
 catch ME
  fprintf('CELL_%03d ERROR %s\n',k,ME.identifier);
 end
end
fprintf('\nProcessed %d/%d; primary cells=%d; cells with coarse 10ms estimates=%d; primary fit cells=%d.\n',done,numel(F),sum(primary),nclock,numel(unique(ids)));
for mode=1:2
 if mode==1,r=r10;label='R10app';else,r=r30;label='R30app';end
 v=r(primary&isfinite(r));fprintf('PRIMARY %s cell median:',label);fprintf(' %.6f',r);fprintf('\n');
 if ~isempty(v),fprintf(' N=%d median=%.6f range/mean=%.3f%%\n',numel(v),median(v),100*(max(v)-min(v))/mean(v));end
end
staticCase('DATASHEET30_PROXY',.337,a,w,c);
v=r30(primary&isfinite(r30));
if ~isempty(v),ref=median(v);staticCase('SP30_PROXY',ref,a,w,c);else,ref=NaN;end
v=r10(primary&isfinite(r10));if ~isempty(v),staticCase('COARSE_R10_PROXY_PM10_ASSUMED',median(v),a,w,c);end
valid=primary&isfinite(r10)&isfinite(r30);
if sum(valid)>=2
 f=r10(valid);g=r30(valid);ratio=f./g;fprintf('R10app/R30app ratios of cell medians:');fprintf(' %.6f',ratio);fprintf(' | range/mean %.3f%%\n',100*(max(ratio)-min(ratio))/mean(ratio));
 R=c.Ns*[min(f);repmat(median(f),4,1);max(f)]/1000+w;[ii,vv]=busSolve(c.Ns*c.OCV*ones(6,1),R,c.P);fprintf('MEASURED_COARSE_R10_EXTREME_RACK_PROXY | Vdc %.3f | Spread %.3f | I=',vv,max(ii)-min(ii));fprintf(' %.3f',ii);fprintf('\n');
end
% Compare a fast-rise 10ms pulse as separate hypothetical Case2, not the specified ramp.
if numel(unique(ids))>=2&&isfinite(ref)
 m=normalize30(allM,ref);[re,~]=acir(m);q=rampR(m,.01);
 ok=find(.9*re>=c.acMin&1.1*re<=c.acMax);if ~isempty(ok)
 [~,jj]=min(abs(re(ok)-.2)+.01*err(ok));j=ok(jj);common=repmat(m(j,:),6,1);common(:,[1 2 4])=common(:,[1 2 4]).*a;
 runHyp('M1_COMMON',common,w,c,showPlots);
 best=-Inf;il=0;ih=0;bestDrop=-Inf;dl=0;dh=0;np=0;
 % Selection proxies only: linear-current ramp impedance, and ideal-step end impedance.
 qfast=rampR(m,.0001);qend=stepRmany(m,.01);
 for l=find(.9*re>=c.acMin&.9*re<=c.acMax)'
  for h=find(1.1*re>=c.acMin&1.1*re<=c.acMax)'
   if ids(l)==ids(h),continue;end
   np=np+1;
   sc=(1.1*q(h)+w(6)*1000/c.Ns)/(.9*q(l)+w(1)*1000/c.Ns);
   if sc>best,best=sc;il=l;ih=h;end
   rfast=[qfast(l);repmat(qfast(j),4,1);qfast(h)].*a;
   rend=[qend(l);repmat(qend(j),4,1);qend(h)].*a;
   [ifast,~]=busSolve(c.Ns*c.OCV*ones(6,1),c.Ns*rfast/1000+w,c.P);
   [iend,~]=busSolve(c.Ns*c.OCV*ones(6,1),c.Ns*rend/1000+w,c.P);
   drop=(max(ifast)-min(ifast))-(max(iend)-min(iend));
   if drop>bestDrop,bestDrop=drop;dl=l;dh=h;end
  end
 end
 fprintf('Candidate ordered cross-cell pairs screened by proxies=%d; not exhaustive dynamic simulation.\n',np);
 if il>0
  mixed=[m(il,:);repmat(m(j,:),4,1);m(ih,:)];mixed(:,[1 2 4])=mixed(:,[1 2 4]).*a;
  fprintf('M2 source cell IDs %d/%d; common-anchor scaling then +/-10%% design tolerance; not refitted.\n',ids(il),ids(ih));runHyp('M2_MAX_RAMP_CONTRAST',mixed,w,c,showPlots);
 end
 if dl>0
  mixed=[m(dl,:);repmat(m(j,:),4,1);m(dh,:)];mixed(:,[1 2 4])=mixed(:,[1 2 4]).*a;
  fprintf('M3 source cell IDs %d/%d; proxy absolute spread decline %.3f A; verify by ODE, not proof of maximum.\n',ids(dl),ids(dh),bestDrop);runHyp('M3_CASE2_DECLINE_SEARCH',mixed,w,c,showPlots);
 end
 else,fprintf('No common normalized shape passes ACIR range.\n');end
else,fprintf('Dynamic cases skipped: fewer than two primary screened fit cells or no matched R30.\n');end
fprintf('No actual PCS waveform or synchronized fast validation. All output local, no files.\n=== END BESS JOINT ANCHOR V6 TEXT ===\n');
end

function A=readRaw(f)
try,sh=cellstr(sheetnames(f));catch,[~,sh]=xlsfinfo(f);end
raw=sh(~cellfun('isempty',regexpi(sh,'^Channel[-_ ]')));assert(~isempty(raw),'No raw sheet');assert(numel(unique(regexprep(raw,'_[0-9]+$','')))==1,'Multiple channels');A=zeros(0,10);
for k=1:numel(raw)
 try,T=readtable(f,'Sheet',raw{k},'VariableNamingRule','preserve');catch,T=readtable(f,'Sheet',raw{k},'PreserveVariableNames',true);end
 n=cellfun(@lower,regexprep(T.Properties.VariableNames,'[^a-zA-Z0-9]',''),'UniformOutput',false);keys={'testtimes','steptimes','cycleindex','stepindex','currenta','voltagev'};B=nan(height(T),10);
 for j=1:6,h=find(strcmp(n,keys{j}),1);assert(~isempty(h),'Required column missing');B(:,j)=numcol(T{:,h});end
 for j=1:4,h=find(strcmp(n,sprintf('auxtemperature%dc',j)),1);if ~isempty(h),B(:,6+j)=numcol(T{:,h});end,end
 A=[A;B]; %#ok<AGROW>
end
A=A(all(isfinite(A(:,1:6)),2),:);assert(all(diff(A(:,1))>=0),'Test Time reset');
end
function [P,Q]=getPulses(A,c)
P=struct([]);Q=zeros(1,4);t=A(:,1);st=A(:,2);cy=A(:,3);step=A(:,4);I=A(:,5);V=A(:,6);N=size(A,1);
s=find([true;diff(cy)~=0|diff(step)~=0|diff(st)<-1e-6]);e=[s(2:end)-1;N];
for k=1:numel(s)
 l=s(k);h=e(k);if l<2||h-l<3||st(h)<.1||abs(I(l-1))>5,continue;end
 ip=-median(I(l:h));v0=V(l-1);if ip<107.1||ip>198.9||abs(v0-c.OCV)>.03||mean(abs(I(l:h)+ip)<=.1*ip)<.6,continue;end
 p=l-1;while p>1&&t(l)-t(p-1)<=60&&abs(I(p-1))<=5,p=p-1;end
 temp=A(l,7:10);temp=temp(isfinite(temp));if isempty(temp)||abs(mean(temp)-25)>3||t(l-1)-t(p)<5||abs(v0-V(p))>.002,continue;end
 Q(1)=Q(1)+1;primary=ip>=145&&ip<=165&&abs(v0-c.OCV)<=.005;Q(2)=Q(2)+primary;
 tt=st(l:h);u=-I(l:h);y=(v0-V(l:h))*1000;org=t(l:h)-tt;clock=max(org)-min(org);
 if any(tt<0)||clock>c.clockTol,continue;end
 % Exact duplicates collapse; conflicting same-time I/V samples reject pulse.
 [tu,~,g]=unique(tt,'stable');if numel(tu)<numel(tt)
  du=accumarray(g,u,[],@max)-accumarray(g,u,[],@min);dy=accumarray(g,y,[],@max)-accumarray(g,y,[],@min);
  if any(du>1e-6|dy>1e-6),Q(4)=Q(4)+1;continue;end
  Q(3)=Q(3)+numel(tt)-numel(tu);u=accumarray(g,u,[],@mean);y=accumarray(g,y,[],@mean);tt=tu;
 end
 keep=tt<=max(30.1,min(60,tt(end)));tt=tt(keep);u=u(keep);y=y(keep);
 plateau=abs(u-ip)<=.05*ip;first=find(plateau,1);if isempty(first),continue;end
 partial=find(u>=.2*ip&u<.9*ip&tt<tt(first),1,'last');inc=NaN;
 if ~isempty(partial)&&u(first)>u(partial),inc=(y(first)-y(partial))/(u(first)-u(partial));end
 [r10,gap]=estimate(tt,u,y,plateau,.01,c.maxGap);[r30,~]=estimate(tt,u,y,plateau,30,3);
 q=struct('step',step(l),'ip',ip,'v0',v0,'clock',clock,'tp',tt(first),'gap',gap,'r10',r10,'r30',r30,'inc',inc,'badPartial',isfinite(inc)&&inc<.15,'t',tt,'u',u,'y',y,'plateau',plateau,'primary',primary);
 if isempty(P),P=q;else,P(end+1)=q;end %#ok<AGROW>
end
end
function [r,gap]=estimate(t,u,y,pl,x,maxgap)
r=NaN;gap=NaN;j=find(t<=x+1e-10,1,'last');k=find(t>=x-1e-10,1,'first');if isempty(j)||isempty(k)||~all(pl(j:k)),return;end
gap=t(k)-t(j);if gap>maxgap,return;end
if j==k,b=0;else,b=(x-t(j))/gap;end
r=((1-b)*y(j)+b*y(k))/((1-b)*u(j)+b*u(k));if r<=0,r=NaN;end
end
function [M,E,info]=fitCell(P,c)
M=zeros(0,5);E=zeros(0,1);info=[0 0 NaN NaN 0];if numel(P)<3,return;end
% Last whole pulse holdout. Require early plateau samples in train and holdout.
tr=1:numel(P)-1;va=numel(P);if ~any(P(va).plateau&P(va).t<=.025)||~any(arrayfun(@(q)any(q.plateau&q.t<=.025),P(tr))),return;end
info(2)=1;best=Inf;
for edge=1:3
 G=zeros(1+numel(c.tau));h=zeros(size(G,1),1);yy=0;feat=cell(numel(P),1);fullFeat=feat;
 for j=1:numel(P)
  q=P(j);F=features(q.t,q.u,c.tau,edge);fullFeat{j}=F;sel=q.plateau&q.t<=30+1e-9;F=F(sel,:);y=q.y(sel);tt=q.t(sel);
  if isempty(y),continue;end
  % equal pulse, equal occupied log time bin; no voltage interpolation in fit
  bins=floor(4*log10(max(tt,1e-5)));[~,~,g]=unique(bins);n=accumarray(g,1);ww=1./n(g);ww=ww/sum(ww);scale=max(5,max(abs(y)));
  feat{j}={F,y,tt,ww,scale};if j~=va,X=F/scale;z=y/scale;G=G+X'*(X.*ww);h=h+X'*(z.*ww);yy=yy+sum(ww.*z.^2);end
 end
 if any(cellfun('isempty',feat)),continue;end
 for order=1:2
  for fix=[0 .15 .175 .20 .225 .25 .275 .30]
   [m,~,ix,beta]=gridFit(G,h,yy,c.tau,order,fix);if isempty(ix)||m(1)<=0,continue;end
   info(1)=info(1)+1;[re,~]=acir(m);if re<c.acMin||re>c.acMax,continue;end
   ge=nan(numel(P),1);ee=ge;
   for j=1:numel(P),f=feat{j};d=f{1}(:,ix)*beta-f{2};ge(j)=sqrt(sum(f{4}.*d.^2))/f{5};early=f{3}<=.025;if any(early),ee(j)=sqrt(mean(d(early).^2));end,end
   score=ge(va)+ee(va)/100;if score<best,best=score;info(3:4)=[ge(va) ee(va)];end
   te=ee(tr);te=te(isfinite(te));if isempty(te),continue;end
   if max(ge(tr))<=c.globalTol&&ge(va)<=c.globalTol&&max(te)<=c.earlyTol&&ee(va)<=c.earlyTol
    info(5)=info(5)+1;
    % Keep only models still matching fast observations after anchoring R30.
    rr=[P.r30];rr=rr(isfinite(rr));if isempty(rr),continue;end
    scale30=median(rr)/stepRmany(m,30);
    if re*scale30<c.acMin||re*scale30>c.acMax,continue;end
    de=[];ge2=nan(numel(P),1);ee2=ge2;
    for j=1:numel(P)
      f=feat{j};d=f{1}(:,ix)*beta*scale30-f{2};ge2(j)=sqrt(sum(f{4}.*d.^2))/f{5};
      early=f{3}<=.025;if any(early),ee2(j)=sqrt(mean(d(early).^2));end
      q=P(j);if isfinite(q.r10)
        yp=fullFeat{j}(:,ix)*beta*scale30;
        [rp,~]=estimate(q.t,q.u,yp,q.plateau,.01,c.maxGap);
        if isfinite(rp),de(end+1)=(rp-q.r10)*q.ip;end %#ok<AGROW>
      end
    end
    e2=ee2(isfinite(ee2));
    if numel(de)<2||~isfinite(ee2(va))||isempty(e2)||max(ge2)>c.globalTol||max(e2)>c.earlyTol||abs(median(de))>c.anchorTol||max(abs(de))>c.earlyTol,continue;end
    M(end+1,:)=m;E(end+1,1)=ge2(va)+ee2(va)/100; %#ok<AGROW>
   end
  end
 end
end
end
function F=features(t,u,tau,edge)
z=zeros(numel(t),numel(tau));x=t(1)./tau;
if edge==1,z(1,:)=-expm1(-x)*u(1);elseif edge==2,z(1,:)=rampFrac(x)*u(1);end
for j=2:numel(t),x=(t(j)-t(j-1))./tau;b=-expm1(-x);z(j,:)=exp(-x).*z(j-1,:)+b*u(j-1)+rampFrac(x)*(u(j)-u(j-1));end
F=[u,z];
end
function f=rampFrac(x)
f=zeros(size(x));k=x>=1e-4;f(k)=1+expm1(-x(k))./x(k);f(~k)=x(~k)/2-x(~k).^2/6+x(~k).^3/24;
end
function runHyp(name,m,w,c,showPlots)
fprintf('\n%s normalized cell parameters R0 R1 tau1 R2 tau2 R10step R30step (mOhm,s)\n',name);
for j=1:6,fprintf('%d',j);fprintf(' %.7g',[m(j,:) stepRmany(m(j,:),.01) stepRmany(m(j,:),30)]);fprintf('\n');end
for edge=[.01 .0001]
 R0=c.Ns*m(:,1)/1000+w;R1=c.Ns*m(:,2)/1000;R2=c.Ns*m(:,4)/1000;E=c.Ns*c.OCV;
 on=@(t,z)rc4(z,R0,R1,R2,m(:,3),m(:,5),E,c.P*min(max(t/edge,0),1));off=@(~,z)rc4(z,R0,R1,R2,m(:,3),m(:,5),E,0);
 opt=odeset('RelTol',1e-8,'AbsTol',1e-9,'MaxStep',5*c.dt);
 [t,z]=ode15s(on,linspace(0,.01,1001),zeros(12,1),opt);[t2,z2]=ode15s(off,linspace(.01,.1,9001),z(end,:)',opt);
 tt=[t;t2];zz=[z;z2];p=[c.P*min(t/edge,1);zeros(size(t2))];I=zeros(numel(tt),6);
 for j=1:numel(tt),i=busSolve(E-zz(j,1:6)'-zz(j,7:12)',R0,p(j));I(j,:)=i';end
 d=max(I,[],2)-min(I,[],2);[pk,j]=max(d(1:1001));post=max(d(1002:end));
 fprintf('%s edge %.3fms cutoff 10ms | rampPeak %.3f A at %.3fms | spread10- %.3f | postPeak %.3f | minPost %.3f | peakRack %.3f\n',name,edge*1000,pk,t(j)*1000,d(1001),post,min(min(I(1002:end,:))),max(I(:)));
 fprintf(' I10-');fprintf(' %.3f',I(1001,:));fprintf(' | I10+');fprintf(' %.3f',I(1002,:));fprintf('\n');
 fprintf(' Spread peak decline at 10- = %.3f A (%.3f%%); screen >5%% = %d\n',pk-d(1001),100*(pk-d(1001))/max(pk,eps),t(j)<.0099&&d(1001)<.95*pk);
 [rp,ri]=max(I(1:1001,:),[],1);fprintf(' Individual rack peak decline [rack, time ms, A, percent]:');for b=1:6,fprintf(' (%d %.3f %.3f %.3f)',b,t(ri(b))*1000,rp(b)-I(1001,b),100*(rp(b)-I(1001,b))/max(rp(b),eps));end;fprintf('\n');
 if showPlots,figure('Name',sprintf('%s %.1fms edge',name,edge*1000));plot(tt*1000,I);grid on;xlabel('ms');ylabel('Rack current A');xlim([0 30]);end
end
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
fprintf('%s | Ranchor=%.6f | Vdc=%.3f | Spread10minus=%.3f A | I=',name,r,V,max(I)-min(I));fprintf(' %.3f',I);fprintf('\n');
end

function dz=rc4(z,R0,R1,R2,tau1,tau2,E,P)
i=busSolve(E-z(1:6)-z(7:12),R0,P);dz=[(R1.*i-z(1:6))./tau1;(R2.*i-z(7:12))./tau2];
end

function [I,V]=busSolve(E,R,P)
G=sum(1./R);Eb=sum(E./R)/G;d=Eb^2-4*P/G;assert(d>=0,'BESS:BusDomain','No high-voltage constant-power solution.');
V=(Eb+sqrt(d))/2;assert(V>0);I=(E-V)./R;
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


function x=numcol(x)
if isnumeric(x) || islogical(x), x=double(x); else, x=str2double(string(x)); end
x=x(:);
end

