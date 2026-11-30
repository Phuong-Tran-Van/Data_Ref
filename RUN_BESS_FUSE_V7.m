function RUN_BESS_FUSE_V7(showPlot)
% Standalone engineering sensitivity, not a protection or life validation.
% No data files, network, or output files. MATLAB base (ode15s).
if nargin<1, showPlot=false; end
E=416*3.332; P=1.25e6; tf=0.100; cut=0.010; dt=1e-5;
% V6 M2_MAX_RAMP_CONTRAST printed normalized cell-equivalent parameters.
r0=416e-3*[.204615 repmat(.22735,1,4) .2544589]';
r1=416e-3*[.02947807 repmat(.03275342,1,4) .03358902]';
r2=416e-3*[.1796397 repmat(.1995997,1,4) .2171863]';
tau1=.1778279; tau2=17.78279;
wire=1e-3*[.27888 repmat((.27888+1.15920)/2,1,4) 1.15920]';
rf=102/250^2; R=r0+wire+2*rf;
Lgrid=1e-6*[10 10 10 10 10 10;5 10 10 10 10 20;1 10 10 10 10 100];
Cgrid=1e-3*[1 10 50]; edges=[.010 .0001];
opt=odeset('RelTol',1e-7,'AbsTol',1e-8,'MaxStep',1e-4);
assert(all(R>0)&&all(r1>=0)&&all(r2>=0));
fprintf('\n=== BEGIN BESS FUSE V7 TEXT ===\n');
fprintf('V6 M2 printed parameters; 6x416S; equal E; all contactors closed; initial zero currents/polarization; Vdc=OCV (fully precharged).\n');
fprintf('Pdc 1.25MW; sign + discharge/- charge; two fuse per rack, each R=%.6f mOhm from rated loss, not cold measured.\n',rf*1000);
fprintf('L and C hypothetical, no mutual L, no PCS limits or switch model. 10ms linear ramp then cutoff; 0.1ms edge/10ms cutoff is a SEPARATE hypothetical pulse.\n');
fprintf('I2t per individual fuse (same current through both); 0-100ms, not thermal life or guaranteed fuse clearing. Ref pre-arcing I2t=20000 A2s (verify lot datasheet).\n');
fprintf('L sets uH: [10 x6], [5 10 10 10 10 20], [1 10 10 10 10 100] stress-only. C mF: 1 10 50.\n');
for s=[1 -1]
    g=sum(1./R); v=(E+sqrt(E^2-4*s*P/g))/2; ii=(E-v)./R;
    fprintf('OHMIC sign=%+d V=%.3f peakAbs=%.3f spread=%.3f I=',s,v,max(abs(ii)),max(ii)-min(ii)); fprintf(' %.3f',ii); fprintf('\n');
end
fprintf('sign edge_ms Lset C_mF peakAbs_A peakTime_ms rack spread_A spreadTime_ms peakBeforeCut_A postPeakAbs_A maxI2t10_A2s maxI2t100_A2s longestAbove250_ms maxFuseHeat_J minV maxV\n');
best=-inf; bestData=[]; summary=zeros(36,17); k=0;
for s=[1 -1]
 for edge=edges
  for il=1:size(Lgrid,1)
   L=Lgrid(il,:)';
   for C=Cgrid
    y0=[zeros(18,1); E]; t=[]; y=[];
    bounds=unique([0 edge cut tf]);
    for j=1:numel(bounds)-1
        a=bounds(j); b=bounds(j+1); active=a<cut;
        tt=linspace(a,b,round((b-a)/dt)+1);
        [tj,yj]=ode15s(@(t,x) rhs(t,x,active,s,edge,E,P,R,r1,r2,tau1,tau2,L,C),tt,y0,opt);
        assert(abs(tj(end)-b)<1e-9 && all(isfinite(yj(:))) && all(yj(:,19)>0),'Integration failed');
        y0=yj(end,:)'; if j>1, tj=tj(2:end); yj=yj(2:end,:); end
        t=[t;tj]; y=[y;yj]; %#ok<AGROW>
    end
    I=y(:,1:6); A=abs(I); spread=max(I,[],2)-min(I,[],2);
    [pk,ix]=max(A(:)); [ip,rack]=ind2sub(size(A),ix); [sp,is]=max(spread);
    before=t<=cut+1e-12; after=t>=cut-1e-12;
    z10=trapz(t(before),I(before,:).^2,1); z100=trapz(t,I.^2,1);
    over=0;
    for r=1:6
       d=diff([false; A(:,r)>250; false]); a=find(d==1); b=find(d==-1)-1;
       if ~isempty(a), over=max(over,max(t(b)-t(a))); end
    end
    row=[s edge*1000 il C*1000 pk t(ip)*1000 rack sp t(is)*1000 max(max(A(before,:))) max(max(A(after,:))) max(z10) max(z100) over*1000 rf*max(z100) min(y(:,19)) max(y(:,19))];
    fprintf('%+d %.3f %d %.1f %.3f %.3f %d %.3f %.3f %.3f %.3f %.3f %.3f %.3f %.4f %.3f %.3f\n',row);
    k=k+1; summary(k,1:17)=row;
    if pk>best, best=pk; bestData={t,I,y(:,19),row}; end
   end
  end
 end
end
for edge=edges
 q=summary(summary(:,2)==edge*1000,:); fprintf('EDGE %.3fms: max peakAbs %.3fA, max per-fuse I2t100 %.3f A2s, cases peak>250 %d/%d\n',edge*1000,max(q(:,5)),max(q(:,13)),sum(q(:,5)>250),size(q,1));
end
fprintf('Duty: 3h charge +2h rest +2h discharge, twice/day. 4 starts/day. Actual duty current unknown.\n');
fprintf('Constant 150A example: 36.720W per fuse; 10h/day=367.2Wh per fuse; NOT actual daily loss.\n');
fprintf('20ms BMS sample may miss short pulses; no ADC peak capture/filter transfer supplied. No fuse lifetime predicted.\n');
fprintf('=== END BESS FUSE V7 TEXT ===\n');
if showPlot
 t=bestData{1}; I=bestData{2}; v=bestData{3};
 figure('Name','V7 largest conditional absolute current'); subplot(2,1,1); plot(t*1000,I); grid on; xlabel('ms'); ylabel('A (discharge positive)'); legend('R1','R2','R3','R4','R5','R6'); xlim([0 20]);
 subplot(2,1,2); plot(t*1000,v); grid on; xlabel('ms'); ylabel('Vdc (V)'); xlim([0 20]);
end
end
function dx=rhs(t,x,active,s,edge,E,P,R,r1,r2,t1,t2,L,C)
i=x(1:6); a=x(7:12); b=x(13:18); v=x(19);
if active, p=s*P*min(t/edge,1); else, p=0; end
if v<=0, error('Nonpositive DC bus'); end
dx=[(E-v-R.*i-a-b)./L;(r1.*i-a)/t1;(r2.*i-b)/t2;(sum(i)-p/v)/C];
end
