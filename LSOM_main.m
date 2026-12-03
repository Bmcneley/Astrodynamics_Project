% AERE 3510 - Lunar Surface Observation Mission
% Units: km, s, radians. Base MATLAB, R2016b or later.
clear; 
clc;
close all
muE=398600.4418; 
RE=6378.137; JE=1.08263e-3;
muM=4902.8;
RM=1737.4;
JM=2.0335e-4;
C22=2.2382e-5;
muS=1.3271244e11; 
D=384400;
DS=149597870.7;
rE=RE+400; 
rM=RM+100; 
iE=deg2rad(28.5);
a=(rE+D)/2;
e=(D-rE)/(D+rE);
vE=sqrt(muE/rE);
vp=sqrt(muE*(2/rE-1/a));
va=sqrt(muE*(2/D-1/a));
vMoon=sqrt(muE/D);
TOF=pi*sqrt(a^3/muE);
dvTLI=vp-vE;
vinf=abs(vMoon-va);
vHyp=sqrt(vinf^2+2*muM/rM);
vCirc=sqrt(muM/rM);
dvLOI=vHyp-vCirc;
TE=2*pi*sqrt(rE^3/muE);
TM=2*pi*sqrt(rM^3/muM);
nE=2*pi/TE;
RAANdot=-1.5*nE*JE*(RE/rE)^2*cos(iE);
phase=180-rad2deg(vMoon/D*TOF);
opt=odeset('RelTol',1e-10,'AbsTol',1e-10);
[t,Y]=ode45(@(~,s) twoBody(s,muE),linspace(0,TOF,1200),[rE;0;0;0;vp;0],opt);
r=vecnorm(Y(:,1:3),2,2);
speed=vecnorm(Y(:,4:6),2,2);
vTheory=sqrt(muE*(2./r-1/a));

% Solar tidal sensitivity: fixed Sun direction.
[~,YS]=ode45(@(~,s) twoBody(s,muE)+[zeros(3,1);third(s(1:3),[DS;0;0],muS)],t,[rE;0;0;0;vp;0],opt);
as=zeros(size(t));
for k=1:numel(t) 
    as(k)=norm(third(Y(k,1:3)',[DS;0;0],muS)); 
end

% Lunar orbit: nominal polar plane x-z; initial node assumed.

s0=[rM;0;0;0;0;vCirc];

[tl,YL]=ode45(@(~,s) twoBody(s,muM),linspace(0,TM,500),s0,opt);

% Degree-2 rotating lunar gravity + Earth third-body tide.
w=2*pi/(27.321661*86400);
f=@(t,s) lunarRHS(t,s,muM,RM,JM,C22,w,muE,D);
Tend=30*86400;
ts=linspace(0,Tend,12001);

[tu,YU]=ode45(f,ts,s0,opt);
% Illustrative circularization at current radius every 5 days.
% Does not restore exact altitude, node or inclination.
state=s0; tc=[]; YC=[]; burns=[]; bt=[];
for day=0:5:25
    times=linspace(day*86400,(day+5)*86400,2001);
    [tt,yy]=ode45(f,times,state,opt);
    tc=[tc;tt]; YC=[YC;yy]; %#ok<AGROW>
    state=yy(end,:)';
    if day<25
        p=state(1:3); v=state(4:6); h=cross(p,v);
        tangent=cross(h,p); tangent=tangent/norm(tangent);
        vnew=sqrt(muM/norm(p))*tangent;
        burns(end+1)=norm(vnew-v); bt(end+1)=day+5; %#ok<SAGROW>
        state(4:6)=vnew;
    end
end
dvSK=sum(burns); altU=vecnorm(YU(:,1:3),2,2)-RM; altC=vecnorm(YC(:,1:3),2,2)-RM;

fprintf('Transfer a = %.3f km; e = %.6f\n',a,e);
fprintf('LEO speed %.4f km/s, period %.2f min\n',vE,TE/60);
fprintf('TLI %.4f km/s; TOF %.4f days; ideal lunar phase %.2f deg\n',dvTLI,TOF/86400,phase);
fprintf('Arrival Earth-relative %.4f; lunar v_inf %.4f km/s\n',va,vinf);
fprintf('LOI %.4f km/s; lunar speed %.4f km/s; period %.2f min\n',dvLOI,vCirc,TM/60);
fprintf('Primary DV %.4f km/s\n',dvTLI+dvLOI);
fprintf('Earth J2 node drift %.4f deg/day\n',rad2deg(RAANdot)*86400);
fprintf('Max solar tide %.4g m/s^2; solar sensitivity endpoint difference %.2f km\n',max(as)*1000,norm(YS(end,1:3)-Y(end,1:3)));
fprintf('Transfer final radius error %.6f km; max vis-viva error %.3g km/s\n',abs(r(end)-D),max(abs(speed-vTheory)));
fprintf('Uncontrolled altitude range %.2f to %.2f km\n',min(altU),max(altU));
fprintf('Controlled altitude range %.2f to %.2f km\n',min(altC),max(altC));
fprintf('Illustrative stationkeeping %.3f m/s; total with SK %.4f km/s\n',1000*dvSK,dvTLI+dvLOI+dvSK);
disp(table(bt(:),1000*burns(:),'VariableNames',{'Day','Correction_m_s'}));
q=linspace(0,2*pi,500); out='LSOM_figures'; if ~exist(out,'dir'), mkdir(out); end
figure; plot(Y(:,1),Y(:,2),'b','LineWidth',2); hold on; plot(RE*cos(q),RE*sin(q),'k',rE*cos(q),rE*sin(q),'g',D*cos(q),D*sin(q),'--'); plot(-D,0,'ro'); axis equal; grid on; xlabel('x (km)'); ylabel('y (km)'); title('Ideal Earth-centered transfer'); legend('Transfer','Earth','Parking orbit','Moon orbital radius','Ideal encounter proxy'); saveas(gcf,fullfile(out,'01_transfer.png'));
figure; plot(t/86400,speed,'b',t/86400,vTheory,'--r'); grid on; xlabel('Time (days)'); ylabel('Earth-relative speed (km/s)'); title('Transfer velocity: numerical vs vis-viva'); legend('ODE45','Analytical'); saveas(gcf,fullfile(out,'02_speed.png'));
figure; plot3(YL(:,1),YL(:,2),YL(:,3),'b','LineWidth',2); hold on; [x,y,z]=sphere(40); surf(RM*x,RM*y,RM*z,'FaceAlpha',.6,'EdgeColor','none'); axis equal; grid on; xlabel('x (km)'); ylabel('y (km)'); zlabel('z (km)'); title('100 km polar lunar orbit'); saveas(gcf,fullfile(out,'03_lunar.png'));
figure; plot(tu/86400,altU,tc/86400,altC); grid on; xlabel('Time (days)'); ylabel('Altitude (km)'); title('Degree-2 lunar gravity: altitude sensitivity'); legend('Uncontrolled','Periodic circularization'); saveas(gcf,fullfile(out,'04_altitude.png'));
figure; plot(t/86400,1000*as); grid on; xlabel('Time (days)'); ylabel('Solar tidal acceleration (m/s^2)'); title('Solar third-body sensitivity'); saveas(gcf,fullfile(out,'05_solar.png'));
figure; bar(1000*[dvTLI dvLOI dvSK]); set(gca,'XTickLabel',{'TLI','LOI','Stationkeeping'}); ylabel('Delta-V (m/s)'); grid on; title('Illustrative maneuver budget'); saveas(gcf,fullfile(out,'06_budget.png'));
function ds=twoBody(s,mu)
p=s(1:3); ds=[s(4:6);-mu*p/norm(p)^3];
end
function a=third(p,b,mu)
a=mu*((b-p)/norm(b-p)^3-b/norm(b)^3);
end
function ds=lunarRHS(t,s,mu,R,J,C,w,muE,D)
 p=s(1:3); ang=w*t; B=[cos(ang) -sin(ang) 0;sin(ang) cos(ang) 0;0 0 1];
 u=B'*p; r=norm(u); x=u(1); y=u(2); z=u(3);
 Q=J/2*(r^2-3*z^2)+3*C*(x^2-y^2);
 g=[(J+6*C)*x;(J-6*C)*y;-2*J*z];
 ap=B*(mu*R^2*(g/r^5-5*Q*u/r^7));
 ds=twoBody(s,mu)+[zeros(3,1);ap+third(p,B*[D;0;0],muE)];
end

%Find RAAN and True Anomaly
%Moon position at arrival, 19 Dec 2026 23:33:45.360 UTC (ICRF), from lunar ephemeris
alphaM=deg2rad(27.5202); %Right ascension
deltaM=deg2rad(16.4499); %Declination
dMoon=373098.7; %Earth-Moon distance at arrival [km]
uM=asin(sin(deltaM)/sin(iE)); %Argument of latitude of Moon direction
RAANstk=mod(rad2deg(alphaM-atan2(sin(uM)*cos(iE),cos(uM))),360);
TAstk=mod(rad2deg(uM)+180,360); %TLI point opposite Moon at arrival
fprintf('STK initial state: RAAN %.3f deg, TA %.3f deg\n',RAANstk,TAstk);