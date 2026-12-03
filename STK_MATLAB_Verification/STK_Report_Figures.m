%AERE 3510 Lunar Orbiter: STK post-processing and report figures
%Reads the STK exports, prints the analytical vs. STK comparison values,
%and saves the report figures (Sections 5.1, 5.3, 6.2, 6.3, 6.4) as PNG.
%Put this script in the same folder as the CSV files. Needs R2020a or later.
clear; clc; close all

%STK export file names
f1='Satellite1_Segment_Summary.csv'; %Two-body verification, Propagate segment summary
f2='Satellite2_Classical_Orbit_Elements.csv'; %Parking orbit J2 run
f3pv='Satellite3_J2000_Position_Velocity.csv'; %Transfer, J2000 position and velocity
f3mcs='Satellite3_MCS_Summary.csv'; %Transfer, MCS summary (TLI and LOI delta-V)
f3arr='Satellite3_Segment_Summary_TOMOON.csv'; %Transfer, ToMoon segment summary
f3rel='Satellite3_Moon_Relative.csv'; %OPTIONAL: Satellite 3 Vectors(ICRF) Moon report (Moon path + Moon-relative speed)
f4='Satellite4_Moon_Relative.csv'; %30-day lunar orbit, Vectors(ICRF) Moon report
out='STK_figures'; if ~exist(out,'dir'), mkdir(out); end

%Constants (same as analytical script)
muE=398600.4418; RE=6378.137; JE=1.08263e-3;
muM=4902.8; RM=1737.4; JM=2.0335e-4; C22=2.2382e-5;
D=384400; rE=RE+400; rM=RM+100; iE=deg2rad(28.5);
w=2*pi/(27.321661*86400); %Lunar rotation rate [rad/s]
pole=[cosd(66.5392)*cosd(269.9949),cosd(66.5392)*sind(269.9949),sind(66.5392)]; %IAU lunar spin axis, J2000

%Analytical values
a=(rE+D)/2; e=(D-rE)/(D+rE);
vE=sqrt(muE/rE); vp=sqrt(muE*(2/rE-1/a)); va=sqrt(muE*(2/D-1/a));
vMoon=sqrt(muE/D); TOF=pi*sqrt(a^3/muE); dvTLI=vp-vE;
vinf=abs(vMoon-va); vCirc=sqrt(muM/rM); dvLOI=sqrt(vinf^2+2*muM/rM)-vCirc;
TM=2*pi*sqrt(rM^3/muM); %Lunar orbit period [s]
RAANdot=-1.5*sqrt(muE/rE^3)*JE*(RE/rE)^2*cos(iE)*180/pi*86400; %[deg/day]

%Satellite 1: two-body verification
s1=fileread(f1);
a1=grabValue(s1,'Semimajor Axis =',1);
e1=grabValue(s1,'Eccentricity =',1);
ra1=grabValue(s1,'Radius Of Apoapsis =',1);
tof1=grabValue(s1,'Duration =',1);
fprintf('SATELLITE 1: two-body verification (Section 6.5)\n');
fprintf('%-26s %14s %14s %10s\n','Quantity','Analytical','STK','Diff (%)');
printRow('Semi-major axis (km)',a,a1);
printRow('Eccentricity',e,e1);
printRow('Apoapsis radius (km)',D,ra1);
printRow('Time of flight (s)',TOF,tof1);

%Satellite 2: parking orbit J2
T2=readtable(f2,'VariableNamingRule','preserve');
t2=stkTime(T2{:,1}); t2d=days(t2-t2(1));
RAAN2=rad2deg(unwrap(deg2rad(T2{:,5}))); %Column 5 = RAAN, unwrapped to remove the 0/360 jump
p2=polyfit(t2d,RAAN2,1);
fprintf('\nSATELLITE 2: Earth J2 nodal regression (Section 5.1)\n');
fprintf('%-26s %14s %14s %10s\n','Quantity','Analytical','STK','Diff (%)');
printRow('RAAN rate (deg/day)',RAANdot,p2(1));

fig=figure('Position',[100 100 750 420]);
plot(t2d*24,RAAN2,'b','LineWidth',2); hold on; grid on
plot(t2d*24,RAANdot*t2d,'--r','LineWidth',1.5);
xlabel('Time since 15 Dec 2026 00:00 UTC (hours)'); ylabel('RAAN (deg)');
title('Parking orbit nodal regression due to Earth J_2');
legend(sprintf('STK J2Perturbation (fit %.3f deg/day)',p2(1)),sprintf('Analytical (%.2f deg/day)',RAANdot),'Location','northeast');
print(fig,fullfile(out,'Fig_RAAN_J2'),'-dpng','-r200');

%Satellite 3: transfer and LOI summary values
mcs=fileread(f3mcs);
dvTLIstk=grabValue(mcs,'DeltaV Magnitude:',1)/1000; %First maneuver = TLI [km/s]
dvLOIstk=grabValue(mcs,'DeltaV Magnitude:',2)/1000; %Second maneuver = LOI [km/s]
s3=fileread(f3arr);
altArr=grabValue(s3,'Altitude =',1);
incArr=grabValue(s3,'Inclination =',1);
aHyp=grabValue(s3,'Semimajor Axis =',1);
tofSTK=grabValue(s3,'Duration =',1);
vinfSTK=sqrt(-muM/aHyp); %Hyperbolic excess speed from Moon-centered SMA
fprintf('\nSATELLITE 3: analytical vs. STK (Section 6.6)\n');
fprintf('%-26s %14s %14s %10s\n','Quantity','Analytical','STK','Diff (%)');
printRow('TLI delta-V (m/s)',1000*dvTLI,1000*dvTLIstk);
printRow('LOI delta-V (m/s)',1000*dvLOI,1000*dvLOIstk);
printRow('Total delta-V (m/s)',1000*(dvTLI+dvLOI),1000*(dvTLIstk+dvLOIstk));
printRow('Time of flight (days)',TOF/86400,tofSTK/86400);
printRow('Periselene altitude (km)',100,altArr);
printRow('v_inf at Moon (km/s)',vinf,vinfSTK);
fprintf('%-26s %14.2f %14.2f\n','Arrival inclination (deg)',90,incArr);

%Satellite 3: trajectory and burns
T3=readtable(f3pv,'VariableNamingRule','preserve');
t3=stkTime(T3{:,1}); t3d=days(t3-t3(1));
R3=T3{:,2:4}; V3=T3{:,5:7}; %Columns 2-4 = position [km], 5-7 = velocity [km/s]
spd3=vecnorm(V3,2,2);
jumps=find(abs(diff(spd3))>0.5); %Impulsive burns show up as large speed steps
iTLI=jumps(1)+1; iLOI=jumps(end)+1; %First row after each burn
haveRel=isfile(f3rel);
if haveRel
    T3m=readtable(f3rel,'VariableNamingRule','preserve');
    tm3=stkTime(T3m{:,1});
    [ts,iu]=unique(seconds(t3-t3(1))); %Remove repeated epochs before interpolating
    posSat=interp1(ts,R3(iu,:),seconds(tm3-t3(1)),'spline');
    moonPos=posSat+T3m{:,2:4}; %Moon = spacecraft + (spacecraft-to-Moon vector)
    vRel=vecnorm(T3m{:,16:18},2,2); %Columns 16-18 = derivative of Moon vector = relative velocity
else
    fprintf('\nNote: %s not found, so the Moon path and Moon-relative speed panel are skipped.\n',f3rel);
end

%Figure: transfer trajectory (Section 6.2)
fig=figure('Position',[100 100 850 700]);
plot3(R3(1:iLOI,1)/1e3,R3(1:iLOI,2)/1e3,R3(1:iLOI,3)/1e3,'b','LineWidth',1.8); hold on; grid on
[xs,ys,zs]=sphere(40);
surf(6*RE/1e3*xs,6*RE/1e3*ys,6*RE/1e3*zs,'FaceColor',[0.3 0.55 0.85],'EdgeColor','none','FaceAlpha',0.6);
leg={'Spacecraft (STK Satellite 3)','Earth (drawn 6x scale)'};
if haveRel
    k=tm3<=t3(iLOI);
    plot3(moonPos(k,1)/1e3,moonPos(k,2)/1e3,moonPos(k,3)/1e3,'--','Color',[0.5 0.5 0.5],'LineWidth',1.2);
    leg{end+1}='Moon path during transfer';
end
plot3(R3(iTLI,1)/1e3,R3(iTLI,2)/1e3,R3(iTLI,3)/1e3,'go','MarkerFaceColor','g','MarkerSize',8);
plot3(R3(iLOI,1)/1e3,R3(iLOI,2)/1e3,R3(iLOI,3)/1e3,'ro','MarkerFaceColor','r','MarkerSize',8);
leg=[leg,{['TLI, ' char(t3(iTLI))],['LOI, ' char(t3(iLOI))]}];
xlabel('x (10^3 km)'); ylabel('y (10^3 km)'); zlabel('z (10^3 km)');
title('Earth-Moon transfer, Earth-centered inertial (J2000)');
legend(leg,'Location','northwest'); axis equal; view(-60,25);
print(fig,fullfile(out,'Fig_Transfer_Trajectory'),'-dpng','-r200');

%Figure: velocity profile (Section 6.4)
fig=figure('Position',[100 100 1150 430]);
subplot(1,2,1);
plot(t3d(1:iLOI),spd3(1:iLOI),'b','LineWidth',1.6); hold on; grid on
xline(t3d(iTLI),':g','LineWidth',1.5); xline(t3d(iLOI),':r','LineWidth',1.5);
text(t3d(iTLI)+0.15,spd3(iTLI)-0.6,sprintf('TLI: %.2f to %.2f km/s\n(\\DeltaV = %.3f km/s)',spd3(iTLI-1),spd3(iTLI),dvTLIstk),'FontSize',9);
xlabel('Time since 15 Dec 2026 00:00 UTC (days)'); ylabel('Earth-relative speed (km/s)');
title('(a) Earth-relative speed, parking orbit to LOI');
subplot(1,2,2);
if haveRel
    th=hours(tm3-t3(iLOI)); k=th>-12&th<2;
    plot(th(k),vRel(k),'b.-','LineWidth',1.4,'MarkerSize',6); hold on; grid on
    xline(0,':r','LineWidth',1.5);
    text(-11,max(vRel(k))-0.1,sprintf('LOI: \\DeltaV = %.3f km/s (retrograde)',dvLOIstk),'FontSize',9);
    xlabel('Time from LOI (hours)'); ylabel('Moon-relative speed (km/s)');
    title('(b) Moon-relative speed at arrival');
else
    axis off; text(0.1,0.5,'Export Satellite3\_Moon\_Relative.csv for this panel','FontSize',10);
end
print(fig,fullfile(out,'Fig_Velocity_Profile'),'-dpng','-r200');

%Satellite 4: 30-day lunar orbit
T4=readtable(f4,'VariableNamingRule','preserve');
t4=stkTime(T4{:,1}); t4d=days(t4-t4(1));
r4=-T4{:,2:4}; %Columns 2-4 = spacecraft-to-Moon vector, negated to Moon-to-spacecraft [km]
v4=-T4{:,16:18}; %Columns 16-18 = vector derivative, negated to Moon-relative velocity [km/s]
rr4=vecnorm(r4,2,2); alt4=rr4-RM;
h4=cross(r4,v4,2);
inc4=acosd((h4*pole')./vecnorm(h4,2,2)); %Inclination to lunar equator
En=sum(v4.^2,2)/2-muM./rr4; a4=-muM./(2*En);
e4=vecnorm(cross(v4,h4,2)/muM-r4./rr4,2,2);
rp4=a4.*(1-e4)-RM; ra4=a4.*(1+e4)-RM; %Osculating periselene and aposelene altitude

%Station-keeping estimate: restore 100 km circular orbit every 5 days
burnDays=5:5:30; dvSKstk=zeros(size(burnDays));
for j=1:numel(burnDays)
    [~,i1]=min(abs(t4d-burnDays(j))); [~,i0]=min(abs(t4d-(burnDays(j)-5)));
    dvSKstk(j)=vCirc/4*(abs(rp4(i1)-rp4(i0))+abs(ra4(i1)-ra4(i0)))/rM; %Small-eccentricity correction cost
end

%MATLAB degree-2 model for comparison (same model as the analytical script)
opt=odeset('RelTol',1e-10,'AbsTol',1e-10);
fprintf('\nRunning MATLAB degree-2 lunar model for 30 days (about a minute)...\n');
[tu,YU]=ode45(@(t,s) lunarRHS(t,s,muM,RM,JM,C22,w,muE,D),linspace(0,30*86400,12001),[rM;0;0;0;0;vCirc],opt);
altU=vecnorm(YU(:,1:3),2,2)-RM;

fprintf('\nSATELLITE 4: 30-day lunar orbit (Sections 5.3 and 5.4)\n');
fprintf('STK altitude range:            %.1f to %.1f km\n',min(alt4),max(alt4));
fprintf('MATLAB degree-2 altitude range: %.1f to %.1f km\n',min(altU),max(altU));
fprintf('STK max eccentricity:           %.4f\n',max(e4));
fprintf('STK inclination range:          %.2f to %.2f deg\n',min(inc4),max(inc4));
fprintf('Station-keeping (5-day corrections): %.1f m/s over 30 days\n',1000*sum(dvSKstk));
disp(table(burnDays(:),1000*dvSKstk(:),'VariableNames',{'Day','Correction_m_s'}));

%Figure: lunar orbit (Section 6.3)
fig=figure('Position',[100 100 750 700]);
surf(RM*xs,RM*ys,RM*zs,'FaceColor',[0.75 0.75 0.75],'EdgeColor','none','FaceAlpha',0.45); hold on; grid on
plot3(r4(1:3:end,1),r4(1:3:end,2),r4(1:3:end,3),'Color',[0.3 0.6 0.9],'LineWidth',0.4);
k=t4d<=TM/86400;
plot3(r4(k,1),r4(k,2),r4(k,3),'r','LineWidth',2.2);
plot3([-1 1]*2600*pole(1),[-1 1]*2600*pole(2),[-1 1]*2600*pole(3),'k--','LineWidth',1.5);
xlabel('x (km)'); ylabel('y (km)'); zlabel('z (km)'); axis equal; view(-150,15);
xlim([-2600 2600]); ylim([-2600 2600]); zlim([-2600 2600]);
title({'100 km polar lunar orbit, Moon-centered inertial (J2000 axes)','STK Satellite 4: orbit passes over both lunar poles'});
legend('Moon','30-day trace',sprintf('First revolution (%.1f min)',TM/60),'Lunar spin axis','Location','northwest');
print(fig,fullfile(out,'Fig_Lunar_Orbit'),'-dpng','-r200');

%Figure: lunar orbit element history (Sections 5.3 and 6.3)
fig=figure('Position',[100 100 900 850]);
subplot(3,1,1);
plot(t4d,alt4,'Color',[0.6 0.8 1],'LineWidth',0.3); hold on; grid on
plot(t4d,rp4,'b','LineWidth',1.3); plot(t4d,ra4,'--','Color',[0 0 0.5],'LineWidth',1.3);
plot(tu/86400,altU,'r','LineWidth',1.2);
ylabel('Altitude (km)'); title('Lunar orbit element history over 30 days');
legend('STK altitude (LP165P + Earth + Sun)','STK periselene altitude','STK aposelene altitude','MATLAB degree-2 model','Location','southwest','NumColumns',2);
subplot(3,1,2);
plot(t4d,e4,'b','LineWidth',1.2); grid on; ylabel('Eccentricity (-)');
subplot(3,1,3);
plot(t4d,inc4,'b','LineWidth',1.2); grid on;
ylabel('Inclination to lunar equator (deg)'); xlabel(['Time since ' char(t4(1)) ' UTC (days)']);
print(fig,fullfile(out,'Fig_Lunar_Element_History'),'-dpng','-r200');

fprintf('\nFigures saved to folder: %s\n',out);

function t=stkTime(c)
%Convert an STK time column to datetime
if isdatetime(c)
    t=c;
else
    t=datetime(c,'InputFormat','dd MMM yyyy HH:mm:ss.SSS');
end
end

function val=grabValue(txt,label,k)
%Return the k-th number that follows label in an STK summary file
tok=regexp(txt,[label '\s*([-+\d.eE]+)'],'tokens');
val=str2double(tok{k}{1});
end

function printRow(name,an,st)
%Print one analytical vs. STK comparison row
fprintf('%-26s %14.4f %14.4f %10.3f\n',name,an,st,100*(st-an)/an);
end

function ds=twoBody(s,mu)
p=s(1:3); ds=[s(4:6);-mu*p/norm(p)^3];
end

function acc=third(p,b,mu)
acc=mu*((b-p)/norm(b-p)^3-b/norm(b)^3);
end

function ds=lunarRHS(t,s,mu,R,J,C,w,muE,D)
p=s(1:3); ang=w*t; B=[cos(ang) -sin(ang) 0;sin(ang) cos(ang) 0;0 0 1];
u=B'*p; r=norm(u); x=u(1); y=u(2); z=u(3);
Q=J/2*(r^2-3*z^2)+3*C*(x^2-y^2);
g=[(J+6*C)*x;(J-6*C)*y;-2*J*z];
ap=B*(mu*R^2*(g/r^5-5*Q*u/r^7));
ds=twoBody(s,mu)+[zeros(3,1);ap+third(p,B*[D;0;0],muE)];
end
