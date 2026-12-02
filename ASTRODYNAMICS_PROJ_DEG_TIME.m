clc;
clear;
close all;

% Import Excel data
data = readmatrix('Satellite2_Classical_Orbit_Elements.csv.xlsx');
% Extract time and RAAN
time = data(:,1);
RAAN = data(:,5);

% Plot RAAN vs time
figure;
plot(time, RAAN, 'LineWidth', 1.5);

xlabel('Time (minutes)');
ylabel('RAAN (degrees)');
title('RAAN vs Time');
grid on;

% Calculate slope
p = polyfit(time, RAAN, 1);

slope = p(1);
intercept = p(2);

fprintf('Slope = %.6f degrees/minute\n', slope);
fprintf('Slope = %.6f degrees/hour\n', slope*60);