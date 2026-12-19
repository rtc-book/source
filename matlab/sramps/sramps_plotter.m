% Generates Sramps data for plot in lab exercise

clear; close all

%% Load packages

addpath('..')               % to load sibling packages
import elmech.*             % electromechanical system definition
import utils.*              % utilities like pwm function
import plotting.colors.*    % RTCBook colors
colors = plotting.colors(); % ... load them, set as default

%% Compute segments

% Lab 8's segments, as in the lab text: final position (rev), maximum
% velocity (rev/s), maximum acceleration (rev/s^2) and dwell (s).
vmax = 25.;
amax = 30.;
dwell = 1.0;
mySegs = [20.125, vmax, amax, dwell;
          40.250, vmax, amax, dwell;
          60.375, vmax, amax, dwell;
          80.500, vmax, amax, dwell;
          60.625, vmax, amax, dwell;
          40.750, vmax, amax, dwell;
          20.875, vmax, amax, dwell;
           0.000, vmax, amax, dwell];
nseg = size(mySegs, 1);

% One pass through the segments at lab 8's BTI, from the first call, as the
% T1 library's Sramps() gives it.
T = 0.005;
iseg = -1; itime = -1; xa = 0; x0 = 0; done = 0;
r = []; ta = [];
while ~done
    [xa,x0,iseg,itime,done]=Sramps(mySegs, iseg, nseg, itime, T, xa,x0);
    r(end+1)=xa;
    ta(end+1)=(length(r)-1)*T;
end

%% Save data

t_an = ta.';
r_an = r.';
dat_r = [t_an,r_an];
save(strcat('lab8_command_sramps','_make.dat'),'dat_r','-ascii');

%% Plot

figure
plot(ta,r)