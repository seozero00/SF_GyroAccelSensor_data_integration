clear all; close all; clc
%% load real gyroscope data
load ArsGyro
p = wx;
q = wy;
r = wz;
%% PLOT
Nsamples = length(p);
dt = 0.01;
figure;
t = 0:dt:(Nsamples-1)*dt; 
r2d = 180/pi;
subplot(311); plot(t,p*r2d); xlabel ('time, s'); ylabel ('p, deg /s')
subplot(312); plot(t,q*r2d); xlabel ('time, s'); ylabel ('q, deg /s')
subplot(313); plot(t,r*r2d); xlabel ('time, s'); ylabel ('r, deg /s')
%% initialization of variables
Phi = zeros(Nsamples, 1);
Theta = zeros(Nsamples, 1);
Psi = zeros(Nsamples, 1);
Phi(1) = 0; Theta(1) = 0; Psi(1) = 0;
%% integration for attitude estimation
for i=1:Nsamples-1
    sinPhi = sin(Phi(i)); cosPhi = cos(Phi(i));
    cosTheta = cos(Theta(i)); tanTheta = tan(Theta(i));
    %% Equation between body rates and euler rates
    Phi(i+1) = Phi(i) + dt*(p(i)+q(i)*sinPhi*tanTheta + r(i)*cosPhi*tanTheta);
    Theta(i+1) = Theta(i) + dt*(q(i)*cosPhi - r(i)*sinPhi);
    Psi(i+1) = Psi(i) + dt*(q(i)*sinPhi/cosTheta + r(i)*cosPhi/cosTheta);
end
%% PLOT
figure;
subplot(311); plot(t,Phi*r2d); xlabel('time, s'); ylabel('\phi, deg')
subplot(312); plot(t,Theta*r2d); xlabel('time, s'); ylabel('\theta, deg')
subplot(313); plot(t,Psi*r2d); xlabel('time, s'); ylabel('\psi, deg')
%% ========================================
%% load real accelerometer data
load ArsAccel
ax = fx ; ay = fy ; az = fz;
%% PLOT
figure;
subplot(311); plot(t, ax); xlabel ('time, s'); ylabel('ax, m/s^2')
subplot(312); plot(t, ay); xlabel ('time, s'); ylabel('ay, m/s^2')
subplot(313); plot(t, az); xlabel ('time, s'); ylabel('az , m/s^2')
%% variables for simulation
g = 9.81; % gravitational acceleration
%% Equation between euler angles and acceleration
% asin으로 Phi, Theta 계산
Theta_as = asin(ax./g);
Phi_as = asin(-ay./(g*cos(Theta)) );
% atan으로 Phi, Theta 계산
Phi_at = atan(ay./az);
Theta_at = atan(ax./sqrt(ay.^2+az.^2));
%% PLOT
figure;
subplot(211); plot(t, Phi_at*r2d);
xlabel ('time, s'); ylabel('\phi, deg')
title('using atan function')
subplot(212); plot(t, Theta_at*r2d);
xlabel ('time, s'); ylabel('\theta, deg')
title('using atan function')

figure;
subplot(211); plot(t, Phi_as*r2d);
xlabel ('time, s'); ylabel('\phi, deg')
title('using asin function')
subplot(212); plot(t, Theta_as*r2d);
xlabel ('time, s'); ylabel('\theta, deg')
title('using asin function')