%% w11 Applicatopns of Sensor Fusion: attitude estimation
%% Attitude estimation by accelerometers & gyroscopes
% 시스템 노이즈는 원래 없는게 맞지만 
% Ture dynamics는 필요 없다.
% xp = [phi, theta]';
% rates = [p, q, r]';
% measurement
% xhat = [phi_hat, theta_hat]';
% psi는 계측할수가 없다.
% px4 logging date 받아서 비교해보기!
%% Discrete Extended Kalman Filter
clear all; close all; clc
r2d = 180/pi;
%% load real gyroscope data
load ArsGyro
p = wx; q = wy; r = wz;
%% load real accelerometer data
load ArsAccel
ax = fx ; ay = fy ; az = fz;
%% Dynamics
T = 0.01;            % sampling time
Gamma = eye(3,3);    % Gamma (related to system noise)
H = [
    1 0 0
    0 1 0
    ];               % Measurement matrix: ONLY phi & theta
%% initial condition
Nsamples = length(p);
t = 0:T:(Nsamples-1)*T;
nx = 3; % number of state;
nm = 2; % number of measurement
xp = zeros(nx,length(t));
y = zeros(nm,length(t));
sigma_Pp = zeros(nx,length(t));
%%initial condition 
xp(:,1)=[0; 0; 0];     % guess of initial posteriori estimation
y(:,1) = H*xp(:,1);    % initialize the measurement (not used)
Pp = 1e3*eye(nx);      % guess of initial error covariance
sigma_Pp(:,1) = sqrt(diag(Pp));
%% Noise
sigma_w = [sqrt(0.0001); sqrt(0.0001); sqrt(0.1)];   % system noise (std of acceleration) ** std = standard deviation(표준편차)
sigma_v = [sqrt(6); sqrt(6)];    % measurement noise (std of position sensor)
Q = diag(sigma_w.^2);    % system noise covariance matrix
R = diag(sigma_v.^2);    % measurement noise covariance matrix

%% KF Routine
tic
for i = 1:length(t)-1
    %% True dynamics(실제 데이터를 받아오므로 필요 없음)
    %% ===========================================================
    %% Time update
    %% ===========================================================
    %% Equation 1: Prediction
    rates =[p(i); q(i); r(i)];
    x_ = fn_fx(xp(:,i),rates,T);
    %% Equation 2: Prediction of covariance
    P_ = fn_JF(xp(:,i),rates,T)*Pp*fn_JF(xp(:,i),rates,T)' + Gamma*Q*Gamma';
    %% ===========================================================
    %% Measurement update
    %% ===========================================================
    %% measurement generation
    % az(i)=az(i)+3; 
    Phi = atan(ay(i)/az(i));
    Theta = atan(ax(i)/sqrt(ay(i)^2+az(i)^2));
    % Phi = asin(-ay(i)/g*cos(Theta));
    % Theta = asin(ax(i)/g);
    y(:,i+1) = [Phi, Theta];
    %% Equation 3: Innovation Covariance
    S = H*P_*H' + R;
    %% Equation 4: Residual
    nu = y(:,i+1) - H*x_;
    %% Equation 5: Kalman gain
    K = P_*H'*S^-1;
    %% Equation 6: State update
    xp(:,i+1) = x_ + K*nu;
    %% Equation 7: Covariance update
    Pp=(eye(size(K*H)) - K*H)*P_;
    %% ===========================================================
    %% storing error covariance for ploting
    sigma_Pp(:,i+1) = sqrt(diag(Pp));
    %% storing Kalman gain for ploting
    K_store(i) = norm(K);
end
toc
%% Plot: phi
figure(1); clf;
subplot(3,1,1);
plot(t,xp(1,:)*r2d); hold on; grid on;
plot(t,30*ones(Nsamples,1),':',t,-30*ones(Nsamples,1),':');
xlabel('time, s'); ylabel('\phi, deg')
xlim([-inf inf]); ylim([-50 50]);

%% Plot: theta
subplot(3,1,2); hold on
plot(t,xp(2,:)*r2d); hold on; grid on;
plot(t,30*ones(Nsamples,1),':',t,-30*ones(Nsamples,1),':');
xlabel('time, s'); ylabel('\theta, deg')
xlim([-inf inf]); ylim([-50 50]);

%% Plot: psi
subplot(3,1,3); hold on
plot(t,xp(3,:)*r2d);
grid on;
xlabel('time, s'); ylabel('\psi, deg')
xlim([-inf inf]); ylim([-50 50]);

% figure; hold on
% plot(t(1:end-1),K_store);
% xlabel('time, s'); ylabel('kalman gain norm')