clear; clc; close all;
%% PART 1
% Parameters
tau = 1e-9;                 % Fluorescence lifetime (1 ns)
TL = 12.5e-9;               % Laser pulse period (12.5 ns)
Ts = 0.2e-9;                % Sampling period (0.2 ns)
Fs = 1/Ts;                  % Sampling frequency
num_pulses = 20;            % Number of laser pulses to simulate
t_end = num_pulses * TL;    % Total simulation time
t = 0:Ts:t_end-Ts;          % Time vector
% 1. Excitation signal: periodic impulse train
x = zeros(size(t));
pulse_indices = 1 : round(TL/Ts) : length(t);
x(pulse_indices) = 1/Ts;    % Approximate Dirac delta height = 1/Ts
% 2. Fluorescence impulse response h_f(t) = exp(-t/tau) * u(t)
h_f = exp(-t/tau);
h_f(t < 0) = 0;             % Causality
% 3. Fluorescence emitted signal f(t) = x(t) * h_f(t)
f = conv(x, h_f, 'full') * Ts;
f = f(1:length(t));         % Trim to same length as t
% 4. Detector IRF: Gaussian with delay t0 and causal step
sigma_t = 0.5e-9;           % Detector temporal width (0.5 ns)
t0 = 2e-9;                  % Time delay for causality
h_d = exp(-(t-t0).^2 / (2*sigma_t^2)) / (sigma_t * sqrt(2*pi));
h_d(t < t0) = 0;            % Apply causality via unit step
% 5. Detected analog signal d(t) = f(t) * h_d(t)
d = conv(f, h_d, 'full') * Ts;
d = d(1:length(t));
% 6. Digitized signal y[n] (sampled at Ts, already at rate Ts)
y_n = d;
%%Plot for part 1
figure('Name','Part 1: Time-Domain Signals','Position',[100 100 1200 800]);

subplot(3,2,1);
stem(t(1:500)*1e9, x(1:500)*Ts, 'MarkerSize',3); % Scale for visibility
xlabel('Time (ns)'); ylabel('Amplitude'); title('Excitation x(t)'); grid on;

subplot(3,2,2);
plot(t*1e9, h_f); xlabel('Time (ns)'); ylabel('h_f(t)');
title('Fluorescence IRF'); grid on; xlim([0 10]);

subplot(3,2,3);
plot(t*1e9, f); xlabel('Time (ns)'); ylabel('f(t)');
title('Fluorescence Emission f(t)'); grid on; xlim([0 50]);

subplot(3,2,4);
plot(t*1e9, h_d); xlabel('Time (ns)'); ylabel('h_d(t)');
title('Detector IRF'); grid on; xlim([0 10]);

subplot(3,2,5);
plot(t*1e9, d); xlabel('Time (ns)'); ylabel('d(t)');
title('Detected Signal d(t)'); grid on; xlim([0 50]);

subplot(3,2,6);
stem(t(1:200)*1e9, y_n(1:200), 'MarkerSize',3); xlabel('Time (ns)'); ylabel('y[n]');
title('Digitized Data y[n]'); grid on;

% --- Frequency Response H_f(jw) ---
w = linspace(0, 2*pi*1e10, 10000);  % up to 10 GHz
H_f_theoretical = 1 ./ (1 + 1j*w*tau);  % Theoretical from Laplace

% Compute from simulation using FFT of h_f
N = length(h_f);
H_f_sim = fft(h_f) * Ts;
freq = (0:N-1) * (Fs/N);
H_f_sim = H_f_sim(1:floor(N/2));
freq = freq(1:floor(N/2));

% Interpolate simulated response to same w for comparison
H_f_sim_interp = interp1(2*pi*freq, H_f_sim, w, 'linear', 0);

figure('Name','Part 1: Frequency Response H_f(j\omega)');
subplot(2,1,1);
semilogx(w/(2*pi*1e6), 20*log10(abs(H_f_theoretical)), 'b-', 'LineWidth',1.5); hold on;
semilogx(w/(2*pi*1e6), 20*log10(abs(H_f_sim_interp)), 'r--', 'LineWidth',1.5);
xlabel('Frequency (MHz)'); ylabel('Magnitude (dB)');
legend('Theoretical','Simulated'); title('Magnitude Response'); grid on;
xlim([1e0 1e4]);

subplot(2,1,2);
semilogx(w/(2*pi*1e6), angle(H_f_theoretical)*180/pi, 'b-', 'LineWidth',1.5); hold on;
semilogx(w/(2*pi*1e6), angle(H_f_sim_interp)*180/pi, 'r--', 'LineWidth',1.5);
xlabel('Frequency (MHz)'); ylabel('Phase (degrees)');
legend('Theoretical','Simulated'); title('Phase Response'); grid on;
xlim([1e0 1e4]);

% --- Impact of different detector IRFs ---
sigma_values = [0.1e-9, 1e-9, 5e-9];  % Different temporal widths
colors = {'g','m','k'};
figure('Name','Part 1: Detector IRF Impact');
hold on;
for i = 1:length(sigma_values)
    h_d_temp = exp(-(t-t0).^2 / (2*sigma_values(i)^2)) / (sigma_values(i)*sqrt(2*pi));
    h_d_temp(t < t0) = 0;
    d_temp = conv(f, h_d_temp, 'full') * Ts;
    d_temp = d_temp(1:length(t));
    plot(t*1e9, d_temp/max(d_temp), colors{i}, 'LineWidth',1.5, ...
        'DisplayName',sprintf('\\sigma_t = %.1f ns', sigma_values(i)*1e9));
end
xlabel('Time (ns)'); ylabel('Normalized d(t)'); title('Effect of Detector IRF Width');
legend show; grid on; xlim([0 50]);
%% PART 2
% Parameters
f_L = 100e6;                % Laser modulation frequency (100 MHz)
w_L = 2*pi*f_L;
tau = 1e-9;                 % Fluorescence lifetime (1 ns)
f_slow = 100e3;             % Slow ADC sampling rate (100 kHz)
T_slow = 1/f_slow;
t_end_het = 1e-3;           % Simulate 1 ms
t_het = 0:T_slow:t_end_het-T_slow;
% Fluorescence effect: phase shift and modulation factor
M = 1 / sqrt(1 + (w_L*tau)^2);
phi = -atan(w_L*tau);
fprintf('Fluorescence phase shift: %.2f degrees\n', phi*180/pi);
fprintf('Fluorescence modulation ratio: %.4f\n', M);
%Fluorescence lifetime data from 2-photon excitation of NAD(P)H in breast cancer cells
load("FLIMhistogram.mat"); 
% x-y-t where x and y are spatial coordinates with 512 pixels each
% t is averaged over a few hundred laser periods with 80 MHz excitation
% time resolution and time vector given below
timeRes = 0.1280; % Time bin width in ns
time = timeRes*((1:size(FLIMhistogram,3))-1);


% fun thing to try if time - spatial binning


% estimate g and s values


% estimate lifetime - one value per x-y pixel


% visualize lifetime image 512x512


% create phasor plot - one point per pixel


% fun thing to try - can you segment out areas on the phasor plot and see
% where in the cells they correspond to?