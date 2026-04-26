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
h_f = (1/tau) * exp(-t/tau);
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

% Frequency Response H_f(jw)
w_nyquist = 2 * pi * (Fs/2); 
w = linspace(0, w_nyquist, 10000);  
H_f_theoretical = 1 ./ (1 + 1j*w*tau);  % Theoretical from Laplace

% Compute from simulation using FFT of h_f
N = length(h_f);
H_f_sim = fft(h_f) * Ts;
freq = (0:N-1) * (Fs/N);

% Keep only first half of the FFT (up to Nyquist)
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

% Impact of different detector IRFs 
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
f_slow = 100e3;             % ADC sampling rate (100 kHz)
T_slow = 1/f_slow;
t_end = 1e-3;               % Simulation duration

% Theoretical fluorescence response
M = 1 / sqrt(1 + (w_L*tau)^2);
phi = -atan(w_L*tau);

% (a) Direct sampling at 100 kHz - undersampling failure
t_direct = 0:T_slow:t_end-T_slow;
x_direct = 1 + cos(w_L * t_direct);
f_direct = 1 + M * cos(w_L * t_direct + phi);

figure('Name','(a) Direct Sampling at 100 kHz');
subplot(2,1,1);
plot(t_direct*1e6, x_direct); xlabel('Time (\mus)'); ylabel('Amplitude');
title('Excitation sampled at 100 kHz'); grid on;
subplot(2,1,2);
plot(t_direct*1e6, f_direct); xlabel('Time (\mus)'); ylabel('Amplitude');
title('Fluorescence sampled at 100 kHz'); grid on;
% (b) Heterodyne mixing and frequency shift
delta_f = 1e3;              % Beat frequency = 1 kHz
w_LO = w_L - 2*pi*delta_f;  % Local oscillator

% High-resolution continuous-time simulation
Fs_high = 500e6;            % 500 MHz simulation rate
t_high = 0:1/Fs_high:t_end-1/Fs_high;
f_high = 1 + M * cos(w_L * t_high + phi);
x_high = 1 + cos(w_L * t_high);
LO = cos(w_LO * t_high);

% Mixing
mixed_f = f_high .* LO;
mixed_x = x_high .* LO;

% Low-pass filter
alpha = 0.01;               
f_filt = filter(alpha, [1, -(1-alpha)], mixed_f);
x_filt = filter(alpha, [1, -(1-alpha)], mixed_x);

% Downsample to 100 kHz
ds = round(Fs_high / f_slow);
f_beat = f_filt(1:ds:end);
x_beat = x_filt(1:ds:end);
t_beat = t_high(1:ds:end);
figure('Name','(b) Heterodyne Beat Signals');
plot(t_beat*1e3, x_beat, 'b', t_beat*1e3, f_beat, 'r', 'LineWidth',1.5);
xlabel('Time (ms)'); ylabel('Amplitude');
legend('Reference','Fluorescence');
title('Down-converted beat signals at 1 kHz'); grid on;

% Frequency-domain plots (magnitude and phase)
N = length(t_beat);
Y_f = fft(f_beat);
Y_x = fft(x_beat);
freq = (0:N-1) * (f_slow / N);

figure('Name','(b) Frequency Domain of Beat Signals');
subplot(2,1,1);
plot(freq(1:N/2), abs(Y_f(1:N/2)), 'r', freq(1:N/2), abs(Y_x(1:N/2)), 'b');
xlabel('Frequency (Hz)'); ylabel('Magnitude');
legend('Fluorescence','Reference'); grid on; xlim([0 5000]);
title('Magnitude Spectrum');

subplot(2,1,2);
plot(freq(1:N/2), angle(Y_f(1:N/2))*180/pi, 'r', ...
     freq(1:N/2), angle(Y_x(1:N/2))*180/pi, 'b');
xlabel('Frequency (Hz)'); ylabel('Phase (deg)');
legend('Fluorescence','Reference'); grid on; xlim([0 5000]);
title('Phase Spectrum');
% (c) Phase shift, modulation, and lifetime estimation
[~, idx] = max(abs(Y_x(2:end)));
idx = idx + 1;
phase_x = angle(Y_x(idx));
phase_f = angle(Y_f(idx));
delta_phi = phase_f - phase_x;
tau_est = tan(-delta_phi) / w_L;

amp_x = abs(Y_x(idx));
amp_f = abs(Y_f(idx));
dc_x = mean(x_beat);
dc_f = mean(f_beat);
M_est = (amp_f / dc_f) / (amp_x / dc_x);

fprintf('Phase shift Δϕ = %.3f rad (%.2f deg)\n', delta_phi, delta_phi*180/pi);
fprintf('Modulation M = %.4f (theoretical = %.4f)\n', M_est, M);
fprintf('Estimated lifetime τ = %.4f ns\n', tau_est*1e9);

%Fluorescence lifetime data from 2-photon excitation of NAD(P)H in breast cancer cells
load("FLIMhistogram.mat"); 
% x-y-t where x and y are spatial coordinates with 512 pixels each
% t is averaged over a few hundred laser periods with 80 MHz excitation
% time resolution and time vector given below
timeRes = 0.1280; % Time bin width in ns
time_ns = timeRes * ((1:size(FLIMhistogram,3)) - 1);
time_s = time_ns * 1e-9;
f_L = 80e6;                             % Laser repetition rate
w_L = 2 * pi * f_L;                     % Angular frequency (rad/s)
T = 1 / f_L;                            % Period = 12.5 ns
fprintf('Time vector spans %.2f ns (period = %.2f ns)\n', max(time_ns), T*1e9);
[nx, ny, nt] = size(FLIMhistogram);
g_img = zeros(nx, ny);
s_img = zeros(nx, ny);
tau_img = zeros(nx, ny);
for x = 1:nx
    for y = 1:ny
        decay = squeeze(FLIMhistogram(x, y, :))';
        
        % Skip background pixels (no photons)
        if sum(decay) == 0
            g_img(x, y) = NaN;
            s_img(x, y) = NaN;
            tau_img(x, y) = NaN;
            continue;
        end
        
        % Phasor integrals (trapezoidal rule)
        num_g = trapz(time_s, decay .* cos(w_L * time_s));
        num_s = trapz(time_s, decay .* sin(w_L * time_s));
        denom = trapz(time_s, decay);
        
        g = num_g / denom;
        s = num_s / denom;
        
        g_img(x, y) = g;
        s_img(x, y) = s;
        
        % Lifetime from phasor ratio
        if abs(g) > 1e-6
            tau_img(x, y) = s / (w_L * g);
        else
            tau_img(x, y) = NaN;
        end
    end
end
tau_ns = tau_img * 1e9;

% ---- Visualization ----

% Figure 1: Lifetime image
figure('Name', 'Part 3: FLIM Lifetime Image');
imagesc(tau_ns);
axis image; colormap(jet); colorbar;
title('Fluorescence Lifetime (ns)');
xlabel('X pixel'); ylabel('Y pixel');
caxis([0 5]);  % Typical NAD(P)H lifetimes fall in 0.5-5 ns

% Figure 2: Phasor plot (scatter)
figure('Name', 'Part 3: Phasor Plot');
valid = isfinite(g_img) & isfinite(s_img);
plot(g_img(valid), s_img(valid), 'b.', 'MarkerSize', 1);
hold on;

% Universal semicircle (single-exponential reference)
theta = linspace(0, pi, 200);
g_circle = 0.5 + 0.5 * cos(theta);
s_circle = 0.5 * sin(theta);
plot(g_circle, s_circle, 'r-', 'LineWidth', 1.5);

xlabel('g'); ylabel('s');
title('Phasor Plot (Pixel-wise)');
legend('Data', 'Universal Semicircle', 'Location', 'best');
axis equal; grid on;
xlim([0 1]); ylim([0 0.6]);

% Figure 3: Phasor density plot (2D histogram)
figure('Name', 'Part 3: Phasor Density Plot');
histogram2(g_img(valid), s_img(valid), 100, 'DisplayStyle', 'tile');
hold on;
plot(g_circle, s_circle, 'r-', 'LineWidth', 1.5);
xlabel('g'); ylabel('s');
title('Phasor Density Plot');
colorbar;
axis equal; grid on;
xlim([0 1]); ylim([0 0.6]);
% fun thing to try if time - spatial binning


% estimate g and s values


% estimate lifetime - one value per x-y pixel


% visualize lifetime image 512x512


% create phasor plot - one point per pixel


% fun thing to try - can you segment out areas on the phasor plot and see
% where in the cells they correspond to?