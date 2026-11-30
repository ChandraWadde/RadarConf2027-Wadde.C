%% Improved Trolley-Mounted NI USRP X310 SFCW-GPR Model (1.0 - 1.2 GHz)
% Parameters from 111.png.jpg:
%   1) Tx to Rx distance = lambda (~0.2727 m at f_c = 1.1 GHz)
%   2) Ground to Tx/Rx distance = 5 * lambda (~1.3636 m)
%   3) Band = 1.0 GHz to 1.2 GHz (df = 1.0 MHz, N = 201)
%   4) Ground sand thickness = 2 * lambda (~0.5455 m), soil er in [4, 15]
%   5) Target 1: Triangle (15 cm x 15 cm), Target 2: Iron square plate (20 cm x 20 cm)
%   6) Edge-to-edge gap between targets = 10 cm (0.10 m)
%   7) Lane spacing dy = lambda / 2, Survey grid = 10*lambda x 10*lambda, dx = 2 cm

clear; clc; close all;

%% 1. Wavelength-Scaled Radar, Trolley & Grid Parameters
c       = 3e8;                          % Speed of light [m/s]
eps0    = 8.854187817e-12;            % Free-space permittivity [F/m]
mu0     = 4*pi*1e-7;                   % Free-space permeability [H/m]

f_min   = 1.0e9;                       % 1.0 GHz
f_max   = 1.2e9;                       % 2.0 -> 1.2 GHz per 111.png.jpg
f_c     = 0.5 * (f_min + f_max);        % Center frequency = 1.1 GHz
lambda  = c / f_c;                    % Wavelength lambda (~0.2727 m)

N_freq  = 201;
f       = linspace(f_min, f_max, N_freq).';
df      = f(2) - f(1);
omega   = 2 * pi * f;

d_tx_rx = lambda;                       % Tx to Rx spacing = lambda
h_a     = 5.0 * lambda;                 % Ground to Tx/Rx distance = 5 * lambda
d_sand  = 2.0 * lambda;                 % Sand layer thickness = 2 * lambda
dy_lane = 0.5 * lambda;                 % Cross-track spacing dy = lambda / 2
grid_L  = 10.0 * lambda;                % Survey grid side = 10 * lambda (~2.727 m)
dx_enc  = 0.02;                         % Wheel-encoder step = 2 cm

x_axis  = -grid_L/2 : dx_enc : grid_L/2;
y_axis  = -grid_L/2 : dy_lane : grid_L/2;
N_x     = length(x_axis);
N_y     = length(y_axis);

%% 2. Moisture-Dependent Soil Permittivity, Stratification & Antenna Pattern
theta_v = 0.12;                         % Volumetric water content [m^3/m^3]
er_sand = 3.03 + 9.3*theta_v + 146.0*(theta_v^2) - 76.7*(theta_v^3); % ~5.9
er_sub  = min(er_sand + 4.5, 15.0);     % Deeper subgrade er within [4, 15]
sigma_s = 0.012 + 0.05 * theta_v;       % Sand conductivity [S/m]
sigma_b = 0.020 + 0.06 * theta_v;

gamma_s = 1j * omega .* sqrt(mu0 * (eps0 * er_sand - 1j * (sigma_s ./ omega)));
alpha_s = real(gamma_s);
beta_s  = imag(gamma_s);

gamma_b = 1j * omega .* sqrt(mu0 * (eps0 * er_sub - 1j * (sigma_b ./ omega)));
alpha_b = real(gamma_b);

Gamma_01 = (1 - sqrt(er_sand)) / (1 + sqrt(er_sand));
Gamma_12 = (sqrt(er_sand) - sqrt(er_sub)) / (sqrt(er_sand) + sqrt(er_sub));
T_01     = 2 / (1 + sqrt(er_sand));
T_10     = (2 * sqrt(er_sand)) / (1 + sqrt(er_sand));

phase_sand = exp(-1j * 2 * beta_s * d_sand);
Gamma_surf = (Gamma_01 + Gamma_12 .* phase_sand) ./ (1 + Gamma_01 * Gamma_12 .* phase_sand);

% Antenna main-lobe pattern weighting: cos^q(theta)
q_beam = 1.2 + 1.0 * ((f - f_min) / (f_max - f_min));

%% 3. Targets 1 & 2 (15x15 cm Triangle, 20x20 cm Iron Square Plate, 10 cm Gap)
t1_w = 0.15;  t1_l = 0.15;              % Target 1: 15 cm x 15 cm triangle
t2_w = 0.20;  t2_l = 0.20;              % Target 2: 20 cm x 20 cm iron square plate
gap_12 = 0.10;                          % Edge-to-edge gap = 10 cm (0.10 m)

z_t1 = 0.28;                            % Triangle depth in sand [m]
z_t2 = 0.34;                            % Iron square plate depth in sand [m]

x_t1 = -(t1_w/2 + gap_12/2);            % -0.125 m
x_t2 =  (t2_w/2 + gap_12/2);            % +0.150 m
y_t1 =  0.00;
y_t2 =  0.00;

rcs_t1  = 0.5 * (t1_w * t1_l);
refl_t1 = 0.50;

rcs_t2  = (t2_w * t2_l);
refl_t2 = -1.00;

tau_loop = 1.5e-9;
S_loop   = 0.92 * exp(-1j * omega * tau_loop);

S_cube = zeros(N_freq, N_x, N_y);
rng(42);

for iy = 1:N_y
    ya = y_axis(iy);
    for ix = 1:N_x
        xa   = x_axis(ix);
        x_tx = xa - d_tx_rx / 2;
        x_rx = xa + d_tx_rx / 2;

        % Surface & stratified reflection at h_a = 5 * lambda
        R_surf     = 2 * sqrt((d_tx_rx/2)^2 + h_a^2);
        theta_surf = atan2(d_tx_rx/2, h_a);
        g_surf     = cos(theta_surf) .^ q_beam;
        H_surf     = (Gamma_surf .* (g_surf.^2) / R_surf) .* exp(-1j * omega * (R_surf / c));

        % Target 1: 15 cm x 15 cm Triangle
        if abs(ya - y_t1) <= (t1_l / 2 + 0.10)
            w_y1  = exp(-((ya - y_t1) / (t1_l / 2 + 0.03))^2);
            r_tx1 = hypot(hypot(x_tx - x_t1, ya - y_t1), z_t1);
            r_rx1 = hypot(hypot(x_rx - x_t1, ya - y_t1), z_t1);
            R_s1  = r_tx1 + r_rx1;
            R_a1  = 2 * h_a;
            th1   = atan2(hypot(xa - x_t1, ya - y_t1), h_a + z_t1);
            g1    = cos(th1) .^ q_beam;
            tau1  = R_a1 / c + R_s1 / (c / sqrt(er_sand));
            H_t1  = w_y1 * (refl_t1 * rcs_t1 * (g1.^2) * (T_01 * T_10) / (R_a1 * R_s1)) .* ...
                    exp(-alpha_s * R_s1) .* exp(-1j * omega * tau1);
        else
            H_t1 = zeros(N_freq, 1);
        end

        % Target 2: 20 cm x 20 cm Iron Square Plate
        if abs(ya - y_t2) <= (t2_l / 2 + 0.10)
            w_y2  = exp(-((ya - y_t2) / (t2_l / 2 + 0.03))^2);
            r_tx2 = hypot(hypot(x_tx - x_t2, ya - y_t2), z_t2);
            r_rx2 = hypot(hypot(x_rx - x_t2, ya - y_t2), z_t2);
            R_s2  = r_tx2 + r_rx2;
            R_a2  = 2 * h_a;
            th2   = atan2(hypot(xa - x_t2, ya - y_t2), h_a + z_t2);
            g2    = cos(th2) .^ q_beam;
            tau2  = R_a2 / c + R_s2 / (c / sqrt(er_sand));
            H_t2  = w_y2 * (refl_t2 * rcs_t2 * (g2.^2) * (T_01 * T_10) / (R_a2 * R_s2)) .* ...
                    exp(-alpha_s * R_s2) .* exp(-1j * omega * tau2);
        else
            H_t2 = zeros(N_freq, 1);
        end

        noise = 0.0005 * (randn(N_freq, 1) + 1j * randn(N_freq, 1));
        S_cube(:, ix, iy) = S_loop .* (H_surf + H_t1 + H_t2) + noise;
    end
end

%% 4. Background Subtraction + Mild Spatial Denoising + SVD + IFFT B-Scan
[~, mid_lane] = min(abs(y_axis - 0.0));
S_cal = S_cube(:, :, mid_lane) ./ S_loop;

% Subtract background sweep across x
S_bg_sub = S_cal - mean(S_cal, 2);
% Mild 3-point moving average along x to reduce high-frequency speckle
S_bg_smooth = movmean(S_bg_sub, 3, 2);

[U_svd, S_svd, V_svd] = svd(S_bg_smooth, 'econ');
s_d = diag(S_svd);
s_d(1) = 0;
S_clean = U_svd * diag(s_d) * V_svd';

N_fft    = 4096;
win      = kaiser(N_freq, 4.5);
win      = win / max(win);
dt       = 1 / (N_fft * df);
half_idx = 1:floor(N_fft/2);
t_half   = (half_idx - 1) * dt;

v_sand = c / sqrt(er_sand);
z_axis = v_sand * max(t_half - 2 * h_a / c, 0) / 2;

A_clean = ifft(S_clean .* win, N_fft, 1);
B_clean_dB = 20 * log10(abs(A_clean(half_idx, :)) / max(abs(A_clean(half_idx, :)), [], 'all') + 1e-12);

%% 5. Multi-Lane 3D C-Scan & 50%-Lane 2D FISTA L1 Reconstruction
% Average across target depth window [0.25, 0.38] m for cleaner C-scan energy
z_band = (z_axis >= 0.25) & (z_axis <= 0.38);
C_full = zeros(N_y, N_x);

for iy = 1:N_y
    s_l = S_cube(:, :, iy) ./ S_loop;
    s_l_sub = movmean(s_l - mean(s_l, 2), 3, 2);
    [Ul, Sl, Vl] = svd(s_l_sub, 'econ');
    sd = diag(Sl);
    sd(1) = 0;
    a_l = ifft((Ul * diag(sd) * Vl') .* win, N_fft, 1);
    C_full(iy, :) = max(abs(a_l(z_band, :)), [], 1);
end

scale_c = prctile(C_full(:), 99.8);
C_full_norm = min(C_full / max(scale_c, 1e-12), 1.0);

% Keep 50% of trolley lanes (every 2nd lane)
lane_mask = false(1, N_y);
lane_mask(1:2:N_y) = true;
Y_meas = C_full_norm;
Y_meas(~lane_mask, :) = 0;

% 2D FISTA L1-regularized reconstruction (both y across lanes and x along track)
M_w = repmat(double(lane_mask).', 1, N_x);
lam = 0.06;
n_iter = 300;
X_cs = Y_meas;
Z_f  = X_cs;
t_f  = 1.0;
L_lip = 1.0 + 16.0 * lam;

for k = 1:n_iter
    grad_data = M_w .* (Z_f - Y_meas);

    % Cross-track y derivative
    dy = diff(Z_f, 1, 1);
    w_dy = dy ./ sqrt(dy.^2 + 1e-3^2);
    grad_y = zeros(size(Z_f));
    grad_y(1:end-1, :) = grad_y(1:end-1, :) - w_dy;
    grad_y(2:end,   :) = grad_y(2:end,   :) + w_dy;

    % Along-track x derivative
    dx = diff(Z_f, 1, 2);
    w_dx = dx ./ sqrt(dx.^2 + 1e-3^2);
    grad_x = zeros(size(Z_f));
    grad_x(:, 1:end-1) = grad_x(:, 1:end-1) - w_dx;
    grad_x(:, 2:end)   = grad_x(:, 2:end)   + w_dx;

    X_next = min(max(Z_f - (grad_data + lam * (grad_y + 0.5 * grad_x)) / L_lip, 0), 1);
    t_next = 0.5 * (1 + sqrt(1 + 4 * t_f^2));
    Z_f    = X_next + ((t_f - 1) / t_next) * (X_next - X_cs);
    X_cs   = X_next;
    t_f    = t_next;
end

%% 6. Plots
figure('Name', 'SFCW-GPR 1.0-1.2 GHz Improved Outputs', 'Color', 'w', 'Position', [100, 120, 1160, 400]);

subplot(1, 3, 1);
imagesc(x_axis, f / 1e9, abs(S_bg_smooth));
axis xy; colormap(parula); colorbar;
xlabel('Along-Track x [m]'); ylabel('Frequency f [GHz]');
title('Bg-Subtracted |S(f_n, x)| (1.0–1.2 GHz)');

subplot(1, 3, 2);
z_show = z_axis <= d_sand;
imagesc(x_axis, z_axis(z_show), B_clean_dB(z_show, :)); hold on;
plot(x_t1, z_t1, 'wo', 'MarkerSize', 7, 'LineWidth', 1.4);
plot(x_t2, z_t2, 'ws', 'MarkerSize', 8, 'LineWidth', 1.4);
yline(d_sand, '--w', 'Sand Thickness 2\lambda', 'LineWidth', 1.0);
xlim([-0.7, 0.7]);
axis xy; colormap(jet); clim([-25, 0]); colorbar;
xlabel('Along-Track x [m]'); ylabel('Depth z [m]');
title('B-Scan (o: 15cm Tri, s: 20cm Iron, 10cm Gap)');

subplot(1, 3, 3);
imagesc(x_axis, y_axis, X_cs); hold on;
plot(x_t1, y_t1, 'wo', 'MarkerSize', 7, 'LineWidth', 1.4);
plot(x_t2, y_t2, 'ws', 'MarkerSize', 8, 'LineWidth', 1.4);
xlim([-0.7, 0.7]); ylim([-0.7, 0.7]);
axis xy; colormap(jet); clim([0, 1]); colorbar;
xlabel('Along-Track x [m]'); ylabel('Cross-Track y [m]');
title('50%-Lane 2D FISTA C-Scan (z \in [0.25, 0.38] m)');