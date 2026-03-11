%% FFT-based DOA Estimation with Uniform Linear Array (ULA)
% 作者：DeepSeek
% 功能：使用FFT方法进行波达方向(DOA)估计

clear; clc; close all;

%% 1. 参数设置
c = 3e8;                % 光速 (m/s)
fc = 2.4e9;             % 载波频率 2.4GHz
lambda = c/fc;          % 波长 (m)

% 阵列参数
M = 16;                 % 阵元数量
d = lambda/2;           % 阵元间距 (半波长)

% 信号参数
theta_true = [20, -30, 45];    % 真实DOA角度 (度)
K = length(theta_true);        % 信号源数量
SNR = 20;                     % 信噪比 (dB)
N_snapshots = 1000;           % 快拍数

% FFT参数
N_fft = 1024;                 % FFT点数
theta_range = [-90 90];       % 角度搜索范围

%% 2. 生成接收信号
% 生成阵列流型矩阵
A = zeros(M, K);
for k = 1:K
    theta_rad = deg2rad(theta_true(k));
    A(:, k) = exp(-1j * 2*pi * d/lambda * (0:M-1)' * sin(theta_rad));
end

% 生成信号源（QPSK调制）
S = (sign(randn(K, N_snapshots)) + 1j * sign(randn(K, N_snapshots))) / sqrt(2);

% 生成噪声
noise = (randn(M, N_snapshots) + 1j * randn(M, N_snapshots)) / sqrt(2);

% 接收信号
X = A * S + 10^(-SNR/20) * noise;

%% 3. 计算协方差矩阵
Rxx = (X * X') / N_snapshots;

%% 4. FFT-based DOA Estimation
% 4.1 Bartlett方法（直接FFT）
x_mean = mean(X, 2);  % 平均快拍
P_bartlett = zeros(N_fft, 1);

for idx = 1:N_fft
    % 生成扫描向量
    psi = 2*pi*(idx-1)/N_fft - pi;  % 相位范围 [-pi, pi]
    a_scan = exp(-1j * (0:M-1)' * psi);
    P_bartlett(idx) = abs(a_scan' * Rxx * a_scan);
end

% 将相位转换为角度
psi_axis = linspace(-pi, pi, N_fft);
theta_axis = asind(psi_axis * lambda / (2*pi*d));

% 限制在有效角度范围内
valid_idx = find(theta_axis >= -90 & theta_axis <= 90);
P_bartlett = P_bartlett(valid_idx);
theta_axis = theta_axis(valid_idx);

%% 5. 改进方法：MVDR（Capon）的FFT实现
% 这里使用FFT加速MVDR谱估计
Rxx_inv = inv(Rxx + 0.01*eye(M));  % 正则化处理
P_capon = zeros(N_fft, 1);

for idx = 1:N_fft
    psi = 2*pi*(idx-1)/N_fft - pi;
    a_scan = exp(-1j * (0:M-1)' * psi);
    P_capon(idx) = 1 / abs(a_scan' * Rxx_inv * a_scan);
end

P_capon = P_capon(valid_idx);

%% 6. 零填充FFT提高分辨率
N_fft_high = 4096;
P_bartlett_high = zeros(N_fft_high, 1);

for idx = 1:N_fft_high
    psi = 2*pi*(idx-1)/N_fft_high - pi;
    a_scan = exp(-1j * (0:M-1)' * psi);
    P_bartlett_high(idx) = abs(a_scan' * Rxx * a_scan);
end

psi_axis_high = linspace(-pi, pi, N_fft_high);
theta_axis_high = asind(psi_axis_high * lambda / (2*pi*d));
valid_idx_high = find(theta_axis_high >= -90 & theta_axis_high <= 90);
P_bartlett_high = P_bartlett_high(valid_idx_high);
theta_axis_high = theta_axis_high(valid_idx_high);

%% 7. 峰值检测
% Bartlett方法峰值检测
[peaks, locs] = findpeaks(abs(P_bartlett), 'SortStr', 'descend', 'NPeaks', K);
theta_est_bartlett = theta_axis(locs(1:min(K, length(locs))));

% Capon方法峰值检测
[peaks_capon, locs_capon] = findpeaks(abs(P_capon), 'SortStr', 'descend', 'NPeaks', K);
theta_est_capon = theta_axis(locs_capon(1:min(K, length(locs_capon))));

%% 8. 结果展示
fprintf('=== DOA估计结果 ===\n');
fprintf('真实角度: ');
fprintf('%6.2f° ', theta_true);
fprintf('\n');

fprintf('Bartlett估计: ');
fprintf('%6.2f° ', sort(theta_est_bartlett));
fprintf('\n');

fprintf('Capon估计:    ');
fprintf('%6.2f° ', sort(theta_est_capon));
fprintf('\n');

%% 9. 可视化
figure('Position', [100, 100, 1200, 800]);

% 9.1 Bartlett谱
subplot(2,2,1);
plot(theta_axis, 10*log10(abs(P_bartlett)/max(abs(P_bartlett))), 'b', 'LineWidth', 1.5);
hold on;
for k = 1:K
    plot([theta_true(k), theta_true(k)], ylim, 'r--', 'LineWidth', 1);
end
xlabel('角度 (度)');
ylabel('归一化功率 (dB)');
title('Bartlett (FFT) DOA谱');
legend('DOA谱', '真实角度');
grid on;
xlim(theta_range);

% 9.2 Capon谱
subplot(2,2,2);
plot(theta_axis, 10*log10(abs(P_capon)/max(abs(P_capon))), 'g', 'LineWidth', 1.5);
hold on;
for k = 1:K
    plot([theta_true(k), theta_true(k)], ylim, 'r--', 'LineWidth', 1);
end
xlabel('角度 (度)');
ylabel('归一化功率 (dB)');
title('Capon DOA谱');
legend('DOA谱', '真实角度');
grid on;
xlim(theta_range);

% 9.3 高分辨率FFT
subplot(2,2,3);
plot(theta_axis_high, 10*log10(abs(P_bartlett_high)/max(abs(P_bartlett_high))), 'm', 'LineWidth', 1.5);
hold on;
for k = 1:K
    plot([theta_true(k), theta_true(k)], ylim, 'r--', 'LineWidth', 1);
end
xlabel('角度 (度)');
ylabel('归一化功率 (dB)');
title('高分辨率FFT (零填充)');
legend('DOA谱', '真实角度');
grid on;
xlim(theta_range);

% 9.4 阵列几何
subplot(2,2,4);
plot(0:M-1, zeros(M,1), 'bo', 'MarkerSize', 10, 'MarkerFaceColor', 'b');
hold on;
for k = 1:K
    theta_rad = deg2rad(theta_true(k));
    plot([0, (M-1)*0.8], [0, (M-1)*0.8*tan(theta_rad)], 'r--', 'LineWidth', 1.5);
end
xlabel('阵元位置');
ylabel('Y轴');
title('均匀线阵几何');
legend('阵元', '来波方向');
axis equal;
grid on;
xlim([-0.5, M-0.5]);
ylim([-M, M]);

%% 10. 性能分析
% 计算均方根误差
if length(theta_est_bartlett) == K
    rmse_bartlett = sqrt(mean((sort(theta_est_bartlett) - sort(theta_true)).^2));
    rmse_capon = sqrt(mean((sort(theta_est_capon) - sort(theta_true)).^2));
    
    fprintf('\n=== 性能指标 ===\n');
    fprintf('Bartlett RMSE: %.4f°\n', rmse_bartlett);
    fprintf('Capon RMSE:    %.4f°\n', rmse_capon);
end

%% 11. 3D空间谱（可选）
figure('Position', [100, 100, 800, 600]);
theta_mesh = linspace(-90, 90, 180);
phi_mesh = 0;  % 假设在x-y平面
P_3d = zeros(length(theta_mesh), 1);

for i = 1:length(theta_mesh)
    a_scan = exp(-1j * 2*pi * d/lambda * (0:M-1)' * sind(theta_mesh(i)));
    P_3d(i) = abs(a_scan' * Rxx * a_scan);
end

plot3(theta_mesh, zeros(size(theta_mesh)), 10*log10(P_3d/max(P_3d)), ...
    'b-', 'LineWidth', 2);
hold on;
scatter3(theta_true, zeros(size(theta_true)), ...
    5*ones(size(theta_true)), 100, 'r', 'filled');
xlabel('角度 (度)');
ylabel('方位角 (度)');
zlabel('功率 (dB)');
title('3D DOA谱');
grid on;
view(45, 30);
legend('DOA谱', '真实信号方向');